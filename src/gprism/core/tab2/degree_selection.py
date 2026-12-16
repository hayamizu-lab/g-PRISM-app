"""
degree_selection.py — Polynomial degree selection methods for Tab 2.

This module provides the degree selection strategies in polynomial curve fitting:

- ``select_degree_by_aicc``: Corrected Akaike Information Criterion (AICc)
  for bulk RNA-seq data.
- ``select_degree_by_cv``: K-fold cross-validation with MAE
  for scRNA-seq data.

These functions are called by ``fitting.fit_selected_genes`` to determine
the optimal polynomial degree for each gene before the final OLS fit.
"""

import numpy as np

_INSUFFICIENT_SAMPLES_FOR_CV_MSG = (
    "The number of CV folds needs to be smaller than the number of data points."
)


class InsufficientSamplesForCVError(ValueError):
    """
    Raised when k-fold cross-validation cannot run: we require
    ``n_samples > cv_folds`` so each fold can hold at least one test point
    and the training portion remains non-empty.
    """


def _insufficient_cv_message(n_samples: int, cv_folds: int) -> str:
    """User-facing explanation including counts (e.g. after dropout filtering per gene)."""
    return f"{_INSUFFICIENT_SAMPLES_FOR_CV_MSG} (n_samples={n_samples}, cv_folds={cv_folds})."


# =====================================================================
#  AICc-based degree selection
# =====================================================================


def select_degree_by_aicc(
    x: np.ndarray,
    y: np.ndarray,
    max_degree: int = 3,
    aicc_diff_leq: int = 0,
) -> tuple[int, float, float]:
    """
    Select the optimal polynomial degree according to the corrected Akaike Information
    Criterion (AICc).

    Parameters
    ----------
    x : np.ndarray
        1D array of independent variable values (e.g., pseudotime).
    y : np.ndarray
        1D array of dependent variable values (e.g., gene expression).
    max_degree : int, optional
        Maximum degree of polynomial to consider (inclusive). Default is 3.
    aicc_diff_leq : int, optional
        AICc difference tolerance for parsimony. When > 0, the smallest degree
        whose AICc is within this value of the minimum AICc is selected instead
        of the degree that strictly minimizes AICc. When 0, the degree with the
        minimum AICc is selected (default behavior). Default is 0.

    Returns
    -------
    tuple[int, float, float]
        (selected_degree, delta_aicc, var_y) where delta_aicc is the difference
        between the selected degree's AICc and the minimum AICc across all
        candidate degrees (delta_aicc == 0.0 when the selected degree is the
        strict minimizer), and var_y is ``np.var(y)`` (passed downstream so
        that R² can reuse the same value without recomputation).

    Notes
    -----
    If ``var_y < 1e-10`` the gene expression is essentially constant; degree
    selection is skipped and ``(0, nan, var_y)`` is returned immediately.

    If n_points - n_params - 1 <= 0 for a given degree, its AICc is set to infinity
    to avoid overfitting and instability.
    """
    n = len(x)
    var_y = float(np.var(y))

    # GUARD: var(y) ≈ 0 → expression is constant; skip AICc, return degree 0
    if var_y < 1e-10:
        return 0, float("nan"), var_y

    aicc_values: dict[int, float] = {}

    for d in range(0, max_degree + 1):
        # np.polyfit(x, y, 0) returns [mean(y)]; no special branch needed for d=0
        coeffs = np.polyfit(x, y, d)
        y_pred = np.polyval(coeffs, x)
        k = d + 1

        rss = np.sum((y - y_pred) ** 2)
        aic = n * np.log(rss / n + 1e-12) + 2 * k
        aicc_values[d] = aic + (2 * k * (k + 1)) / (n - k - 1) if n - k - 1 > 0 else float("inf")

    best_aicc = min(aicc_values.values())

    if aicc_diff_leq > 0:
        for d in range(0, max_degree + 1):
            if aicc_values[d] - best_aicc <= aicc_diff_leq:
                return d, aicc_values[d] - best_aicc, var_y

    d_best = min(aicc_values, key=lambda d: aicc_values[d])
    return d_best, 0.0, var_y


# =====================================================================
#  Cross-validation-based degree selection
# =====================================================================


def select_degree_by_cv(
    x: np.ndarray,
    y: np.ndarray,
    max_degree: int = 3,
    cv_folds: int = 5,
    cv_rule: str = "none",
) -> tuple[int, float, float]:
    """
    Select optimal polynomial degree using k-fold cross-validation (MAE).

    Parameters
    ----------
    x : np.ndarray
        1D array of independent variable values (e.g., pseudotime).
    y : np.ndarray
        1D array of dependent variable values (e.g., gene expression).
    max_degree : int, optional
        Maximum polynomial degree to consider. Default is 3.
    cv_folds : int, optional
        Number of folds to use in cross-validation (must be >= 2). Default is 5.
    cv_rule : str, optional
        Degree selection rule applied after cross-validation:
        "none" — pick the degree minimizing mean CV error.
        "classic_1se" — one-standard-error (1-SE) rule (Hastie, Tibshirani &
            Friedman, 2009, Section 7.10): pick the smallest degree d whose
            mean CV error satisfies E_bar_d <= E_bar_{d_min} + SE_{d_min}.
        Default is "none".

    Returns
    -------
    tuple[int, float, float]
        (selected_degree, cv_mae, var_y) where cv_mae is the mean
        cross-validated MAE of the selected degree, and var_y is
        ``np.var(y)`` (passed downstream for R² computation).

    Raises
    ------
    ValueError
        If ``cv_folds < 2`` or ``cv_rule`` is unknown.
    InsufficientSamplesForCVError
        If ``len(x) <= cv_folds`` (equivalently ``n_samples`` is not strictly
        greater than ``cv_folds``). Callers should reduce ``cv_folds`` or use
        more cells / relax filtering — not silently switch to another criterion.
    """
    # GUARD: invalid fold count or unknown CV rule -> raise explicit ValueError
    if cv_folds < 2:
        raise ValueError(f"cv_folds must be >= 2, got {cv_folds}.")
    if cv_rule not in ("none", "classic_1se"):
        raise ValueError(f"Unknown cv_rule {cv_rule!r}. Expected 'none' or 'classic_1se'.")

    n = len(x)
    if n <= cv_folds:
        raise InsufficientSamplesForCVError(_insufficient_cv_message(n, cv_folds))

    var_y = float(np.var(y))

    # GUARD: var(y) ≈ 0 → expression is constant; skip CV, return degree 0
    if var_y < 1e-10:
        return 0, float("nan"), var_y

    # K-fold split: shuffle indices with random_state=0, then divide into cv_folds blocks.
    # This replicates sklearn.model_selection.KFold(shuffle=True, random_state=0) exactly.
    indices = np.arange(n)
    np.random.RandomState(0).shuffle(indices)
    fold_sizes = np.full(cv_folds, n // cv_folds, dtype=int)
    # First (n % cv_folds) folds get one extra point (e.g. n=1000, K=3 → 334,333,333).
    fold_sizes[: n % cv_folds] += 1
    folds: list[np.ndarray] = []
    current = 0
    for fold_size in fold_sizes:
        folds.append(indices[current : current + fold_size])
        current += fold_size

    fold_results: dict[int, np.ndarray] = {}

    for d in range(0, max_degree + 1):
        fold_errors = []
        for k in range(cv_folds):
            test_idx = folds[k]
            train_idx = np.concatenate([folds[j] for j in range(cv_folds) if j != k])
            x_train, x_test = x[train_idx], x[test_idx]
            y_train, y_test = y[train_idx], y[test_idx]

            # f_j(x) = c_0 + c_1*x + ... + c_d*x^d, fitted by OLS
            # np.polyfit(x, y, 0) returns [mean(y)]; no special branch for d=0
            coeffs = np.polyfit(x_train, y_train, d)
            y_pred = np.polyval(coeffs, x_test)

            # per-fold prediction error E_{d,k} computed as MAE
            fold_errors.append(np.mean(np.abs(y_test - y_pred)))
        fold_results[d] = np.array(fold_errors)

    if cv_rule == "classic_1se":
        # 1-SE rule: smallest d with E_bar_d <= E_bar_{d_min} + SE_{d_min},
        # where SE_{d} = std(E_{d,1..K}, ddof=1) / sqrt(K).
        cv_mean = {d: fold_results[d].mean() for d in fold_results}
        K = cv_folds
        cv_se = {d: np.std(fold_results[d], ddof=1) / np.sqrt(K) for d in fold_results}
        d_min = min(cv_mean, key=lambda d: cv_mean[d])
        threshold = cv_mean[d_min] + cv_se[d_min]
        for d in range(0, max_degree + 1):
            if cv_mean[d] <= threshold:
                return d, float(fold_results[d].mean()), var_y
        return d_min, float(fold_results[d_min].mean()), var_y

    # Select d that minimizes the average CV error Ē_d
    d_best = min(fold_results, key=lambda d: fold_results[d].mean())
    return d_best, float(fold_results[d_best].mean()), var_y
