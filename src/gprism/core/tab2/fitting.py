"""
fitting.py — Polynomial fitting for user-selected genes (Tab 2).

For each selected gene, the optimal polynomial degree is determined via
``gprism.core.tab2.degree_selection``, and the final OLS fit and
goodness-of-fit metrics are computed here.
"""

import gc
from collections.abc import Callable

import numpy as np
import pandas as pd

from gprism.configs import DropoutConfig
from gprism.core.tab2.degree_selection import (
    InsufficientSamplesForCVError,
    select_degree_by_aicc,
    select_degree_by_cv,
)
from gprism.core.tab2tab3shared.dropout_filter import apply_dropout_filter, compute_dropout_masks

# Re-export for backward compatibility (tab2_worker, tab2batch import from here)
__all__ = [
    "InsufficientSamplesForCVError",
    "fit_selected_genes",
    "select_degree_by_aicc",
    "select_degree_by_cv",
]


# =====================================================================
#  Internal helpers
# =====================================================================


def _prepare_xy(
    x: np.ndarray,
    y: np.ndarray,
    gene_name: str,
    retained_cell_indices: np.ndarray | None,
    filter_dropouts: bool,
    dropout_masks: dict,
) -> tuple[np.ndarray, np.ndarray]:
    """Subsample and apply dropout filter to get the (x, y) arrays used for fitting.

    Parameters
    ----------
    x : np.ndarray
        Full PC1 coordinate array (all cells).
    y : np.ndarray
        Full expression array for one gene (all cells).
    gene_name : str
        Gene name (used as key into *dropout_masks*).
    retained_cell_indices : np.ndarray or None
        If not None, subsample to these indices first.
    filter_dropouts : bool
        Whether to apply dropout (near-zero) filtering.
    dropout_masks : dict
        Pre-computed dropout masks keyed by gene name.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        (x_used, y_used) — the filtered arrays ready for fitting.
    """
    x_used = x[retained_cell_indices] if retained_cell_indices is not None else x
    y_used = y[retained_cell_indices] if retained_cell_indices is not None else y
    if filter_dropouts:
        x_used, y_used = apply_dropout_filter(
            x_used, y_used, gene_name, dropout_masks, retained_cell_indices
        )
    return x_used, y_used


# =====================================================================
#  Main entry point for Tab2 (GUI: After Confirm Direction, Tab2 panel)
# =====================================================================


def fit_selected_genes(
    X: np.ndarray,
    gene_names: list[str],
    pc1_scores: np.ndarray,
    selected_gene_indices: list[int],
    degree: int = 2,
    degree_selection: str = "manual",
    max_degree: int = 3,
    cv_folds: int = 5,
    aicc_diff_leq: int = 0,
    subsample_n: int = 500,
    dropout_config: DropoutConfig | None = None,
    progress_callback: Callable[..., None] | None = None,
    cv_rule: str = "none",
) -> tuple[pd.DataFrame, dict, np.ndarray | None]:
    """
    Perform polynomial fitting for the selected genes along confirmed PC1 pseudotime.

    For each selected gene, this function determines the optimal polynomial degree
    using the specified degree selection method, fits a polynomial regression, and
    computes various statistics and fit summaries. Supports dropout filtering and
    subsampling for degree selection as specified via GUI controls.

    Parameters
    ----------
    X : np.ndarray
        2D pre-processed gene expression matrix of shape (n_samples, n_genes).
    gene_names : list of str
        List of gene names (length n_genes).
    pc1_scores : np.ndarray
        Array of confirmed PC1 pseudotime values (length n_samples).
    selected_gene_indices : list of int
        Indices in gene_names/X corresponding to the genes to fit.
    degree : int, optional
        Degree to use if degree_selection is 'manual'. Default is 2.
    degree_selection : str, optional
        Degree selection mode: ['manual', 'aicc', 'cv_mae'].
    max_degree : int, optional
        Maximum permitted polynomial degree. Default is 3 (GUI: degree range).
    cv_folds : int, optional
        Number of cross-validation folds (only for ``cv_mae``). Default is 5.
    aicc_diff_leq : int, optional
        AICc difference tolerance (only for 'aicc'). When > 0, the smallest degree
        whose AICc is within this value of the minimum is selected. When 0, the
        degree with the minimum AICc is selected. Default is 0.
    subsample_n : int, optional
        Cell count to subsample for degree selection (all methods). Default is 500.
    dropout_config : DropoutConfig or None, optional
        Dropout filter configuration (see ``dropout_filter``).
    progress_callback : callable or None, optional
        Function with signature (current, total, phase) for reporting per-gene
        progress (used for GUI progress bar).
    cv_rule : str, optional
        Degree selection rule for CV methods: "none" or "classic_1se" (1-SE rule).
        See ``select_degree_by_cv`` for details. Default is "none".

    Returns
    -------
    fit_df : pandas.DataFrame
        One row per selected gene. Columns: ``gene`` (name), ``coeffs``
        (polynomial coefficients in descending order from ``np.polyfit``),
        ``r2``, ``rmse``, ``optimized_degree``, ``n_total`` (cells before
        dropout filtering), ``n_fitted`` (cells used in the final fit),
        ``cv_mae`` (filled when degree_selection == "cv_mae", else NaN),
        ``delta_aicc`` (filled when degree_selection == "aicc", else NaN)
        (both are NaN when degree is fixed).
    dropout_masks : dict
        Dropout mask dictionary as computed for all genes (for downstream
        visualization/filtering).
    retained_cell_indices : np.ndarray or None
        Indices used in sampling for degree selection (if subsampling applied),
        else None.

    Raises
    ------
    InsufficientSamplesForCVError
        If ``degree_selection == 'cv_mae'`` and ``select_degree_by_cv`` finds
        ``n_samples <= cv_folds`` after subsampling/dropout filtering for some gene.

    Notes
    -----
    This function is designed to be called once per 'Fit' action on Tab2 in the GUI.
    """
    x = pc1_scores.astype(np.float64)
    n_cells = len(x)

    # --- Dropout mask preparation ---
    filter_dropouts = dropout_config.filter_dropouts if dropout_config else False
    dropout_masks = compute_dropout_masks(X, gene_names, dropout_config)

    # --- Subsampling for model selection ---
    retained_cell_indices = None
    if subsample_n is not None and n_cells > subsample_n:
        rng = np.random.RandomState(0)
        retained_cell_indices = np.sort(rng.choice(n_cells, subsample_n, replace=False))

    # --- Degree selection per gene ---
    n_selected = len(selected_gene_indices)
    selected_degrees: dict[int, int] = {}
    selection_metrics: dict[int, float] = {}
    var_y_used_cache: dict[int, float] = {}

    for count, i in enumerate(selected_gene_indices, 1):
        y = X[:, i].astype(np.float64)
        gene_name = gene_names[i]

        if degree_selection == "manual":
            x_used, y_used = _prepare_xy(
                x, y, gene_name, retained_cell_indices, filter_dropouts, dropout_masks
            )
            selected_degrees[i] = degree
            selection_metrics[i] = float("nan")
            var_y_used_cache[i] = float(np.var(y_used))
        elif degree_selection == "aicc":
            x_used, y_used = _prepare_xy(
                x, y, gene_name, retained_cell_indices, filter_dropouts, dropout_masks
            )
            d_sel, delta_aicc, var_y = select_degree_by_aicc(
                x_used,
                y_used,
                max_degree=max_degree,
                aicc_diff_leq=aicc_diff_leq,
            )
            selected_degrees[i] = d_sel
            selection_metrics[i] = delta_aicc
            var_y_used_cache[i] = var_y
        elif degree_selection == "cv_mae":
            x_used, y_used = _prepare_xy(
                x, y, gene_name, retained_cell_indices, filter_dropouts, dropout_masks
            )
            d_sel, cv_mae_val, var_y = select_degree_by_cv(
                x_used,
                y_used,
                max_degree=max_degree,
                cv_folds=cv_folds,
                cv_rule=cv_rule,
            )
            selected_degrees[i] = d_sel
            selection_metrics[i] = cv_mae_val
            var_y_used_cache[i] = var_y

        if progress_callback:
            progress_callback(count, n_selected, "selecting")

    gc.collect()

    # --- Main polynomial fitting loop (per gene) ---
    results: list[dict] = []

    for count, i in enumerate(selected_gene_indices, 1):
        d = selected_degrees[i]
        y = X[:, i].astype(np.float64)
        gene_name = gene_names[i]

        x_used, y_used = _prepare_xy(
            x, y, gene_name, retained_cell_indices, filter_dropouts, dropout_masks
        )
        if filter_dropouts:
            n_total = (
                len(x[retained_cell_indices]) if retained_cell_indices is not None else n_cells
            )
        else:
            n_total = len(x_used)
        n_fitted = len(x_used)

        # f_j(x) = c_0 + c_1*x + ... + c_d*x^d; np.polyfit(x,y,0) → [mean(y)] for d=0
        coef_used = np.polyfit(x_used, y_used, d)

        # R² and RMSE computed on the fitting data (x_used, y_used), not all cells
        var_y_used = var_y_used_cache[i]
        y_pred_used = np.polyval(coef_used, x_used)
        mse_used = float(np.mean((y_used - y_pred_used) ** 2))
        rmse_used = float(np.sqrt(mse_used))
        # R² = 1 − MSE/Var(y); undefined (→ NaN) when Var(y) ≈ 0
        r2_used = float("nan") if var_y_used < 1e-10 else float(1.0 - mse_used / var_y_used)

        metric_val = selection_metrics[i]

        results.append(
            {
                "gene": gene_name,
                "coeffs": coef_used.tolist(),
                "r2": r2_used,
                "rmse": rmse_used,
                "optimized_degree": d,
                "n_total": n_total,
                "n_fitted": n_fitted,
                "cv_mae": metric_val if degree_selection == "cv_mae" else float("nan"),
                "delta_aicc": metric_val if degree_selection == "aicc" else float("nan"),
            }
        )

        if progress_callback:
            progress_callback(count, n_selected, "fitting")

    fit_df = pd.DataFrame(results)
    return fit_df, dropout_masks, retained_cell_indices
