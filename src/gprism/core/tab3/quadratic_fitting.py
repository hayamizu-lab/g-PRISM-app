"""
Quadratic polynomial fitting for the Tab 3 Global Dynamics Map.

For every gene in the expression matrix, a degree-2 polynomial
``y = a x^2 + b x + c`` is fitted along the PC1 pseudotime axis.
The fitted coefficients, average rate of change (``avg_rate``), and
goodness-of-fit metrics are returned as a single DataFrame.

Post-fitting supplementary statistics (expression range and per-gene
percentiles) are computed separately in ``gprism.core.tab3.circle_metrics``.
"""

import gc
from collections.abc import Callable

import numpy as np
import pandas as pd

from gprism.configs import DropoutConfig
from gprism.core.tab2tab3shared.dropout_filter import apply_dropout_filter, compute_dropout_masks


def fit_all_genes_d2(
    X: np.ndarray,
    gene_names: list[str],
    pc1_scores: np.ndarray,
    dropout_config: DropoutConfig | None = None,
    progress_callback: Callable[..., None] | None = None,
) -> tuple[pd.DataFrame, dict]:
    """Fit a degree-2 polynomial to every gene along PC1 pseudotime.

    Parameters
    ----------
    X : np.ndarray, shape (n_cells, n_genes)
        Preprocessed expression matrix.
    gene_names : list[str]
        Gene names matching columns of *X*.
    pc1_scores : np.ndarray, shape (n_cells,)
        Confirmed PC1 pseudotime scores.
    dropout_config : DropoutConfig or None, optional
        Dropout filtering config.
    progress_callback : callable or None, optional
        ``(current, total)`` progress callback for GUI.

    Returns
    -------
    fit_df : pd.DataFrame
        One row per gene with columns: ``gene``, ``a``/``b``/``c``
        (polynomial coefficients), ``coeffs`` (list ``[a, b, c]``),
        ``avg_rate`` (\\overline{f'_j} = a_j(x_start+x_end)+b_j), ``r2``, ``rmse``,
        ``n_total``, ``n_fitted``, ``optimized_degree`` (always ``"-"``).
    dropout_masks : dict
        Dropout masks from ``compute_dropout_masks``.
    """
    # Convert pseudotime scores to float64 and determine [x_start, x_end] on PC1
    x = pc1_scores.astype(np.float64)
    x_start, x_end = float(x.min()), float(x.max())
    n_genes = X.shape[1]

    # Parameter for whether to apply dropout filter
    filter_dropouts = dropout_config.filter_dropouts if dropout_config else False
    # Compute dropout masks for all genes according to configuration
    dropout_masks = compute_dropout_masks(X, gene_names, dropout_config)

    # --- Preallocate result arrays for performance; One result per gene ---
    n_cells = X.shape[0]
    # Keep a and b in float64 until avg_rate is formed, then store columns as float32.
    a_arr = np.empty(n_genes, dtype=np.float64)  # Quadratic coefficient
    b_arr = np.empty(n_genes, dtype=np.float64)  # Linear coefficient
    c_arr = np.empty(n_genes, dtype=np.float32)  # Constant coefficient
    coefs_all: list[list[float] | None] = [None] * n_genes  # To store all coefficients as lists

    r2_arr = np.empty(n_genes, dtype=np.float32)  # Coefficient of determination
    rmse_arr = np.empty(n_genes, dtype=np.float32)  # Root Mean Squared Error
    n_total_arr = np.empty(n_genes, dtype=np.int32)
    n_fitted_arr = np.empty(n_genes, dtype=np.int32)

    # --- Fit quadratic curve for each gene (dropout-filtered if required) ---
    for i in range(n_genes):
        y = X[:, i].astype(np.float64)
        gene_name = gene_names[i]

        # Dropout filter (if enabled for this gene)
        x_used, y_used = x, y
        if filter_dropouts and gene_name in dropout_masks:
            x_used, y_used = apply_dropout_filter(x_used, y_used, gene_name, dropout_masks)

        n_total_arr[i] = n_cells
        n_fitted_arr[i] = len(x_used)

        # Fit degree-2 (quadratic) polynomial: y = a*x^2 + b*x + c
        coef_used = np.polyfit(x_used, y_used, 2)
        coefs_all[i] = coef_used.tolist()
        a_arr[i], b_arr[i], c_arr[i] = coef_used[0], coef_used[1], coef_used[2]

        # R² and RMSE computed on the fitting data (x_used, y_used), not all cells
        y_pred_used = np.polyval(coef_used, x_used)
        mse_used = float(np.mean((y_used - y_pred_used) ** 2))
        rmse_arr[i] = float(np.sqrt(mse_used))
        var_y_used = float(np.var(y_used))
        # R² = 1 − MSE/Var(y); undefined (→ NaN) when Var(y) ≈ 0
        r2_arr[i] = float("nan") if var_y_used < 1e-10 else float(1.0 - mse_used / var_y_used)

        # Update GUI progress bar every 100 genes, or at the end
        if progress_callback and (i % 100 == 0 or i == n_genes - 1):
            progress_callback(i + 1, n_genes)

    # \overline{f'_j} = a_j (x_start + x_end) + b_j  (float64 coefficients)
    avg_rate = a_arr * (x_start + x_end) + b_arr

    gc.collect()

    fit_df = pd.DataFrame(
        {
            "gene": gene_names,
            "a": a_arr.astype(np.float32),
            "b": b_arr.astype(np.float32),
            "c": c_arr,
            "coeffs": coefs_all,
            "avg_rate": avg_rate.astype(np.float32),
            "r2": r2_arr,
            "rmse": rmse_arr,
            "n_total": n_total_arr,
            "n_fitted": n_fitted_arr,
            "optimized_degree": "-",
        }
    )

    return fit_df, dropout_masks
