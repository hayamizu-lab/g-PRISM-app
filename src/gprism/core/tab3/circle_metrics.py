"""
Per-gene supplementary metrics for Tab 3 circle sizing and table sorting.

After quadratic fitting (``quadratic_fitting.fit_all_genes_d2``), statistics such as
expression range and per-gene percentiles are computed here.  These feed the
Global Dynamics Map (circle sizes, overlays, sorting) and are kept in ``core/``
for testability without the GUI.

Computed metrics
----------------
- preprocessed_range (max − min of preprocessed expression values per gene)
- per-gene percentiles at 10 levels (P0 to P100)
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def compute_tab3_circle_metrics(
    X: np.ndarray,
    gene_names: list[str],
    fit_df: pd.DataFrame,
) -> pd.DataFrame:
    """Compute supplementary per-gene statistics after quadratic fitting.

    Parameters
    ----------
    X : np.ndarray, shape (n_cells, n_genes)
        Preprocessed expression matrix.
    gene_names : list[str]
        Gene names matching columns of *X*.
    fit_df : pd.DataFrame
        Output of ``fit_all_genes_d2`` (one row per gene).

    Returns
    -------
    pd.DataFrame
        A copy of *fit_df* augmented with the metrics listed in the module
        docstring.
    """
    df = fit_df.copy()
    n_genes = len(gene_names)

    # -- Preprocessed range (max - min of preprocessed expression values) ------------
    preprocessed_range = np.zeros(n_genes, dtype=np.float32)
    for i in range(n_genes):
        y = X[:, i]
        preprocessed_range[i] = np.max(y) - np.min(y)

    df["preprocessed_range"] = preprocessed_range

    # -- Per-gene percentiles ----------------------------------------------
    pct_levels = [0, 5, 10, 25, 40, 60, 75, 90, 95, 100]
    pct_array = np.zeros((n_genes, len(pct_levels)), dtype=np.float32)
    for i in range(n_genes):
        pct_array[i] = np.percentile(X[:, i], pct_levels)
    for j, p in enumerate(pct_levels):
        df[f"pct_{p}"] = pct_array[:, j]

    return df
