"""
Pre-fitting dropout filter shared by Tab 2 and Tab 3.

A cell is treated as a dropout for gene j if its expression is below
``(max − min) × dropout_threshold_pct / 100``.  Genes where more than
30 % of cells qualify as dropouts are not filtered (the mask is omitted).
"""

from __future__ import annotations

import numpy as np

from gprism.configs import DropoutConfig


def compute_dropout_masks(
    X: np.ndarray,
    gene_names: list[str],
    dropout_config: DropoutConfig | None = None,
) -> dict[str, np.ndarray]:
    """
    Compute per-gene dropout masks for the expression matrix.

    A cell is marked as a dropout for gene j when its expression value is
    below the threshold ``(max_j − min_j) × dropout_threshold_pct / 100``.
    Genes where the dropout rate ≥ 30 % are excluded from the result (all
    cells retained for those genes).

    Parameters
    ----------
    X : np.ndarray, shape (n_cells, n_genes)
        Preprocessed expression matrix.
    gene_names : list of str
        Gene names (length n_genes, matching columns of X).
    dropout_config : DropoutConfig or None, optional
        Configuration with ``filter_dropouts`` (bool) and
        ``dropout_threshold_pct`` (float).  Returns ``{}`` when None or
        when ``filter_dropouts`` is False.

    Returns
    -------
    dict of str -> np.ndarray of bool
        Per-gene boolean masks (True = dropout cell).  Empty dict when
        filtering is disabled or no gene has qualifying dropouts.
    """
    if dropout_config is None or not dropout_config.filter_dropouts:
        return {}

    dropout_threshold_pct = dropout_config.dropout_threshold_pct

    n_genes = X.shape[1]
    masks: dict[str, np.ndarray] = {}

    for i in range(n_genes):
        y = X[:, i].astype(np.float64)
        y_range = np.max(y) - np.min(y)
        threshold = y_range * (dropout_threshold_pct / 100.0)
        # Cells with expression below threshold are treated as dropouts
        is_dropout = y < threshold
        dropout_rate = np.sum(is_dropout) / len(y)
        # Exclude genes with too many dropouts for stability in fitting
        if dropout_rate < 0.30 and np.any(is_dropout):
            masks[gene_names[i]] = is_dropout

    return masks


def apply_dropout_filter(
    x: np.ndarray,
    y: np.ndarray,
    gene_name: str,
    dropout_masks: dict[str, np.ndarray],
    retained_cell_indices: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Apply the pre-computed dropout mask for one gene to (x, y).

    Parameters
    ----------
    x : np.ndarray
        1D covariate array (e.g., pseudotime) for all cells or a subset.
    y : np.ndarray
        1D response array (e.g., expression) for one gene.
    gene_name : str
        Name of the gene; used as key into *dropout_masks*.
    dropout_masks : dict of str -> np.ndarray of bool
        Per-gene dropout masks as returned by ``compute_dropout_masks``.
    retained_cell_indices : np.ndarray, optional
        If given, restrict x and y to this index subset before masking
        (used when subsampling cells for degree selection).

    Returns
    -------
    filtered_x : np.ndarray
        x with dropout cells removed.
    filtered_y : np.ndarray
        y with dropout cells removed.

    Notes
    -----
    If *gene_name* is absent from *dropout_masks*, x and y are returned
    unchanged.
    """
    if gene_name not in dropout_masks:
        return x, y

    mask = dropout_masks[gene_name]
    if retained_cell_indices is not None:
        mask = mask[retained_cell_indices]
    return x[~mask], y[~mask]
