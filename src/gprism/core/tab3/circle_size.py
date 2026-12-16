"""
Circle size for the Global Dynamics Map (Tab 3).

The code sets matplotlib scatter area ``area_j`` (not radius).  Apparent
radius scales as sqrt(area_j).  Size is independent of classification
and reflects preprocessed-expression variability ``range_j``.

Enlarges the top x% of genes and sets area proportional to
``range_j - range_cut``.
"""

import numpy as np
import pandas as pd

# Display name used in GUI labels, figure footer, and exported settings TXT.
SIZE_METHOD_LABEL_AREA_PROP_RANGE = "area ∝ range"

_AREA_BASELINE = 3.0
_AREA_TOP_MIN = 4.0
_AREA_TOP_SPAN = 56.0  # so area runs from 4 to 60 in the top set


def top_tier_sizes(
    sizing_input: np.ndarray,
    top_pct: float,
    n_genes: int,
) -> np.ndarray:
    """Map ``range_j`` to matplotlib scatter area for each gene.

    Genes at or above the ``(100 - top_pct)`` percentile of *sizing_input*
    form the top set; all other genes receive baseline area 3::

        area_j = 4 + 56 * (range_j - range_cut) / (range_max - range_cut)

    Parameters
    ----------
    sizing_input : np.ndarray, shape (n_genes,)
        Per-gene ``range_j`` (or another higher-is-more-variable metric).
    top_pct : float
        Percentage (0–100) of genes to enlarge.
    n_genes : int
        Total number of genes.

    Returns
    -------
    np.ndarray, shape (n_genes,)
        Scatter-plot ``s`` (area) for each gene.
    """
    cutoff = np.percentile(sizing_input, 100.0 - top_pct)
    top_mask = sizing_input >= cutoff
    sizes = np.full(n_genes, _AREA_BASELINE)
    # EDGE: no genes meet cutoff -> keep baseline area for all genes
    if not np.any(top_mask):
        return sizes

    top_vals = sizing_input[top_mask]
    # area_j = 4 + 56 * (range_j - range_cut) / (range_max - range_cut)
    denom = max(float(top_vals.max() - cutoff), 1e-12)
    val_norm = (top_vals - cutoff) / denom
    sizes[top_mask] = _AREA_TOP_MIN + _AREA_TOP_SPAN * val_norm
    return sizes


def compute_sizes(
    dynamic_df: pd.DataFrame,
    expr_range_top_pct: float = 5.0,
    lower_pct: int = 0,
    upper_pct: int = 100,
) -> np.ndarray:
    """Compute marker areas from each gene's expression range (pct_upper − pct_lower).

    Parameters
    ----------
    dynamic_df : pd.DataFrame
        Gene summary table (one row per gene).  Must contain
        ``pct_<lower_pct>`` and ``pct_<upper_pct>`` columns.
    expr_range_top_pct : float
        Percentage of top genes to enlarge (default 5.0).
    lower_pct, upper_pct : int
        Percentile bounds used to define ``range_j``.

    Returns
    -------
    np.ndarray, shape (n_genes,)
        Matplotlib ``s`` parameter (scatter marker area) for each gene.

    Raises
    ------
    ValueError
        If the required percentile columns are absent.
    """
    n_genes = len(dynamic_df)

    lower_col = f"pct_{lower_pct}"
    upper_col = f"pct_{upper_pct}"
    # GUARD: missing percentile columns -> raise explicit ValueError
    if lower_col not in dynamic_df.columns or upper_col not in dynamic_df.columns:
        raise ValueError(
            f"Circle size requires columns {lower_col!r} and {upper_col!r}; "
            f"found {list(dynamic_df.columns)}."
        )
    sizing_input = (dynamic_df[upper_col].values - dynamic_df[lower_col].values).astype(np.float64)
    return top_tier_sizes(sizing_input, expr_range_top_pct, n_genes)
