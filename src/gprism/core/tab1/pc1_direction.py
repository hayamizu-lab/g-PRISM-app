"""
Heuristic algorithm for choosing the biologically natural direction of the PC1 axis
based on the expression of the user-specified maturity/immaturity marker genes
(left: immature, right: mature).

The decision rule is based on Pearson correlation:
  - If both markers are provided, the correlation between PC1 and
    (maturity minus immaturity) expression is used.
  - If only an immaturity marker is provided, a positive correlation with PC1
    triggers a flip (immature cells should be on the left).
  - If only a maturity marker is provided, a negative correlation with PC1
    triggers a flip (mature cells should be on the right).
"""

from __future__ import annotations

import numpy as np


def infer_pc1_flip(
    pc1: np.ndarray,
    imm_expr: np.ndarray | None,
    mat_expr: np.ndarray | None,
) -> bool:
    """Determine whether to flip PC1 based on marker-gene expression.

    Parameters
    ----------
    pc1 : np.ndarray, shape (n_cells,)
        Raw PC1 scores.
    imm_expr : np.ndarray or None, shape (n_cells,)
        Expression values for the immaturity marker gene, or ``None``.
    mat_expr : np.ndarray or None, shape (n_cells,)
        Expression values for the maturity marker gene, or ``None``.

    Returns
    -------
    bool
        ``True`` if the PC1 axis should be negated for the biologically natural
        immature-to-mature orientation.
    """
    if imm_expr is not None and mat_expr is not None:
        diff = mat_expr - imm_expr
        corr = np.corrcoef(pc1, diff)[0, 1]
        return bool(corr < 0)

    if imm_expr is not None:
        corr = np.corrcoef(pc1, imm_expr)[0, 1]
        return bool(corr > 0)

    if mat_expr is not None:
        corr = np.corrcoef(pc1, mat_expr)[0, 1]
        return bool(corr < 0)

    return False
