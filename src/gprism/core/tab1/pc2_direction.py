"""
Cosmetic helper for orienting the PC2 axis in PCA plots.

Unlike PC1 -- whose direction encodes the immature-to-mature pseudotime and
is therefore inferred from marker-gene expression (see ``pc1_direction.py``)
-- the sign of PC2 has no biological or analytical meaning: PC2 is not used
anywhere in Tab2 or Tab3.  This module exists purely for aesthetic reasons,
so that PCA plots do not flip vertically at random between runs.

For convenience, the densely populated side of the PC2 distribution is
placed at the bottom of the plot and the sparse tail at the top.  Sample
skewness is used as a cheap proxy for asymmetry:

  - ``skew(pc2) >= 0`` : dense cluster already at the bottom -- no flip.
  - ``skew(pc2) <  0`` : dense cluster on top -- flip the axis.

No maturity / immaturity marker genes are consulted; the decision depends
only on the shape of the PC2 distribution.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import skew


def infer_pc2_flip(pc2: np.ndarray) -> bool:
    """Decide whether to negate PC2 so the dense side sits at the bottom.

    Parameters
    ----------
    pc2 : np.ndarray, shape (n_cells,)
        Raw PC2 scores.

    Returns
    -------
    bool
        ``True`` if the PC2 axis should be flipped (cosmetic only;
        downstream analyses are unaffected).
    """
    # skew(pc2) < 0  =>  dense cluster sits on top  =>  flip to send it down
    return bool(skew(pc2) < 0)
