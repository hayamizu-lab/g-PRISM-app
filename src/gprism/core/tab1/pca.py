"""
Principal Component Analysis for g-PRISM.

This module provides the core PCA computation used in Tab 1 of the g-PRISM
pipeline.  Given a preprocessed expression matrix (cells x genes), it performs
optional centering and scaling, then runs PCA via scikit-learn.

The function is intentionally kept free of any GUI or Qt dependencies so that
it can be used from both the GUI worker thread and future CLI/scripting
workflows.
"""

from __future__ import annotations

import gc

import numpy as np
from sklearn.decomposition import PCA as _PCA


def run_pca(
    X: np.ndarray,
    *,
    centering: bool = True,
    scaling: bool = True,
    n_components: int = 2,
) -> tuple[np.ndarray, np.ndarray]:
    """Run PCA on a (cells x genes) expression matrix.

    Processing steps
    ----------------
    1. Replace NaN / Inf values in the input with 0.
    2. Convert to float64 for numerical stability.
    3. Optionally mean-center each column (gene).
    4. Optionally scale each column to unit variance (std < 1e-6 treated as 1).
    5. Replace any NaN / Inf introduced by centering/scaling with 0.
    6. Fit PCA (scikit-learn) and return scores + explained-variance ratios.

    Parameters
    ----------
    X : np.ndarray, shape (n_cells, n_genes)
        Preprocessed expression matrix.  Typically float32 from the
        preprocessing pipeline; converted internally to float64.
    centering : bool, default True
        Subtract the column mean before PCA.
    scaling : bool, default True
        Divide each column by its standard deviation before PCA.
    n_components : int, default 2
        Number of principal components to compute.

    Returns
    -------
    scores : np.ndarray, shape (n_cells, n_components)
        PCA scores (projections onto principal axes).
    explained_variance_ratio : np.ndarray, shape (n_components,)
        Fraction of total variance explained by each component.
    """
    if not np.isfinite(X).all():
        X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)

    X_work = X.astype(np.float64)

    if centering:
        X_work -= X_work.mean(axis=0)
    if scaling:
        std = X_work.std(axis=0)
        std[std < 1e-6] = 1.0
        X_work /= std

    bad = ~np.isfinite(X_work)
    if bad.any():
        X_work[bad] = 0.0

    pca_obj = _PCA(n_components=n_components)
    scores = pca_obj.fit_transform(X_work)

    del X_work
    gc.collect()

    return scores, pca_obj.explained_variance_ratio_
