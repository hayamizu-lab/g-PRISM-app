"""
Preprocessing Module for g-PRISM
=================================

This module implements a configurable preprocessing pipeline for
single-cell and bulk expression data. The preprocessed data are
used in Tab 2 and in Tab 3. Tab 1 further applies Z-score standardization.

Pipeline Steps (controllable via PreprocessConfig):
    0. Random cell/sample subsampling (downsampling oversized datasets)
    1. Cell filtering by minimum expressed gene count
    2. Gene filtering based on the number of expressing cells/samples
    3. Cell filtering by maximum expressed gene count
    4. Removal of cells/samples with high mitochondrial gene content
    5. Library size scaling/normalization
    6. Log₂(x+1) transformation

Note: Centering and scaling (z-score standardization for PCA) are NOT performed
here.  They are controlled by PcaConfig and applied in Tab1Worker before PCA.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd

from gprism.configs import PreprocessConfig


def run_preprocessing(
    df: pd.DataFrame,
    config: PreprocessConfig,
    progress_cb: Callable[[str], None] | None = None,
) -> pd.DataFrame:
    """
    Run multi-step preprocessing on input expression data.

    The pipeline applies zero or more of the following steps in order, according
    to the configuration:
        0. Random sampling (downsampling cells/samples)
        1. Cell/sample filtering by minimum expressed gene count
        2. Gene filtering by expressing cells/samples count
        3. Cell/sample filtering by maximum expressed gene count
        4. Filtering by percent mitochondrial gene content
        5. Library size normalization (scaling)
        6. Logarithmic transformation (log(x+1))

    All steps are applied to a copy of the input DataFrame.

    Parameters
    ----------
    df : pd.DataFrame
        Expression DataFrame (rows = cells/samples, columns = genes).
        Values must be non-negative.
    config : PreprocessConfig
        Pipeline settings controlling which steps to apply.
    progress_cb : Callable[[str], None] or None, optional
        Receives log strings for progress reporting; prints to stdout if None.

    Returns
    -------
    pd.DataFrame
        Preprocessed expression DataFrame (float32).

    Notes
    -----
    Centering and scaling for PCA (Z-score standardization) are NOT
    applied here; they are controlled by ``PcaConfig`` and applied in
    Tab 1 before PCA.
    """

    def log(msg: str):
        if progress_cb:
            progress_cb(msg)
        else:
            print(msg)

    log(f"Preprocessing start: {df.shape[0]} cells × {df.shape[1]} genes")

    # ------------------------------------------------------------------
    # 0. RANDOM SAMPLING
    # -- GUI: "Random sampling" checkbox & n_cells_sample numeric
    # ------------------------------------------------------------------
    if config.sampling_enabled:
        n_total = len(df)
        n_sample = min(config.n_cells_sample, n_total)
        if n_sample < n_total:
            # Use optional random seed in config, else use current RNG state
            rng = np.random.default_rng(config.random_seed)
            sample_idx = rng.choice(n_total, n_sample, replace=False)
            df = df.iloc[sample_idx]
            log(
                f"  random_sampling: {n_total} → {n_sample} cells ({100 * n_sample / n_total:.1f}%)"
            )

    # ------------------------------------------------------------------
    # 1. CELL/SAMPLE FILTERING BY MINIMUM EXPRESSED GENE COUNT
    # -- GUI: "Min genes per cell/sample"
    # ------------------------------------------------------------------
    if config.filter_cells:
        n_genes_per_cell = (df > 0).sum(axis=1)
        mask = n_genes_per_cell >= config.min_genes
        df = df.loc[mask]
        log(f"  filter_cells (min_genes={config.min_genes}): {mask.sum()} / {len(mask)} cells kept")

    # ------------------------------------------------------------------
    # 2. GENE FILTERING BY NUMBER OF EXPRESSING CELLS/SAMPLES
    # -- GUI: "Min cells/samples per gene"
    # ------------------------------------------------------------------
    if config.filter_genes:
        n_cells_per_gene = (df > 0).sum(axis=0)
        mask = n_cells_per_gene >= config.min_cells
        df = df.loc[:, mask]
        log(f"  filter_genes (min_cells={config.min_cells}): {mask.sum()} / {len(mask)} genes kept")

    # ------------------------------------------------------------------
    # 3. CELL/SAMPLE FILTERING BY MAXIMUM EXPRESSED GENE COUNT
    # -- GUI: "Max genes per cell/sample"
    # ------------------------------------------------------------------
    if config.filter_max_genes:
        # Recompute n_genes_per_cell after gene filtering in step 2.
        # Exclude cells with detected genes > max_genes (retain n_genes_per_cell <= max_genes).
        n_genes_per_cell = (df > 0).sum(axis=1)
        mask = n_genes_per_cell <= config.max_genes
        if mask.sum() == 0:
            log(
                f"  filter_max_genes: WARNING - all cells would be removed "
                f"(max_genes={config.max_genes}), skipped"
            )
        else:
            df = df.loc[mask]
            log(
                f"  filter_max_genes (max_genes={config.max_genes}): "
                f"{mask.sum()} / {len(mask)} cells kept"
            )

    # ------------------------------------------------------------------
    # 4. REMOVE HIGH MITOCHONDRIAL CONTENT CELLS/SAMPLES
    # -- GUI: "Filter cells/samples by percent mitochondrial genes"
    #         Only for scRNA-seq; is a no-op on bulk or if MT- genes not found.
    # ------------------------------------------------------------------
    if config.filter_mt:
        # Find mitochondrial genes prefixed with MT- (case-insensitive)
        mt_mask = df.columns.str.upper().str.startswith("MT-")
        mt_genes = df.columns[mt_mask]
        if len(mt_genes) > 0:
            total_counts = df.sum(axis=1)
            mt_counts = df[mt_genes].sum(axis=1)
            # Compute percent MT for each cell/sample; avoid division by zero
            pct_mt = mt_counts / total_counts.replace(0, np.nan) * 100
            mask = pct_mt.fillna(0) < config.max_pct_mt
            if mask.sum() == 0:
                log(
                    f"  filter_mt: WARNING - all cells would be removed "
                    f"(max_pct_mt={config.max_pct_mt}%), skipped"
                )
            else:
                df = df.loc[mask]
                log(
                    f"  filter_mt (max_pct_mt={config.max_pct_mt}%): "
                    f"{mask.sum()} / {len(mask)} cells kept"
                )
        else:
            log("  filter_mt: MT- genes not found, skipped")

    # ------------------------------------------------------------------
    # 5. LIBRARY SIZE NORMALIZATION / SCALING
    # -- GUI: "Library size scaling (scRNA-seq)" or "Equalize total expression (bulk)"
    #         Applies to each cell/sample independently
    #         Default is to scale total to median count.
    # ------------------------------------------------------------------
    if config.library_size_scaling:
        X = df.values.astype(np.float32)
        total = X.sum(axis=1, keepdims=True)  # Shape: (n_samples, 1)

        # If no explicit target size_factor, use median of totals (robust).
        if config.size_factor is None:
            sf = float(np.median(total))
        else:
            sf = float(config.size_factor)

        # Avoid division by zero (cells/samples with all zeros get scaled to zero)
        total[total == 0] = 1.0
        X = X / total * sf
        df = pd.DataFrame(X, index=df.index, columns=df.columns)
        log(f"  library_size_scaling: size_factor={sf:.1f}")

    # ------------------------------------------------------------------
    # 6. LOGARITHMIC TRANSFORMATION log₂(x+1)
    # -- GUI: "Log transformation (log₂(1+value))"
    # ------------------------------------------------------------------
    if config.log_transform:
        X = df.values.astype(np.float32)
        X = np.log2(X + 1)
        df = pd.DataFrame(X, index=df.index, columns=df.columns)
        log("  log_transform: log2(x+1)")

    log(f"Preprocessing done: {df.shape[0]} cells × {df.shape[1]} genes")
    df = df.astype("float32")
    return df
