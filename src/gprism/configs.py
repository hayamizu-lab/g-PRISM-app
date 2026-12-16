"""
gprism.configs
==============

Dataclasses for setting parameters used in the analysis pipeline.

Classes
-------
PreprocessConfig
    QC filtering, normalization, and sampling settings for
    the preprocessing pipeline (Tab 0).
PcaConfig
    Whether Z-score standardization was done before PCA (Tab 1).
DropoutConfig
    Near-zero expression point filtering settings for polynomial
    curve fitting (Tab 2 / Tab 3).
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass
class PreprocessConfig:
    """
    Configuration object for the preprocessing pipeline (Tab 0: Preprocessing).

    Attributes
    ----------
    filter_cells : bool
        Whether to filter cells/samples with too few expressed genes.
    min_genes : int
        Minimum number of expressed genes required for a cell/sample to be kept.
    filter_max_genes : bool
        Whether to remove cells/samples with excessively high numbers of expressed genes.
    max_genes : int
        Upper threshold for number of genes expressed per cell/sample.

    filter_genes : bool
        Whether to remove genes with too few expressing cells/samples.
    min_cells : int
        Minimum number of expressing cells/samples required for a gene to be retained.

    filter_mt : bool
        Whether to filter cells/samples with high percent mitochondrial gene expression.
    max_pct_mt : float
        Maximum allowable percent of mitochondrial genes per cell/sample.

    library_size_scaling : bool
        Whether to normalize total expression per sample/library ("Library size scaling" in GUI).
        In bulk data, shown as "Equalize total expression per sample".
    size_factor : float or None
        Target total count per cell/sample (if None, median total is used automatically).

    log_transform : bool
        Whether to apply log₂(1 + value) to expression values.

    sampling_enabled : bool
        Enable random downsampling of cells/samples (useful for large datasets).
    n_cells_sample : int
        Number of cells/samples to retain during random sampling.
    random_seed : int or None
        Random seed for reproducible subsampling (None uses global RNG).

    Notes
    -----
    Centering and z-scaling (z-score standardization for PCA) are NOT part of
    this config.  They belong to :class:`PcaConfig`, because they are applied
    only before PCA (Tab 1) and not during the preprocessing pipeline that
    produces the expression matrix used by Tab 2 / Tab 3.
    """

    # Filtering cells/samples
    filter_cells: bool = True
    min_genes: int = 200
    filter_max_genes: bool = True
    max_genes: int = 8500

    # Filtering genes
    filter_genes: bool = True
    min_cells: int = 3

    # Mitochondrial content filtering
    filter_mt: bool = False
    max_pct_mt: float = 20.0

    # Library size normalization
    library_size_scaling: bool = False
    size_factor: float | None = None

    # Logarithmic transformation (log₂(1 + value) when enabled)
    log_transform: bool = False

    # Sampling
    sampling_enabled: bool = False
    n_cells_sample: int = 2000
    random_seed: int | None = None


@dataclass
class PcaConfig:
    """Z-score standardization settings applied before PCA (Tab 1: PCA).

    Attributes
    ----------
    centering : bool
        Whether to center the data (mean 0) before PCA.
    scaling : bool
        Whether to z-scale the data (std 1) before PCA.

    Notes
    -----
    Centering and z-scaling are NOT part of the preprocessing pipeline (PreprocessConfig).
    They are applied only before PCA (Tab 1) and not during the preprocessing pipeline that
    produces the expression matrix used by Tab 2 / Tab 3.
    """

    centering: bool = True
    scaling: bool = True


@dataclass
class DropoutConfig:
    """Dropout filtering settings for polynomial curve fitting (Tab2 and Tab3).

    These fields control which near-zero expression points are excluded
    *during* curve fitting.  They are semantically independent of the
    preprocessing pipeline (PreprocessConfig). The user can even use
    different dropout filtering configurations for Tab 2 and for Tab 3.

    Attributes
    ----------
    filter_dropouts : bool
        Whether to apply dropout (near-zero point) filtering before fitting.
    dropout_threshold_pct : float
        Percent-of-range cutoff: a cell is treated as dropout for a gene
        when its expression < (max - min) x dropout_threshold_pct / 100.
        (But filtering is skipped for genes with a high dropout rate.)
    """

    filter_dropouts: bool = False
    dropout_threshold_pct: float = 1.0
