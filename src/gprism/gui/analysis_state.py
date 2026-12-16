"""
gprism.gui.analysis_state
=========================

Data container dataclasses for analysis configuration, shared state, and
per-tab worker results.

- ``Tab1State``: PCA results cached in ``MainWindow`` and shared with Tab 2 / Tab 3.
- ``TabWorkerInput``: All parameters needed to start an analysis run, passed to worker
  threads.
- ``Tab1Result`` / ``Tab2Result`` / ``Tab3Result``: Per-tab results emitted by workers
  and consumed by the corresponding controllers.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from gprism.configs import DropoutConfig, PcaConfig, PreprocessConfig


@dataclass
class Tab1State:
    """Tab 1 PCA results cached in ``MainWindow`` and shared across tabs.

    Attributes
    ----------
    current_pc1_coordinates : np.ndarray or None
        PC1 display coordinates (auto-flip + manual flip applied).
    current_pc2_coordinates : np.ndarray or None
        PC2 display coordinates (auto-flip + manual flip applied).
    pc1_contribution_rate : float or None
        PC1 explained variance ratio (0–1).
    pc2_contribution_rate : float or None
        PC2 explained variance ratio (0–1).
    n_cells : int or None
        Number of cells/samples after preprocessing.
    n_genes : int or None
        Number of genes after preprocessing.
    input_n_cells : int or None
        Number of cells/samples in the raw input.
    input_n_genes : int or None
        Number of genes in the raw input.
    flip_pc1, flip_pc2 : bool
        Whether the user toggled axis flipping in the GUI.
    preprocessed_X : np.ndarray or None
        Preprocessed expression matrix (cached for Tab 2 / Tab 3 reuse).
    gene_names : list[str] or None
        Gene names corresponding to columns of preprocessed_X.
    cell_ids : list[str] or None
        Cell/sample identifiers corresponding to rows of preprocessed_X.
    confirmed_pc1 : np.ndarray or None
        PC1 scores after direction confirmation (may be sign-flipped).
    """

    current_pc1_coordinates: np.ndarray | None = None
    current_pc2_coordinates: np.ndarray | None = None
    pc1_contribution_rate: float | None = None
    pc2_contribution_rate: float | None = None
    n_cells: int | None = None
    n_genes: int | None = None
    input_n_cells: int | None = None
    input_n_genes: int | None = None
    flip_pc1: bool = False
    flip_pc2: bool = False
    preprocessed_X: np.ndarray | None = None
    gene_names: list[str] | None = None
    cell_ids: list[str] | None = None
    confirmed_pc1: np.ndarray | None = None


@dataclass
class TabWorkerInput:
    """Configuration parameters for analysis execution in g-PRISM.

    This dataclass transports all relevant user settings, file paths, and preprocessing
    configurations from the GUI workflow panels to the backend worker threads.

    Parameters
    ----------
    count_matrix_path : Path or None
        Path to the raw count matrix file.
    selected_genes_input : str, Path, or None
        Gene selection input: a comma-separated string or a file path.
        ``None`` means all genes.
    matrix_orientation : str
        ``"cells_x_genes"`` or ``"genes_x_cells"``.
    polynomial_degree : int
        Degree for polynomial fitting.
    preprocess_config : PreprocessConfig or None
        Preprocessing pipeline settings (normalization, QC filtering, etc.).
    pca_config : PcaConfig or None
        Z-score standardization settings applied before PCA (Tab 1 only).
    dropout_config : DropoutConfig or None
        Dropout (near-zero point) filtering settings for curve fitting.
    fitting_config : dict or None
        Additional fitting/optimization settings.
    pc1_scores : np.ndarray or None
        Confirmed PC1 pseudotime (required by Tab2/Tab3).
    cached_X : np.ndarray or None
        Preprocessed expression matrix cached from Tab1.
    cached_gene_names : list[str] or None
        Gene names cached from Tab1.
    """

    count_matrix_path: Path | None = None
    selected_genes_input: str | Path | None = None

    matrix_orientation: str = "cells_x_genes"

    polynomial_degree: int = 2

    preprocess_config: PreprocessConfig | None = None
    pca_config: PcaConfig | None = None
    dropout_config: DropoutConfig | None = None
    fitting_config: dict[str, Any] | None = None

    pc1_scores: np.ndarray | None = None

    cached_X: np.ndarray | None = None
    cached_gene_names: list[str] | None = None


@dataclass
class Tab1Result:
    """Result emitted by Tab 1 (PCA) worker."""

    current_pc1_coordinates: np.ndarray
    """PC1 display coordinates (auto-flip applied)."""

    current_pc2_coordinates: np.ndarray
    """PC2 display coordinates."""

    pc1_contribution_rate: float
    """PC1 explained variance ratio (0–1)."""

    pc2_contribution_rate: float
    """PC2 explained variance ratio (0–1)."""

    n_cells: int
    """Number of cells/samples after preprocessing."""

    n_genes: int
    """Number of genes after preprocessing."""

    input_n_cells: int
    """Number of cells/samples in the raw input."""

    input_n_genes: int
    """Number of genes in the raw input."""

    preprocessed_X: np.ndarray
    """Preprocessed expression matrix."""

    gene_names: list[str]
    """Gene name list (columns of preprocessed_X)."""

    cell_ids: list[str]
    """Cell/sample ID list (rows of preprocessed_X)."""


@dataclass
class Tab2Result:
    """Result emitted by Tab 2 (selected-gene fitting) worker."""

    tab2_result_df: pd.DataFrame
    """Per-gene polynomial fitting results (one row per gene)."""

    selected_gene_curves: dict[str, Any]
    """Fitted curve data for each selected gene."""

    selected_genes: list[str] | None
    """Names of the fitted genes; ``None`` when all genes were fitted."""

    n_cells: int
    """Number of cells/samples after preprocessing."""

    n_genes: int
    """Number of genes after preprocessing."""


@dataclass
class Tab3Result:
    """Result emitted by Tab 3 (all-gene quadratic fitting) worker."""

    tab3_result_df: pd.DataFrame
    """All-gene quadratic fitting results; the controller appends ``dynamic_class``."""

    n_cells: int
    """Number of cells/samples after preprocessing."""

    n_genes: int
    """Number of genes after preprocessing."""
