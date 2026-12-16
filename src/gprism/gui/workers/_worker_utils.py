"""
gprism.gui.workers._worker_utils

Shared utility functions for Tab worker classes. These helpers handle progress
reporting, memory diagnostics, and cached data loading.
"""

import gc
import os

import numpy as np
import psutil

from gprism.core.tab0.preprocess import run_preprocessing
from gprism.io.data_loader import load_count_matrix


def mem_gb() -> float:
    """Return resident memory usage of the current process in gigabytes."""
    return float(psutil.Process(os.getpid()).memory_info().rss / 1e9)


PROGRESS_STEPS = {
    "loading": {"start": 0, "end": 5},
    "preprocessing": {"start": 5, "end": 15},
    "pca": {"start": 15, "end": 20},
    "fitting": {"start": 20, "end": 70},
    "classification": {"start": 70, "end": 75},
    "compute_curves": {"start": 75, "end": 100},
}


def emit_progress_value(
    progress_signal, step_name: str, current: int | None = None, total: int | None = None
):
    """Emit fractional progress (0-100) to the GUI progress bar.

    Parameters
    ----------
    progress_signal : Signal(int, int)
        Qt signal for progress bar updates.
    step_name : str
        Key into ``PROGRESS_STEPS`` for the current analysis stage.
    current, total : int, optional
        Sub-step progress within the stage.
    """
    step = PROGRESS_STEPS.get(step_name)
    if step is None:
        return
    if current is None or total is None:
        progress = step["end"]
    else:
        ratio = current / total if total > 0 else 0.0
        progress = int(step["start"] + (step["end"] - step["start"]) * ratio)
    progress_signal.emit(int(progress), 100)


def load_or_use_cache(config, progress_signal, progress_value_signal):
    """Load preprocessed matrix, using cached data when available.

    Parameters
    ----------
    config : TabWorkerInput
        Must carry ``cached_X``, ``cached_gene_names``, ``count_matrix_path``,
        ``matrix_orientation``, and ``preprocess_config``.
    progress_signal : Signal(str)
        For emitting log messages.
    progress_value_signal : Signal(int, int)
        For emitting progress bar updates.

    Returns
    -------
    X : np.ndarray
        Preprocessed count matrix (cells x genes).
    gene_names : list of str
        Feature (gene) names.
    """
    if config.cached_X is not None and config.cached_gene_names is not None:
        progress_signal.emit("Using cached preprocessed data.")
        return config.cached_X, config.cached_gene_names
    progress_signal.emit(f"Loading count matrix (no cache)...[{mem_gb():.2f}GB]")
    expr_df = load_count_matrix(
        config.count_matrix_path,
        matrix_orientation=config.matrix_orientation,
    )
    preproc_cfg = config.preprocess_config
    if preproc_cfg is not None:
        expr_df = run_preprocessing(expr_df, preproc_cfg, progress_cb=progress_signal.emit)
    emit_progress_value(progress_value_signal, "preprocessing")
    gene_names = list(expr_df.columns)
    X = expr_df.to_numpy(dtype=np.float32, copy=False)
    del expr_df
    gc.collect()
    return X, gene_names
