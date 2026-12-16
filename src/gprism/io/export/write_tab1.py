"""
Tab 1 export helpers: PCA figures, PC1 coordinates CSV,
and settings+results text file.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from gprism.io.export.constants_export import TAB1_EXPORT, TabExportConfig
from gprism.io.export.write_common_txt import (
    _header_lines,
    _input_data_lines,
    _pca_result_lines,
    _pca_setting_lines,
    _preprocessing_result_lines,
    _preprocessing_setting_lines,
)


def _savefig_with_config(fig: Figure, path: Path, config: TabExportConfig) -> None:
    """Save a matplotlib Figure, optionally overriding its size."""
    if config.fix_figsize:
        w0, h0 = map(float, fig.get_size_inches())
        fig.set_size_inches(config.figsize)
        fig.savefig(path, dpi=config.dpi, bbox_inches="tight")
        fig.set_size_inches((w0, h0))
        fig.canvas.draw_idle()
    else:
        fig.savefig(path, dpi=config.dpi, bbox_inches="tight")


def write_pca_figures(
    stem: str,
    out: Path,
    pca_figures: dict[str, Figure],
    has_two_pca: bool,
    config: TabExportConfig = TAB1_EXPORT,
) -> None:
    """Save PCA figure(s) as PNG files.

    Parameters
    ----------
    stem : str
        File name stem (e.g. ``"RECODE"``).
    out : Path
        Output directory.
    pca_figures : dict[str, Figure]
        PCA figures; expected keys are ``'pca_plot'``, optionally ``'pca_plot_2'``.
    has_two_pca : bool
        Whether both immaturity and maturity figures are present.
    config : TabExportConfig
        DPI and optional fixed figure size for export.

    Raises
    ------
    RuntimeError
        If ``'pca_plot'`` key is missing.
    """
    if not pca_figures or "pca_plot" not in pca_figures:
        raise RuntimeError("PCA plot figure not available")

    if has_two_pca:
        _savefig_with_config(
            pca_figures["pca_plot"],
            out / f"{stem}_pca_immaturity.png",
            config,
        )
        _savefig_with_config(
            pca_figures["pca_plot_2"],
            out / f"{stem}_pca_maturity.png",
            config,
        )
    else:
        _savefig_with_config(pca_figures["pca_plot"], out / f"{stem}_pca.png", config)


def write_pc1_csv(
    pc1_scores: np.ndarray,
    cell_ids: list | None,
    path: Path,
) -> None:
    """Export pseudotime (PC1) coordinates to CSV.

    Parameters
    ----------
    pc1_scores : array-like
        PC1 coordinate per data point.
    cell_ids : list or None
        Labels for each data point.  Falls back to integer indices.
    path : Path
        Destination CSV file path.
    """
    labels = cell_ids if cell_ids else list(range(len(pc1_scores)))
    df = pd.DataFrame({"cell_label": labels, "PC1": pc1_scores})
    df.to_csv(path, index=False)


def write_tab1_settings_and_results_txt(
    path: Path,
    settings: dict,
    results: dict,
    log_text: str | None = None,
) -> None:
    """Write ``*_settings_and_results.txt`` for Tab 1 (PCA).

    Sections: ``[Input data]``, ``[Preprocessing setting]``,
    ``[Preprocessing result]``, ``[PCA … setting]``, ``[PCA … result]``,
    and optionally ``[Analysis log]``.

    Parameters
    ----------
    path : Path
        Destination file path.
    settings : dict
        Common settings from ``_collect_common_settings()``.
    results : dict
        Tab 1 results (input/preprocessed matrix sizes, PC1/PC2 variance,
        PC1 direction).
    log_text : str or None
        When not ``None``, appended under ``[Analysis log]`` at the end.
    """
    lines: list[str] = []
    lines.extend(_header_lines())
    lines.extend(_input_data_lines(settings, results))
    lines.extend(_preprocessing_setting_lines(settings))
    lines.extend(_preprocessing_result_lines(results))
    lines.extend(_pca_setting_lines(settings))
    lines.extend(_pca_result_lines(results))
    if log_text:
        lines.append("[Analysis log]")
        lines.append(log_text.rstrip())
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")
