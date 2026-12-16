"""
Tab 3 export helpers.

- ``tab3_global_dynamics_body_lines``: formats the Global Dynamics Map
  settings lines for ``write_tab3_settings_and_results_txt``.
- ``write_tab3_csv``: Global Dynamics CSV export.
- ``write_global_dynamics_map_png``: composite PNG (matplotlib upper half +
  Qt footer lower half).
- ``write_tab3_settings_and_results_txt``: settings + results text file.
"""

from __future__ import annotations

import io
from collections.abc import Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from PIL import Image
from PySide6.QtCore import QPoint, QSize, Qt
from PySide6.QtGui import QImage, QPainter

from gprism.core.tab3.circle_size import SIZE_METHOD_LABEL_AREA_PROP_RANGE
from gprism.io.export.constants_export import TAB3_EXPORT, TabExportConfig
from gprism.io.export.write_common_txt import (
    _header_lines,
    _input_data_lines,
    _pca_result_lines,
    _pca_setting_lines,
    _preprocessing_result_lines,
    _preprocessing_setting_lines,
    _settings_txt_on_off,
)
from gprism.result_appearance.constants_tab3 import CLASS_LABELS, TAB3_LEGEND_GRID

if TYPE_CHECKING:
    from gprism.gui.widgets.plot_tab3_dynamics import DynamicsTab

# Qt reports widget sizes in logical pixels at ~96 dpi; this scaling factor
# upsamples the footer raster to match a 600 dpi matplotlib export so the
# two halves render at the same physical resolution.
_QT_LOGICAL_DPI = 96.0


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


def tab3_global_dynamics_body_lines(tab: Mapping[str, Any]) -> list[str]:
    """Return the body lines for the ``[Tab 3: Global Dynamics Map setting]`` block.

    The section heading is not included.

    Parameters
    ----------
    tab : Mapping
        The ``settings['tab3']`` sub-dict from ``_collect_tab3_settings()``.

    Returns
    -------
    list of str
        Lines covering near-zero filtering, classification method, and
        Method B thresholds.
    """
    lines: list[str] = []
    nz = bool(tab.get("filter_dropouts", False))
    nz_t = float(tab.get("dropout_threshold_pct", 1.0))
    lines.append(f"Ignore near-zero points: {_settings_txt_on_off(nz)} (threshold={nz_t}%)")
    lines.append("Classification method: B (Circular)")
    weak = float(tab.get("weak_pct", 50))
    trans = float(tab.get("transient_pct", 90))
    lin = float(tab.get("linear_pct", 10))
    lines.append(
        f"Method B thresholds: Weak trend bottom {weak:g}%, "
        f"Transient top {trans:g}%, Linear bottom {lin:g}%"
    )
    return lines


# ======================================================================
#  Global Dynamics CSV
# ======================================================================


def write_tab3_csv(tab3_df: pd.DataFrame, path: Path) -> None:
    """Export global dynamics results to CSV with standardized column names.

    Maps ``a`` -> ``acceleration`` and adds absolute-value columns.
    When Method B columns are present (``shape_ratio_R``,
    ``atan2_a_avg_rate``, ``iqr_scaled_distance``), they are included.

    Parameters
    ----------
    tab3_df : pd.DataFrame
        Source DataFrame produced by the Tab3 pipeline.
    path : Path
        Destination CSV file path.
    """
    src = tab3_df
    export_df = pd.DataFrame()
    export_df["gene"] = src["gene"]

    if "avg_rate" in src.columns:
        avg_rate = src["avg_rate"].to_numpy(dtype=float)
        export_df["avg_rate"] = avg_rate
        export_df["abs_avg_rate"] = np.abs(avg_rate)

    if "a" in src.columns:
        a = src["a"].to_numpy(dtype=float)
        export_df["acceleration"] = a
        export_df["abs_acceleration"] = np.abs(a)

    if "preprocessed_range" in src.columns:
        export_df["preprocessed_range"] = src["preprocessed_range"]

    # Method B extra columns
    if "shape_ratio_R" in src.columns:
        export_df["shape_ratio_R"] = src["shape_ratio_R"]
    if "atan2_a_avg_rate" in src.columns:
        export_df["atan2_a_avg_rate"] = src["atan2_a_avg_rate"]
    if "iqr_scaled_distance" in src.columns:
        export_df["iqr_scaled_distance"] = src["iqr_scaled_distance"]

    # Fitting quality and sample counts
    if "n_total" in src.columns:
        export_df["n_total"] = src["n_total"]
    if "n_fitted" in src.columns:
        export_df["n_fitted"] = src["n_fitted"]
    if "r2" in src.columns:
        export_df["r2"] = src["r2"]
    if "rmse" in src.columns:
        export_df["rmse"] = src["rmse"]

    if "dynamic_class" in src.columns:
        export_df["dynamic_class"] = src["dynamic_class"]

    export_df.to_csv(path, index=False)


# ======================================================================
#  Global Dynamics Map PNG
# ======================================================================


def _render_figure_to_pil(fig: Figure, config: TabExportConfig) -> Image.Image:
    """Render *fig* to a PIL RGBA image at *config.dpi* (honoring fix_figsize)."""
    buf = io.BytesIO()
    if config.fix_figsize:
        w0, h0 = map(float, fig.get_size_inches())
        fig.set_size_inches(config.figsize)
        try:
            fig.savefig(buf, dpi=config.dpi, bbox_inches="tight", format="png")
        finally:
            fig.set_size_inches((w0, h0))
            fig.canvas.draw_idle()
    else:
        fig.savefig(buf, dpi=config.dpi, bbox_inches="tight", format="png")
    buf.seek(0)
    return Image.open(buf).convert("RGBA")


def _render_widget_to_pil(widget: Any, target_dpi: int) -> Image.Image:
    """Render a QWidget into a PIL RGBA image at the given physical DPI.

    The widget is rendered at ``target_dpi / 96`` super-sampling so fonts and
    swatches stay crisp when combined with a high-DPI matplotlib export.

    The widget's stylesheet is temporarily forced to a white background with
    black text so the exported footer matches the matplotlib half regardless
    of the user's OS theme (e.g. macOS dark mode). The colored swatches set
    their own ``background-color`` per-widget, which takes precedence over
    this override.
    """
    widget.adjustSize()
    logical_size = widget.sizeHint()
    if not logical_size.isValid() or logical_size.width() <= 0 or logical_size.height() <= 0:
        logical_size = widget.size()
    if logical_size.width() <= 0 or logical_size.height() <= 0:
        raise RuntimeError("Tab3 footer widget has no valid size to render")

    scale = max(1.0, float(target_dpi) / _QT_LOGICAL_DPI)
    pixel_size = QSize(
        int(round(logical_size.width() * scale)),
        int(round(logical_size.height() * scale)),
    )

    saved_stylesheet = widget.styleSheet()
    widget.setStyleSheet(saved_stylesheet + "\nQWidget { background-color: white; color: black; }")
    image = QImage(pixel_size, QImage.Format.Format_ARGB32_Premultiplied)
    image.fill(Qt.GlobalColor.white)
    painter = QPainter(image)
    try:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
        painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, True)
        painter.scale(scale, scale)
        # PySide6's QWidget.render(painter, targetOffset, ...) requires the
        # targetOffset argument; passing only a QPainter raises TypeError.
        widget.render(painter, QPoint(0, 0))
    finally:
        painter.end()
        widget.setStyleSheet(saved_stylesheet)

    # Convert QImage (ARGB premultiplied) to a PIL RGBA image via raw bytes.
    rgba = image.convertToFormat(QImage.Format.Format_RGBA8888)
    width = rgba.width()
    height = rgba.height()
    ptr = rgba.constBits()
    # PySide6 returns a memoryview-like buffer; tobytes() works in both bindings.
    buf = bytes(ptr)
    return Image.frombytes("RGBA", (width, height), buf)


def _vstack_white(top: Image.Image, bottom: Image.Image) -> Image.Image:
    """Stack two RGBA images vertically on a white background, centered."""
    width = max(top.width, bottom.width)
    height = top.height + bottom.height
    canvas = Image.new("RGBA", (width, height), (255, 255, 255, 255))
    canvas.paste(top, ((width - top.width) // 2, 0), top)
    canvas.paste(bottom, ((width - bottom.width) // 2, top.height), bottom)
    return canvas


def write_global_dynamics_map_png(
    stem: str,
    out: Path,
    tab3_widget: DynamicsTab,
    config: TabExportConfig = TAB3_EXPORT,
) -> None:
    """Save the global dynamics map as a composite PNG file.

    The upper half is rendered by matplotlib (scatter + histogram); the lower
    half is rendered by ``Tab3FooterWidget`` (Qt). The two raster halves are
    stacked vertically and saved as a single PNG at ``config.dpi``.

    Parameters
    ----------
    stem : str
        File name stem (e.g. ``"RECODE"``).
    out : Path
        Output directory.
    tab3_widget : DynamicsTab
        The Tab 3 GUI widget holding both the matplotlib Figure and the Qt
        footer; used as the source for composing the exported PNG.
    config : TabExportConfig
        DPI and optional fixed figure size for export.

    Raises
    ------
    RuntimeError
        If *tab3_widget* is ``None`` or its Figure is missing.
    """
    if tab3_widget is None:
        raise RuntimeError("Global Dynamics Map widget not available")
    fig = getattr(tab3_widget, "dynamic_fig", None)
    footer = getattr(tab3_widget, "footer_widget", None)
    if fig is None or footer is None:
        raise RuntimeError("Global Dynamics Map widget is missing the figure or footer")

    top_img = _render_figure_to_pil(fig, config)
    footer_img = _render_widget_to_pil(footer, target_dpi=config.dpi)
    composite = _vstack_white(top_img, footer_img)
    composite.convert("RGB").save(
        out / f"{stem}_global_dynamics_map.png",
        format="PNG",
        dpi=(config.dpi, config.dpi),
    )


# ======================================================================
#  Settings + Results text file
# ======================================================================

# Row-major order from TAB3_LEGEND_GRID; display names are in CLASS_LABELS.
_TAB3_RESULT_CLASS_ORDER: tuple[str, ...] = tuple(cls for row in TAB3_LEGEND_GRID for cls in row)


def write_tab3_settings_and_results_txt(
    path: Path,
    settings: dict,
    results: dict,
    tab3_df: pd.DataFrame,
) -> None:
    """Write ``*_settings_and_results.txt`` for Tab 3 (Global Dynamics Map).

    Includes common sections (Input data, Preprocessing, PCA) plus
    Tab 3 settings and results (9-class gene counts).

    Parameters
    ----------
    path : Path
        Destination file path.
    settings : dict
        Full settings from ``_collect_tab3_settings()``; contains keys
        ``preprocess``, ``pca``, ``tab3``, etc.
    results : dict
        Tab 1 results (input/preprocessed sizes, PC variances, direction).
    tab3_df : pd.DataFrame
        Tab 3 fitting/classification results; ``dynamic_class`` column is
        used to compute per-class gene counts.
    """
    lines: list[str] = []
    lines.extend(_header_lines())
    lines.extend(_input_data_lines(settings, results))
    lines.extend(_preprocessing_setting_lines(settings))
    lines.extend(_preprocessing_result_lines(results))
    lines.extend(_pca_setting_lines(settings))
    lines.extend(_pca_result_lines(results))

    tab = settings.get("tab3", {})
    lines.append("[Tab 3: Global Dynamics Map setting]")
    lines.extend(tab3_global_dynamics_body_lines(tab))

    top_pct = tab.get("expr_range_top_pct", 5)
    lower_pct = tab.get("lower_pct", 0)
    upper_pct = tab.get("upper_pct", 100)
    lines.append(
        f"Circle size thresholds: top {top_pct:g}%,"
        f" Lower cutoff P{lower_pct}, Upper cutoff P{upper_pct},"
        f" {SIZE_METHOD_LABEL_AREA_PROP_RANGE}"
    )
    annotation = tab.get("annotation_genes", "-")
    lines.append(f"Annotation genes: {annotation}")
    lines.append("")

    lines.append("[Tab 3: Global Dynamics Map result]")
    n_total = len(tab3_df)
    if "dynamic_class" in tab3_df.columns:
        counts = tab3_df["dynamic_class"].value_counts()
        for cls in _TAB3_RESULT_CLASS_ORDER:
            n = int(counts.get(cls, 0))
            lines.append(f"{CLASS_LABELS[cls]}: {n}/{n_total}")
    lines.append("")

    path.write_text("\n".join(lines), encoding="utf-8")
