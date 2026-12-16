"""
Tab 2 export helpers: Individual Kinetics CSV, subtitle formatting,
scatter-plot styling, gene PNG rendering, batch gene-curve export,
and settings+results text file.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from gprism.io.export.constants_export import TAB2_EXPORT
from gprism.io.export.write_common_txt import (
    _header_lines,
    _input_data_lines,
    _pca_result_lines,
    _pca_setting_lines,
    _preprocessing_result_lines,
    _preprocessing_setting_lines,
    _settings_txt_on_off,
)

# ======================================================================
#  Subtitle formatting (shared by GUI and CLI)
# ======================================================================


def format_tab2_subtitle(
    degree_selection: str,
    *,
    cv_rule: str = "none",
    aicc_diff_leq: int = 0,
    cv_folds: int = 5,
    n_total: int | None = None,
    n_fitted: int | None = None,
    r2: float | None = None,
    cv_mae: float | None = None,
    delta_aicc: float | None = None,
) -> str:
    """Build the subtitle for Tab2 PNG export (GUI gene curves, ``tab2batch``).

    Comma-separated: model-selection label, *n* (fitted count), R\u00b2 (GoF),
    then CV-MAE or \u0394AICc when applicable.  Omits pre-dropout *N* and CV fold
    count.

    Parameters
    ----------
    degree_selection : str
        ``'manual'``, ``'aicc'``, or ``'cv_mae'``.
    cv_rule : str
        CV rule label (only for ``'cv_mae'``).
    aicc_diff_leq : int
        AICc parsimony tolerance (only for ``'aicc'``).
    cv_folds : int
        Unused; kept for backward-compatible call signatures.
    n_total : int or None
        Unused in this subtitle (pre-dropout *N* is not shown).
    n_fitted : int or None
        Shown as ``n = ...`` when not ``None``.
    r2 : float or None
        If ``None``, returns ``""`` (callers may use R\u00b2-only fallback).
    cv_mae, delta_aicc : float or None
        Method-specific tail metric.

    Returns
    -------
    str
        Comma-separated subtitle, or ``""`` if *r2* is missing.
    """
    if r2 is None:
        return ""

    pieces: list[str] = []

    if degree_selection == "cv_mae":
        rule_labels = {
            "none": "min",
            "classic_1se": "1SE rule",
        }
        pieces.append(f"CV-MAE ({rule_labels.get(cv_rule, cv_rule)})")
    elif degree_selection == "aicc":
        if aicc_diff_leq > 0:
            pieces.append(f"AICc (\u0394 \u2264 {aicc_diff_leq} rule)")
        else:
            pieces.append("AICc (min)")
    else:
        pieces.append("Fixed")

    if n_fitted is not None:
        pieces.append(f"n = {n_fitted}")

    pieces.append(f"R\u00b2 (GoF) = {r2 * 100:.1f}%")

    if degree_selection == "cv_mae":
        if cv_mae is not None and not (isinstance(cv_mae, float) and math.isnan(cv_mae)):
            pieces.append(f"CV-MAE = {cv_mae:.3f}")
    elif degree_selection == "aicc":
        if delta_aicc is not None and not (
            isinstance(delta_aicc, float) and math.isnan(delta_aicc)
        ):
            pieces.append(f"\u0394AICc = {delta_aicc:.1f}")

    return ", ".join(pieces)


def format_tab2_subtitle_compact(
    degree_selection: str,
    *,
    r2: float | None = None,
    cv_mae: float | None = None,
    delta_aicc: float | None = None,
) -> str:
    """Short subtitle for the Tab2 GUI gene grid only (not export / CLI).

    Omits model-selection method label, *n*, and fold count.  Export / batch
    PNGs use ``format_tab2_subtitle`` instead.
    """
    if r2 is None:
        return ""
    pieces: list[str] = [f"R\u00b2 (GoF) = {r2 * 100:.1f}%"]

    if degree_selection == "cv_mae":
        if cv_mae is not None and not (isinstance(cv_mae, float) and math.isnan(cv_mae)):
            pieces.append(f"CV-MAE = {cv_mae:.3f}")
    elif degree_selection == "aicc":
        if delta_aicc is not None and not (
            isinstance(delta_aicc, float) and math.isnan(delta_aicc)
        ):
            pieces.append(f"\u0394AICc = {delta_aicc:.1f}")

    return ", ".join(pieces)


# ======================================================================
#  Individual Kinetics CSV
# ======================================================================


def write_tab2_csv(
    tab2_df: pd.DataFrame,
    path: Path,
) -> None:
    """Export gene-wise kinetics results to CSV.

    Parameters
    ----------
    tab2_df : pd.DataFrame
        Source DataFrame produced by ``fit_selected_genes()``.
    path : Path
        Destination CSV file path.
    """
    src = tab2_df
    export_df = pd.DataFrame()
    export_df["gene"] = src["gene"]
    if "optimized_degree" in src.columns:
        export_df["optimized_degree"] = src["optimized_degree"]
    if "coeffs" in src.columns:
        export_df["coefficients"] = src["coeffs"].apply(lambda c: str(c) if c is not None else "-")
    if "n_total" in src.columns:
        export_df["n_total"] = src["n_total"]
    if "n_fitted" in src.columns:
        export_df["n_fitted"] = src["n_fitted"]
    if "r2" in src.columns:
        export_df["r2"] = src["r2"]
    if "rmse" in src.columns:
        export_df["rmse"] = src["rmse"]
    if "cv_mae" in src.columns:
        export_df["cv_mae"] = src["cv_mae"]
    if "delta_aicc" in src.columns:
        export_df["delta_aicc"] = src["delta_aicc"]

    export_df.to_csv(path, index=False)


# ======================================================================
#  Scatter plot styling
# ======================================================================


def adjust_datapoint_style(n_points: int) -> tuple[float, float]:
    """Compute adaptive marker size and alpha for scatter plots.

    Returns values that keep plots legible across a wide range of
    data-point counts (from a few dozen bulk samples to tens of
    thousands of single cells).

    Parameters
    ----------
    n_points : int
        Number of data points to plot.

    Returns
    -------
    marker_size : float
        Square-root-scaled marker size for matplotlib.
    alpha : float
        Corresponding transparency level for markers.
    """
    if n_points <= 50:
        s, a = 40, 0.9
    elif n_points <= 200:
        s, a = 20, 0.85
    elif n_points <= 1000:
        s, a = 10, 0.8
    elif n_points <= 5000:
        s, a = 6, 0.75
    elif n_points <= 20000:
        s, a = 4, 0.7
    else:
        s, a = 3, 0.65
    return math.sqrt(s), a


# ======================================================================
#  Gene expression curve fitting PNG rendering
# ======================================================================


def _sanitize_filename(name: str) -> str:
    """Replace OS-unsafe characters in a gene name for use in filenames."""
    for ch in r'/<>:"\|?*':
        name = name.replace(ch, "_")
    return name


def write_gene_curve_png(
    out_path: Path,
    gene_name: str,
    sc_x: np.ndarray,
    sc_y: np.ndarray,
    *,
    curve_x: np.ndarray | None = None,
    curve_y: np.ndarray | None = None,
    degree: int | None = None,
    subtitle: str | None = None,
    r2: float | None = None,
    rmse: float | None = None,
    dropout_mask: np.ndarray | None = None,
    dpi: int = TAB2_EXPORT.dpi,
    ylim: tuple | None = None,
) -> None:
    """Render a single gene's scatter + fitted-curve plot and save as PNG.

    Parameters
    ----------
    out_path : Path
        Destination PNG file path.
    gene_name : str
        Gene name shown in the plot title.
    sc_x, sc_y : np.ndarray
        Scatter data (e.g. PC1 coordinates and expression values).
    curve_x, curve_y : np.ndarray or None
        Pre-computed fitted curve.  Pass *None* to omit the curve.
    degree : int or None
        Polynomial degree to annotate in the title.
    subtitle : str or None
        Pre-built subtitle string (from ``format_tab2_subtitle``).  Empty
        or whitespace-only strings are treated as missing.  When missing,
        *r2* alone can supply a one-line ``R\u00b2 (GoF)`` percentage.
    r2 : float or None
        When *subtitle* is missing, ``R\u00b2 (GoF)`` as a percentage is
        shown from this value only (no RMSE).
    rmse : float or None
        Ignored (kept for call-site compatibility).
    dropout_mask : np.ndarray or None
        Boolean mask; *True* entries are drawn semi-transparently.
    dpi : int
        PNG resolution.
    ylim : tuple or None
        Fixed y-axis limits ``(ymin, ymax)``.
    """
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(3.5, 3.5), dpi=dpi)
    ax = fig.add_subplot(111)

    _ms, _a = adjust_datapoint_style(len(sc_x))
    if dropout_mask is not None:
        dropout_mask = np.asarray(dropout_mask, dtype=bool)
        if len(dropout_mask) == len(sc_x) and np.any(dropout_mask):
            non_do = ~dropout_mask
            if np.any(non_do):
                ax.plot(
                    sc_x[non_do],
                    sc_y[non_do],
                    "o",
                    ms=_ms,
                    alpha=_a,
                    color="lightblue",
                    mew=0,
                )
            ax.plot(
                sc_x[dropout_mask],
                sc_y[dropout_mask],
                "o",
                ms=_ms,
                alpha=0.2,
                color="gray",
                mew=0,
            )
        else:
            ax.plot(sc_x, sc_y, "o", ms=_ms, alpha=_a, color="lightblue", mew=0)
    else:
        ax.plot(sc_x, sc_y, "o", ms=_ms, alpha=_a, color="lightblue", mew=0)

    if curve_x is not None and curve_y is not None:
        ax.plot(curve_x, curve_y, color="red", lw=2)

    title = f"{gene_name} (degree {degree})" if degree is not None else gene_name
    ax.set_title(title, fontsize=8, color="black", fontweight="bold", loc="left", pad=12)

    if subtitle:
        ax.text(
            0.0,
            1.02,
            subtitle,
            transform=ax.transAxes,
            fontsize=5.5,
            color="#444444",
            va="bottom",
            ha="left",
            clip_on=False,
        )
    elif r2 is not None:
        ax.text(
            0.0,
            1.0,
            f"R\u00b2 (GoF) = {r2 * 100:.1f}%",
            transform=ax.transAxes,
            fontsize=5.5,
            color="#444444",
            va="bottom",
            ha="left",
            clip_on=False,
        )

    ax.set_xlabel("Maturation Trajectory (PC1)", fontsize=6)
    ax.set_ylabel("Expression value (Preprocessed)", fontsize=6)
    ax.tick_params(labelsize=6)
    fig.tight_layout(pad=1.2)
    if ylim is not None:
        ax.set_ylim(ylim)

    FigureCanvasAgg(fig).draw()
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


# ======================================================================
#  Batch gene curves export (moved from export_panel._save_gene_curves)
# ======================================================================


def write_gene_curves_pngs(
    out: Path,
    prefix: str,
    curves: dict[str, dict[str, Any]],
    fit_df: pd.DataFrame | None,
    ylim: tuple | None,
    show_curves: bool,
) -> int:
    """Export gene expression curves, one PNG per gene.

    Parameters
    ----------
    out : Path
        Output directory.
    prefix : str
        Filename prefix (e.g. ``"RECODE_"``).
    curves : dict
        Per-gene result dicts with ``scatter_pc1``, ``scatter_expr``, etc.
    fit_df : pd.DataFrame or None
        DataFrame containing ``optimized_degree`` per gene.
    ylim : tuple or None
        Fixed y-axis limits.
    show_curves : bool
        Whether to overlay fitted curves.

    Returns
    -------
    int
        Number of gene curve PNGs exported.

    Raises
    ------
    RuntimeError
        If *curves* is empty.
    """
    if not curves:
        raise RuntimeError("Gene curve data not available")

    saved = 0
    for gene_name, data in curves.items():
        sc_x = data.get("scatter_pc1")
        sc_y = data.get("scatter_expr")
        if sc_x is None or sc_y is None:
            continue

        curve_x, curve_y = None, None
        if show_curves:
            curve_df = data.get("curve")
            if curve_df is not None:
                curve_x = curve_df["PC1"].values
                curve_y = curve_df["expression"].values

        selected_degree = None
        if fit_df is not None and "optimized_degree" in fit_df.columns:
            deg_row = fit_df[fit_df["gene"] == gene_name]
            if not deg_row.empty:
                try:
                    selected_degree = int(deg_row.iloc[0]["optimized_degree"])
                except (ValueError, TypeError):
                    pass

        write_gene_curve_png(
            out / f"{prefix}{_sanitize_filename(gene_name)}.png",
            gene_name,
            sc_x,
            sc_y,
            curve_x=curve_x,
            curve_y=curve_y,
            degree=selected_degree,
            subtitle=data.get("subtitle"),
            r2=data.get("r2"),
            rmse=data.get("rmse"),
            dropout_mask=data.get("dropout_mask"),
            ylim=ylim,
        )
        saved += 1

    return saved


# ======================================================================
#  Settings + Results text file
# ======================================================================


_CV_RULE_LABELS: dict[str, str] = {
    "none": "min",
    "classic_1se": "1SE rule",
}


def _tab2batch_gui_like_settings(args: argparse.Namespace) -> dict[str, Any]:
    """Build a ``settings`` dict compatible with ``write_tab2_settings_and_results_txt``.

    Preprocessing and PCA sub-dicts use OFF / placeholder values because
    ``tab2batch`` loads an already preprocessed matrix and external PC1 coordinates;
    see :func:`write_tab2batch_settings_txt` footer note.
    """
    gene_set = str(args.genes) if args.genes is not None else "-"
    data_type = "scRNA-seq" if args.profile == "sc" else "Other"
    return {
        "input_file": Path(args.data).name if getattr(args, "data", None) else "-",
        "data_type": data_type,
        "matrix_orientation": "Row: cell, Col: gene",
        "preprocess": {
            "filter_cells": False,
            "min_genes": 200,
            "max_genes": 8500,
            "filter_mt": False,
            "max_pct_mt": 20.0,
            "filter_genes": False,
            "min_cells": 3,
            "library_size_scaling": False,
            "log_transform": False,
            "sampling_enabled": False,
            "n_cells_sample": 2000,
        },
        "pca": {
            "z_score_summary": "-",
            "immaturity_marker": "-",
            "maturity_marker": "-",
        },
        "tab2": {
            "degree_selection": args.degree_selection,
            "max_degree": args.max_degree,
            "cv_folds": args.cv_folds,
            "cv_rule": args.cv_rule,
            "aicc_diff_leq": args.aicc_diff_leq,
            "filter_dropouts": args.filter_dropouts,
            "dropout_threshold_pct": args.dropout_threshold,
            "gene_set": gene_set,
        },
    }


def _tab2batch_gui_like_results(n_cells: int, n_genes: int) -> dict[str, Any]:
    """Build minimal ``results`` for :func:`write_tab2_settings_and_results_txt` (batch path)."""
    return {
        "input_n_cells": n_cells,
        "input_n_genes": n_genes,
        "preprocessed_n_cells": n_cells,
        "preprocessed_n_genes": n_genes,
        "pc1_var": None,
        "pc2_var": None,
        "pc1_direction": "-",
    }


def write_tab2batch_settings_txt(
    path: Path,
    args: argparse.Namespace,
    n_cells: int,
    n_genes: int,
    fit_df: pd.DataFrame,
    elapsed: float,
) -> None:
    """Write ``*_tab2batch_settings.txt`` in the same layout as the GUI Tab2 summary TXT.

    Uses :func:`write_tab2_settings_and_results_txt`. Preprocessing uses OFF-style
    placeholders because the batch command loads a preprocessed matrix; PCA fields
    use ``"-"`` in the usual GUI-shaped lines (``z_score_summary`` in ``settings["pca"]``).

    Parameters
    ----------
    path : Path
        Destination ``*_tab2batch_settings.txt`` path.
    args : argparse.Namespace
        Parsed CLI arguments (``profile``, paths, fitting options, etc.).
    n_cells : int
        Number of cells or samples in the loaded matrix.
    n_genes : int
        Number of genes in the loaded matrix.
    fit_df : pandas.DataFrame
        Fitting results table (same as written to the batch CSV).
    elapsed : float
        Wall-clock elapsed time for the batch run in seconds.
    """
    settings = _tab2batch_gui_like_settings(args)
    results = _tab2batch_gui_like_results(n_cells, n_genes)
    y_axis = (
        f"[{args.ymin:g}, {args.ymax:g}]"
        if args.ymin is not None and args.ymax is not None
        else "auto"
    )
    sub = f"ON (n={args.subsample_n})" if args.subsample_n is not None else "OFF"
    footer_lines = [
        "[Note: tab2batch CLI]",
        "Preprocessing and PCA sections above are placeholders for file layout only.",
        "The matrix and PC1 coordinates were loaded from files; g-PRISM Tab 1 was not re-run.",
        f"Full data path: {args.data}",
        f"PC1 coordinates file: {args.pc1}",
        f"Output directory: {args.outdir}",
        f"Prefix: {args.prefix}, Suffix: {args.suffix}",
        f"Degree-selection subsampling: {sub}",
        f"PNG export: {_settings_txt_on_off(not args.no_png)}, DPI: {args.dpi}, "
        f"PNG Y-axis range: {y_axis}, "
        f"Degree histogram: {_settings_txt_on_off(not args.no_histogram)}",
        f"Elapsed time: {elapsed:.1f}s",
        "",
    ]
    write_tab2_settings_and_results_txt(
        path,
        settings,
        results,
        fit_df,
        footer_lines=footer_lines,
    )


def write_tab2_settings_and_results_txt(
    path: Path,
    settings: dict[str, Any],
    results: dict[str, Any],
    tab2_df: pd.DataFrame,
    *,
    footer_lines: list[str] | None = None,
) -> None:
    """Write ``*_settings_and_results.txt`` for Tab 2 (Individual Kinetics).

    Includes common sections (Input data, Preprocessing, PCA) plus
    Tab 2 settings and results (near-zero variance genes).

    Parameters
    ----------
    path : Path
        Destination file path.
    settings : dict
        Full settings from ``_collect_tab2_settings()``; contains keys
        ``preprocess``, ``pca``, ``tab2``, etc.
    results : dict
        Tab 1 results (input/preprocessed sizes, PC variances, direction).
    tab2_df : pd.DataFrame
        Tab 2 fitting results; ``optimized_degree`` column is used to
        identify near-zero variance genes (degree == 0).
    footer_lines : list of str, optional
        If given, appended after the Tab 2 result section (e.g. ``tab2batch`` notes).
    """
    lines: list[str] = []
    lines.extend(_header_lines())
    lines.extend(_input_data_lines(settings, results))
    lines.extend(_preprocessing_setting_lines(settings))
    lines.extend(_preprocessing_result_lines(results))
    lines.extend(_pca_setting_lines(settings))
    lines.extend(_pca_result_lines(results))

    tab = settings.get("tab2", {})
    lines.append("[Tab 2: Individual Kinetics Modeling setting]")
    lines.append(f"Model selection: {tab.get('degree_selection', 'manual')}")
    lines.append(f"Max polynomial degree: {tab.get('max_degree', 3)}")
    lines.append(f"CV folds: {tab.get('cv_folds', 5)}")
    cv_rule_key = tab.get("cv_rule", "none")
    lines.append(f"CV rule: {_CV_RULE_LABELS.get(cv_rule_key, cv_rule_key)}")
    lines.append(f"delta_AICc tolerance: {tab.get('aicc_diff_leq', 0)}")
    nz = tab.get("filter_dropouts", False)
    nz_t = tab.get("dropout_threshold_pct", 1.0)
    lines.append(f"Ignore near-zero points: {_settings_txt_on_off(nz)} (threshold={nz_t}%)")
    gs = tab.get("gene_set", "-")
    lines.append(f"Gene set: {gs}")
    lines.append("")

    lines.append("[Tab 2: Individual Kinetics Modeling result]")
    near_zero_genes: list[str] = []
    if tab2_df is not None and "optimized_degree" in tab2_df.columns:
        mask = tab2_df["optimized_degree"] == 0
        near_zero_genes = tab2_df.loc[mask, "gene"].tolist()
    if near_zero_genes:
        lines.append(f"Genes with near-zero variance (auto degree=0): {', '.join(near_zero_genes)}")
    else:
        lines.append("Genes with near-zero variance (auto degree=0): (none)")
    lines.append("")

    if footer_lines:
        lines.extend(footer_lines)

    path.write_text("\n".join(lines), encoding="utf-8")
