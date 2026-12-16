"""
Shared helpers for settings / results text export.

Provides section-based helpers for the ``*_settings_and_results.txt`` files
exported from Tab 1, Tab 2, and Tab 3.  Each ``write_tabN_settings_and_results_txt``
function (in its respective module) assembles the header, common sections built here,
and tab-specific sections.
"""

from __future__ import annotations

from datetime import datetime


def _settings_txt_on_off(flag: object) -> str:
    """Truth-like values render as ON for settings summary text."""
    return "ON" if flag else "OFF"


# ======================================================================
#  Header
# ======================================================================


def _header_lines() -> list[str]:
    """Return the file header (title + timestamp)."""
    return [
        "=== g-PRISM Analysis Settings and Result Summary ===",
        f"Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        "",
    ]


# ======================================================================
#  [Input data]
# ======================================================================


def _input_data_lines(settings: dict, results: dict) -> list[str]:
    """Return ``[Input data]`` section lines.

    Parameters
    ----------
    settings : dict
        Common settings from ``_collect_common_settings()``.
    results : dict
        Tab 1 results containing ``input_n_cells`` and ``input_n_genes``.
    """
    n_cells = results.get("input_n_cells", "?")
    n_genes = results.get("input_n_genes", "?")
    return [
        "[Input data]",
        f"Input file: {settings.get('input_file', '-')}",
        f"Data type: {settings.get('data_type', '-')}",
        f"Matrix orientation: {settings.get('matrix_orientation', '-')}",
        f"Matrix size: {n_cells} cells / {n_genes} genes",
        "",
    ]


# ======================================================================
#  [Preprocessing setting]
# ======================================================================


def _preprocessing_setting_lines(settings: dict) -> list[str]:
    """Return ``[Preprocessing setting]`` section lines.

    Parameters
    ----------
    settings : dict
        Common settings; uses ``settings["preprocess"]``.
    """
    pp = settings.get("preprocess", {})
    lines: list[str] = ["[Preprocessing setting]"]

    fc = pp.get("filter_cells", False)
    fc_min = pp.get("min_genes", 200)
    fc_max = pp.get("max_genes", 8500)
    lines.append(
        f"QC - Exclude cells by gene count: {_settings_txt_on_off(fc)} (min={fc_min}, max={fc_max})"
    )

    mt = pp.get("filter_mt", False)
    mt_pct = pp.get("max_pct_mt", 20.0)
    lines.append(f"QC - Exclude cells by MT%: {_settings_txt_on_off(mt)} (max={mt_pct}%)")

    fg = pp.get("filter_genes", False)
    fg_mc = pp.get("min_cells", 3)
    lines.append(f"Gene filtering: {_settings_txt_on_off(fg)} (min_cells={fg_mc})")

    lines.append(
        f"Library size scaling: {_settings_txt_on_off(pp.get('library_size_scaling', False))}"
    )
    lines.append(
        "Log transformation (log\u2082(1+value)): "
        f"{_settings_txt_on_off(pp.get('log_transform', False))}"
    )

    samp = pp.get("sampling_enabled", False)
    samp_n = pp.get("n_cells_sample", 2000)
    lines.append(f"Random sampling: {_settings_txt_on_off(samp)} (n={samp_n})")
    lines.append("")
    return lines


# ======================================================================
#  [Preprocessing result]
# ======================================================================


def _preprocessing_result_lines(results: dict) -> list[str]:
    """Return ``[Preprocessing result]`` section lines.

    Parameters
    ----------
    results : dict
        Tab 1 results containing ``preprocessed_n_cells`` and
        ``preprocessed_n_genes``.
    """
    n_cells = results.get("preprocessed_n_cells", "?")
    n_genes = results.get("preprocessed_n_genes", "?")
    return [
        "[Preprocessing result]",
        f"Matrix size after preprocessing: {n_cells} cells / {n_genes} genes",
        "",
    ]


# ======================================================================
#  [PCA and PC1 direction determination setting]
# ======================================================================


def _pca_setting_lines(settings: dict) -> list[str]:
    """Return ``[PCA and PC1 direction determination setting]`` section lines.

    Parameters
    ----------
    settings : dict
        Common settings; uses ``settings["pca"]``.
        If ``pca["z_score_summary"]`` is a string (e.g. ``"-"`` for batch exports),
        it is printed as the full Z-score line suffix instead of Centering/Scaling.
    """
    pca = settings.get("pca", {})
    imm = pca.get("immaturity_marker", "-") or "-"
    mat = pca.get("maturity_marker", "-") or "-"
    z_summary = pca.get("z_score_summary")
    if isinstance(z_summary, str):
        z_line = f"Z-score standardization: {z_summary}"
    else:
        centering = _settings_txt_on_off(pca.get("centering", True))
        scaling = _settings_txt_on_off(pca.get("scaling", True))
        z_line = f"Z-score standardization: Centering {centering}, Scaling {scaling}"
    return [
        "[PCA and PC1 direction determination setting]",
        z_line,
        f"Immaturity marker: {imm}",
        f"Maturity marker: {mat}",
        "",
    ]


# ======================================================================
#  [PCA and PC1 direction determination result]
# ======================================================================


def _pca_result_lines(results: dict) -> list[str]:
    """Return ``[PCA and PC1 direction determination result]`` section lines.

    Parameters
    ----------
    results : dict
        Tab 1 results containing ``pc1_var``, ``pc2_var``, and
        ``pc1_direction``.
    """
    pc1_var = results.get("pc1_var")
    pc2_var = results.get("pc2_var")
    pc1_pct = f"{pc1_var * 100:.1f}%" if pc1_var is not None else "-"
    pc2_pct = f"{pc2_var * 100:.1f}%" if pc2_var is not None else "-"
    direction = results.get("pc1_direction", "-")
    if direction is None:
        direction = "-"
    return [
        "[PCA and PC1 direction determination result]",
        f"PC1: {pc1_pct}",
        f"PC2: {pc2_pct}",
        f"PC1 direction: {direction}",
        "",
    ]
