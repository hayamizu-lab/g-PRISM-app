"""
Export Panel Module for g-PRISM
-------------------------------

QWidget-based export panel: grouped checkboxes by analysis stage, automatic
timestamped output folders, and unified settings TXT files per tab.
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from PySide6.QtWidgets import (
    QCheckBox,
    QFileDialog,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from gprism.gui.stylesheet import NOTE_STYLE

if TYPE_CHECKING:
    from gprism.gui.widgets.plot_tab3_dynamics import DynamicsTab
from gprism.io.export.constants_export import (
    SUBFOLDER_TAB0,
    SUBFOLDER_TAB1,
    SUBFOLDER_TAB2,
    SUBFOLDER_TAB3,
    TIMESTAMP_FORMAT,
)
from gprism.io.export.write_preprocessed import write_preprocessed, write_tab0_settings_txt
from gprism.io.export.write_tab1 import (
    write_pc1_csv,
    write_pca_figures,
    write_tab1_settings_and_results_txt,
)
from gprism.io.export.write_tab2 import (
    write_gene_curves_pngs,
    write_tab2_csv,
    write_tab2_settings_and_results_txt,
)
from gprism.io.export.write_tab3 import (
    write_global_dynamics_map_png,
    write_tab3_csv,
    write_tab3_settings_and_results_txt,
)

# Stem used when no count-matrix path is known yet (Export opened before Tab1, or empty path).
DEFAULT_EXPORT_STEM = "untitled"

_SUBFOLDER_ORDER = (
    SUBFOLDER_TAB0,
    SUBFOLDER_TAB1,
    SUBFOLDER_TAB2,
    SUBFOLDER_TAB3,
)


class ExportPanel(QWidget):
    """
    Export panel widget for g-PRISM analysis results.

    Programmatic ``store_*`` methods receive results from tab controllers;
    the user selects items and a parent directory; exports go under
    ``{stem}_{timestamp}/`` with one subfolder per tab stage.
    """

    def __init__(self) -> None:
        super().__init__()

        self._pca_figures: dict[str, Figure] = {}
        self._has_two_pca = False

        self._curves: dict = {}
        self._ylim: tuple | None = None
        self._show_curves_flag: bool = True

        self._tab2_df: pd.DataFrame | None = None
        self._tab3_df: pd.DataFrame | None = None
        self._tab3_widget: DynamicsTab | None = None

        self._pc1_scores: np.ndarray | None = None
        self._cell_ids: list | None = None

        self._settings_tab2: dict | None = None
        self._settings_tab3: dict | None = None

        self._common_settings: dict | None = None
        self._tab1_results: dict | None = None

        self._tab1_log: str | None = None

        self._preprocessed_X: np.ndarray | None = None
        self._preprocessed_gene_names: list | None = None
        self._preprocessed_cell_ids: list | None = None
        self._input_suffix: str = ".csv"

        self._stem: str = DEFAULT_EXPORT_STEM

        self._build_ui()
        self.store_input_stem("")

    # ------------------------------------------------------------------
    # UI
    # ------------------------------------------------------------------

    def _build_tab_group(self, title: str, items: list[tuple[QCheckBox, bool]]) -> QGroupBox:
        """Build a compact QGroupBox with optional gray ``(+ TXT)`` notes."""
        box = QGroupBox(title)
        lay = QVBoxLayout()
        lay.setSpacing(6)
        for cb, show_txt in items:
            row = QHBoxLayout()
            row.addWidget(cb)
            if show_txt:
                note = QLabel("(+ TXT)")
                note.setStyleSheet(NOTE_STYLE)
                row.addWidget(note)
            row.addStretch()
            lay.addLayout(row)
        box.setLayout(lay)
        return box

    def _build_ui(self) -> None:
        main = QVBoxLayout()
        self.status_label = QLabel("No results yet.")
        self.status_label.setWordWrap(True)
        self.status_label.setMinimumWidth(0)
        main.addWidget(self.status_label)

        self.cb_tab0_matrix = QCheckBox("Preprocessed matrix")
        self.cb_tab0_matrix.setChecked(False)
        g0 = self._build_tab_group("Tab 0: Preprocessing", [(self.cb_tab0_matrix, True)])

        self.cb_tab1_png = QCheckBox("PCA plots (PNG)")
        self.cb_tab1_png.setChecked(False)
        self.cb_tab1_csv = QCheckBox("PC1 coordinates (CSV)")
        self.cb_tab1_csv.setChecked(False)
        g1 = self._build_tab_group(
            "Tab 1: Pseudotime",
            [
                (self.cb_tab1_png, True),
                (self.cb_tab1_csv, True),
            ],
        )

        self.cb_tab2_png = QCheckBox("Curve fitting results (PNG)")
        self.cb_tab2_png.setChecked(False)
        self.cb_tab2_csv = QCheckBox("Result details (CSV)")
        self.cb_tab2_csv.setChecked(False)
        g2 = self._build_tab_group(
            "Tab 2: Individual Kinetics",
            [
                (self.cb_tab2_png, True),
                (self.cb_tab2_csv, True),
            ],
        )

        self.cb_tab3_png = QCheckBox("Global Dynamics Map (PNG)")
        self.cb_tab3_png.setChecked(False)
        self.cb_tab3_csv = QCheckBox("Result details (CSV)")
        self.cb_tab3_csv.setChecked(False)
        g3 = self._build_tab_group(
            "Tab 3: Global Dynamics",
            [
                (self.cb_tab3_png, True),
                (self.cb_tab3_csv, True),
            ],
        )

        main.addWidget(g0)
        main.addWidget(g1)
        main.addWidget(g2)
        main.addWidget(g3)

        self.output_folder_label = QLabel("Output folder will be created on export")
        self.output_folder_label.setWordWrap(True)
        self.output_folder_label.setMinimumWidth(0)
        main.addWidget(self.output_folder_label)

        self.export_button = QPushButton("Export Selected")
        self.export_button.setEnabled(False)
        self.export_button.clicked.connect(self._export_selected)
        main.addWidget(self.export_button)
        main.addStretch()
        self.setLayout(main)

    @staticmethod
    def _unique_child_dir(parent: Path, base_name: str) -> Path:
        """Return ``parent / base_name`` or ``parent / base_name_N`` if needed."""
        candidate = parent / base_name
        if not candidate.exists():
            return candidate
        for n in range(2, 10_000):
            p = parent / f"{base_name}_{n}"
            if not p.exists():
                return p
        msg = f"Could not find unused folder name for {base_name!r} under {parent}"
        raise RuntimeError(msg)

    # ------------------------------------------------------------------
    # Public API — called from controllers
    # ------------------------------------------------------------------

    def store_input_stem(self, filepath: str) -> None:
        """
        Set the file name stem for outputs based on the data file path.

        Parameters
        ----------
        filepath : str
            Path to the input data file. If empty, uses ``DEFAULT_EXPORT_STEM``.
        """
        p = Path(filepath) if filepath else None
        self._stem = p.stem if p else DEFAULT_EXPORT_STEM
        suffix = p.suffix.lower() if p else ".csv"
        self._input_suffix = (
            suffix if suffix in (".csv", ".tsv", ".pkl", ".pickle", ".h5ad") else ".csv"
        )
        self._update_output_folder_preview()

    def _update_output_folder_preview(self) -> None:
        """Update the label with the planned export root folder name (preview only)."""
        self.output_folder_label.setText(f"Output folder:\n{self._stem}_<timestamp>/")

    def store_pc1_data(self, pc1_scores, cell_ids) -> None:
        """
        Assign PC1 coordinate data and cell labels for export.

        Parameters
        ----------
        pc1_scores : array-like
            Sequence of PC1 (pseudotime) coordinates per cell.
        cell_ids : list
            List of cell labels corresponding to each coordinate.
        """
        self._pc1_scores = pc1_scores
        self._cell_ids = cell_ids

    def store_pca_figures(self, figures: dict[str, Figure]) -> None:
        """
        Pass PCA matplotlib Figure(s) to the panel for export.

        Parameters
        ----------
        figures : dict of str to matplotlib.figure.Figure
            PCA figures; expected keys are 'pca_plot', optionally 'pca_plot_2'.
        """
        self._pca_figures = figures
        self._has_two_pca = "pca_plot_2" in figures

    def store_tab1_log(self, log_text: str) -> None:
        """
        Store Tab1 analysis log text for inclusion in the Tab 1 settings TXT.

        Parameters
        ----------
        log_text : str
            Full log text from Tab1 execution.
        """
        self._tab1_log = log_text
        self._update_status()

    def store_tab1_results(self, settings: dict, results: dict) -> None:
        """Store common settings and Tab 1 results for txt export.

        Parameters
        ----------
        settings : dict
            Common settings from ``_collect_common_settings()``.
        results : dict
            Tab 1 results (matrix sizes, PC variances, PC1 direction).
        """
        self._common_settings = settings
        self._tab1_results = results

    def store_preprocessed_data(self, X, gene_names, cell_ids) -> None:
        """
        Store preprocessed matrix data for export.

        Parameters
        ----------
        X : np.ndarray
            Preprocessed count matrix (cells x genes).
        gene_names : list of str
            Gene names (column labels).
        cell_ids : list of str
            Cell/sample identifiers (row labels).
        """
        self._preprocessed_X = X
        self._preprocessed_gene_names = gene_names
        self._preprocessed_cell_ids = cell_ids
        self._update_status()

    def store_tab2_results(
        self,
        tab2_df: pd.DataFrame,
        curves: dict,
        ylim: tuple | None = None,
        show_curves: bool = True,
        settings: dict | None = None,
    ) -> None:
        """Set individual kinetics analysis results and related outputs.

        Parameters
        ----------
        tab2_df : pd.DataFrame
            Table of gene-wise kinetics model fitting results.
        curves : dict
            Curve fitting information per gene, for plotting.
        ylim : tuple or None
            y-axis limits for gene curves.
        show_curves : bool
            Whether to plot model curves alongside preprocessed data points.
        settings : dict or None
            Export settings (for .txt).
        """
        self._tab2_df = tab2_df
        self._curves = curves or {}
        self._ylim = ylim
        self._show_curves_flag = show_curves
        self._settings_tab2 = settings
        self._update_status()

    def store_tab3_results(
        self,
        tab3_df: pd.DataFrame,
        tab3_widget: DynamicsTab | None = None,
        settings: dict | None = None,
    ) -> None:
        """
        Set global dynamics analysis results and the Tab 3 widget for export.

        Parameters
        ----------
        tab3_df : pd.DataFrame
            Table of global dynamics modeling results.
        tab3_widget : DynamicsTab or None
            The Tab 3 GUI widget (matplotlib Figure + Qt footer) used as the
            source for composing the exported PNG.
        settings : dict or None
            Export settings (for .txt).
        """
        self._tab3_df = tab3_df
        self._tab3_widget = tab3_widget
        self._settings_tab3 = settings
        self._update_status()

    def _update_status(self) -> None:
        """Update export readiness summary and enable the export button when data exists."""
        parts = []
        if self._pca_figures:
            parts.append(f"PCA: {len(self._pca_figures)} fig(s)")
        if self._curves:
            parts.append(f"Gene curves: {len(self._curves)}")
        if self._tab2_df is not None:
            parts.append(f"Tab2: {len(self._tab2_df)} genes")
        if self._tab3_df is not None:
            parts.append(f"Tab3: {len(self._tab3_df)} genes")
        if self._pc1_scores is not None:
            parts.append(f"PC1: {len(self._pc1_scores)} cells")
        if self._preprocessed_X is not None:
            parts.append(
                f"Preprocessed: {self._preprocessed_X.shape[0]}x{self._preprocessed_X.shape[1]}"
            )
        if parts:
            self.status_label.setText("Ready to export: " + ", ".join(parts))
            self.export_button.setEnabled(True)
        else:
            self.status_label.setText("No results yet.")
            self.export_button.setEnabled(False)
        self._update_output_folder_preview()

    # ------------------------------------------------------------------
    # Per-tab export
    # ------------------------------------------------------------------

    def _save_tab0_txt(self, out: Path) -> None:
        if self._common_settings is None or self._tab1_results is None:
            raise RuntimeError(
                "Tab 0 settings TXT requires common settings and Tab 1 summary "
                "(confirm PC1 after preprocessing)."
            )
        path = out / f"{self._stem}_preprocessing_settings.txt"
        write_tab0_settings_txt(path, self._common_settings, self._tab1_results)

    def _export_tab0(self, out: Path) -> tuple[list[str], list[str]]:
        exported: list[str] = []
        failed: list[str] = []
        try:
            if self._preprocessed_X is None:
                raise RuntimeError("Preprocessed data not available. Run Tab1 first.")
            fname = f"{self._stem}_preprocessed{self._input_suffix}"
            write_preprocessed(
                self._preprocessed_X,
                self._preprocessed_gene_names,
                self._preprocessed_cell_ids,
                out / fname,
            )
            exported.append("Preprocessed matrix")
        except Exception as e:
            failed.append(f"Preprocessed matrix: {e}")
            return exported, failed
        try:
            self._save_tab0_txt(out)
            exported.append("Settings TXT")
        except Exception as e:
            failed.append(f"Tab 0 TXT: {e}")
        return exported, failed

    def _export_tab1(self, out: Path) -> tuple[list[str], list[str]]:
        exported: list[str] = []
        failed: list[str] = []
        if self.cb_tab1_png.isChecked():
            try:
                write_pca_figures(self._stem, out, self._pca_figures, self._has_two_pca)
                n_png = 2 if self._has_two_pca else 1
                exported.append(f"PCA plots ({n_png} PNGs)")
            except Exception as e:
                failed.append(f"PCA plots: {e}")
        if self.cb_tab1_csv.isChecked():
            try:
                if self._pc1_scores is None:
                    raise RuntimeError("PC1 scores not available. Confirm direction first.")
                write_pc1_csv(
                    self._pc1_scores,
                    self._cell_ids,
                    out / f"{self._stem}_pc1_coordinates.csv",
                )
                exported.append("PC1 coordinates CSV")
            except Exception as e:
                failed.append(f"PC1 CSV: {e}")
        if exported:
            try:
                if self._common_settings is None or self._tab1_results is None:
                    raise RuntimeError(
                        "Tab 1 settings TXT requires completed analysis (confirm PC1 direction)."
                    )
                write_tab1_settings_and_results_txt(
                    out / f"{self._stem}_pca_settings_and_results.txt",
                    self._common_settings,
                    self._tab1_results,
                    log_text=self._tab1_log,
                )
                exported.append("Settings TXT")
            except Exception as e:
                failed.append(f"Tab 1 TXT: {e}")
        return exported, failed

    def _export_tab2(self, out: Path) -> tuple[list[str], list[str]]:
        exported: list[str] = []
        failed: list[str] = []
        if self.cb_tab2_png.isChecked():
            try:
                n = write_gene_curves_pngs(
                    out,
                    f"{self._stem}_",
                    self._curves,
                    self._tab2_df,
                    self._ylim,
                    self._show_curves_flag,
                )
                exported.append(f"Curve fitting PNGs ({n} files)")
            except Exception as e:
                failed.append(f"Tab 2 PNG: {e}")
        if self.cb_tab2_csv.isChecked():
            try:
                if self._tab2_df is None or self._tab2_df.empty:
                    raise RuntimeError("Individual Kinetics results not available")
                write_tab2_csv(self._tab2_df, out / f"{self._stem}_individual_kinetics.csv")
                exported.append("Individual kinetics CSV")
            except Exception as e:
                failed.append(f"Tab 2 CSV: {e}")
        if exported:
            try:
                if (
                    self._settings_tab2 is None
                    or self._tab1_results is None
                    or self._tab2_df is None
                ):
                    raise RuntimeError(
                        "Tab 2 settings TXT requires Tab 2 run data and Tab 1 summary."
                    )
                write_tab2_settings_and_results_txt(
                    out / f"{self._stem}_individual_kinetics_settings_and_results.txt",
                    self._settings_tab2,
                    self._tab1_results,
                    self._tab2_df,
                )
                exported.append("Settings TXT")
            except Exception as e:
                failed.append(f"Tab 2 TXT: {e}")
        return exported, failed

    def _export_tab3(self, out: Path) -> tuple[list[str], list[str]]:
        exported: list[str] = []
        failed: list[str] = []
        if self.cb_tab3_png.isChecked():
            try:
                if self._tab3_widget is None:
                    raise RuntimeError("Global Dynamics Map widget not available")
                write_global_dynamics_map_png(self._stem, out, self._tab3_widget)
                exported.append("Global Dynamics Map PNG")
            except Exception as e:
                failed.append(f"Tab 3 PNG: {e}")
        if self.cb_tab3_csv.isChecked():
            try:
                if self._tab3_df is None or self._tab3_df.empty:
                    raise RuntimeError("Global Dynamics results not available")
                write_tab3_csv(self._tab3_df, out / f"{self._stem}_global_dynamics.csv")
                exported.append("Global Dynamics CSV")
            except Exception as e:
                failed.append(f"Tab 3 CSV: {e}")
        if exported:
            try:
                if (
                    self._settings_tab3 is None
                    or self._tab1_results is None
                    or self._tab3_df is None
                ):
                    raise RuntimeError(
                        "Tab 3 settings TXT requires Tab 3 run data and Tab 1 summary."
                    )
                write_tab3_settings_and_results_txt(
                    out / f"{self._stem}_global_dynamics_settings_and_results.txt",
                    self._settings_tab3,
                    self._tab1_results,
                    self._tab3_df,
                )
                exported.append("Settings TXT")
            except Exception as e:
                failed.append(f"Tab 3 TXT: {e}")
        return exported, failed

    def _format_export_summary(
        self,
        summary: dict[str, list[str]],
        failed: list[str],
        root: Path,
    ) -> str:
        lines = [f"Exported to: {root}/", ""]
        for folder in _SUBFOLDER_ORDER:
            if folder not in summary:
                continue
            lines.append(f"  {folder}/")
            for item in summary[folder]:
                lines.append(f"    - {item}")
            lines.append("")
        if failed:
            lines.append("Failed:")
            for f in failed:
                lines.append(f"  - {f}")
        else:
            lines.append("All exports succeeded.")
        return "\n".join(lines).rstrip()

    def _export_selected(self) -> None:
        any_checked = (
            self.cb_tab0_matrix.isChecked()
            or self.cb_tab1_png.isChecked()
            or self.cb_tab1_csv.isChecked()
            or self.cb_tab2_png.isChecked()
            or self.cb_tab2_csv.isChecked()
            or self.cb_tab3_png.isChecked()
            or self.cb_tab3_csv.isChecked()
        )
        if not any_checked:
            QMessageBox.warning(self, "No Selection", "Please select at least one item to export.")
            return

        parent = QFileDialog.getExistingDirectory(self, "Select output directory")
        if not parent:
            return
        parent_path = Path(parent)
        stamp = datetime.now().strftime(TIMESTAMP_FORMAT)
        root = self._unique_child_dir(parent_path, f"{self._stem}_{stamp}")
        root.mkdir()
        self.output_folder_label.setText(str(root))

        summary: dict[str, list[str]] = {}
        failed: list[str] = []

        if self.cb_tab0_matrix.isChecked():
            sub = root / SUBFOLDER_TAB0
            sub.mkdir(parents=True, exist_ok=True)
            exp, fail = self._export_tab0(sub)
            if exp:
                summary[SUBFOLDER_TAB0] = exp
            failed.extend(fail)

        if self.cb_tab1_png.isChecked() or self.cb_tab1_csv.isChecked():
            sub = root / SUBFOLDER_TAB1
            sub.mkdir(parents=True, exist_ok=True)
            exp, fail = self._export_tab1(sub)
            if exp:
                summary[SUBFOLDER_TAB1] = exp
            failed.extend(fail)

        if self.cb_tab2_png.isChecked() or self.cb_tab2_csv.isChecked():
            sub = root / SUBFOLDER_TAB2
            sub.mkdir(parents=True, exist_ok=True)
            exp, fail = self._export_tab2(sub)
            if exp:
                summary[SUBFOLDER_TAB2] = exp
            failed.extend(fail)

        if self.cb_tab3_png.isChecked() or self.cb_tab3_csv.isChecked():
            sub = root / SUBFOLDER_TAB3
            sub.mkdir(parents=True, exist_ok=True)
            exp, fail = self._export_tab3(sub)
            if exp:
                summary[SUBFOLDER_TAB3] = exp
            failed.extend(fail)

        msg = self._format_export_summary(summary, failed, root)
        if failed:
            QMessageBox.warning(self, "Export Results", msg)
        else:
            QMessageBox.information(self, "Export Complete", msg)
