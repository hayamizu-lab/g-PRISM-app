"""
gprism.gui.controllers.tab2_controller

Controller for Tab 2 (selected-gene polynomial fitting).  Owns the analysis
launch, result display, Y-axis / fitting-curve toggles, and gene search.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import pandas as pd
from PySide6.QtWidgets import QMessageBox

from gprism.configs import DropoutConfig
from gprism.gui.analysis_state import Tab2Result
from gprism.gui.workers.tab2_worker import Tab2Worker

if TYPE_CHECKING:
    from gprism.gui.main_window import MainWindow


class Tab2Controller:
    """Manages Tab 2 (selected-gene fitting) callbacks and state updates."""

    def __init__(self, win: MainWindow):
        self._win = win

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------
    def _get_display_pca_df(self):
        """Build a PCA DataFrame from confirmed PC1 and current PC2 coordinates.

        ``current_pc2_coordinates`` already has any vertical flip applied,
        so no additional sign logic is needed.
        """
        w = self._win
        confirmed_pc1 = w._pca_cache.confirmed_pc1
        pc2 = w._pca_cache.current_pc2_coordinates
        if confirmed_pc1 is None or pc2 is None:
            return pd.DataFrame()
        cell_ids = w._pca_cache.cell_ids or list(range(len(confirmed_pc1)))
        return pd.DataFrame(
            {"PC1": confirmed_pc1, "PC2": pc2},
            index=cell_ids,
        )

    # ------------------------------------------------------------------
    # Analysis launch
    # ------------------------------------------------------------------
    def run_analysis(self):
        w = self._win
        if w._analysis_busy:
            QMessageBox.warning(w, "Busy", "Analysis is already running.")
            return
        confirmed_pc1 = w._pca_cache.confirmed_pc1
        if confirmed_pc1 is None:
            QMessageBox.warning(w, "Not confirmed", "Please check and confirm PC1 direction first.")
            return
        config = w._build_config()
        if config.count_matrix_path is None:
            QMessageBox.warning(w, "Missing input", "Please select the data file.")
            return

        config.dropout_config = DropoutConfig(
            filter_dropouts=w.analysis_panel.filter_low_expr_cb.isChecked(),
            dropout_threshold_pct=w.analysis_panel.dropout_threshold_spin.value(),
        )

        w.analysis_panel.run_tab2_button.setEnabled(False)
        w.log_panel.reset_progress()
        w.log_panel.append_log("=== Tab2: Selected genes fitting started ===")

        config.pc1_scores = confirmed_pc1
        config.cached_X = w._pca_cache.preprocessed_X
        config.cached_gene_names = w._pca_cache.gene_names

        w._start_worker(Tab2Worker(config), w._on_tab2_finished, 2)

    # ------------------------------------------------------------------
    # Result handling
    # ------------------------------------------------------------------
    def on_optimized_fitting_finished(self, result: Tab2Result):
        """Handle Tab2Worker completion: display fitted curves and store for export."""
        w = self._win
        w._tab2_result = result
        w.log_panel.append_log(
            f"Done.  {len(result.selected_gene_curves)} selected genes / "
            f"{result.n_genes} total genes"
        )
        w.log_panel.reset_progress()
        plotting_config = w.analysis_panel.get_plotting_config()
        pca_df = self._get_display_pca_df()
        w.result_panel.tab2.plot_gene_curves(
            result.selected_gene_curves,
            pca_df=pca_df,
            tab2_result_df=result.tab2_result_df,
            ylim=self.get_ylim(),
            show_curves=plotting_config.get("show_fitting_curves", True),
            sync_full_curves_cache=True,
        )
        w.export_panel.store_tab2_results(
            tab2_df=result.tab2_result_df,
            curves=w.result_panel.tab2._all_curves_full,
            ylim=self.get_ylim(),
            show_curves=plotting_config.get("show_fitting_curves", True),
            settings=w._collect_tab2_settings(),
        )

    # ------------------------------------------------------------------
    # Y-axis / fitting-curve controls
    # ------------------------------------------------------------------
    def on_yaxis_changed(self, _=None):
        w = self._win
        if w._tab2_result is None:
            return
        if not w._tab2_result.selected_gene_curves:
            return
        plotting_config = w.analysis_panel.get_plotting_config()
        w.result_panel.tab2.plot_gene_curves(
            w._tab2_result.selected_gene_curves,
            pca_df=self._get_display_pca_df(),
            tab2_result_df=w._tab2_result.tab2_result_df,
            ylim=self.get_ylim(),
            show_curves=plotting_config.get("show_fitting_curves", True),
            sync_full_curves_cache=False,
        )

    def get_ylim(self):
        """Return ``(min, max)`` if unified Y-axis is on, else ``None``."""
        ap = self._win.analysis_panel
        if ap.unified_yaxis_cb.isChecked():
            return (ap.yaxis_min_spin.value(), ap.yaxis_max_spin.value())
        return None

    def on_show_fitting_curves_toggled(self):
        w = self._win
        if w._tab2_result is None:
            return
        self.on_yaxis_changed()
        plotting_config = w.analysis_panel.get_plotting_config()
        w.log_panel.append_log(
            f"Show fitting curves: "
            f"{'ON' if plotting_config.get('show_fitting_curves', True) else 'OFF'}"
        )

    # ------------------------------------------------------------------
    # Gene search
    # ------------------------------------------------------------------
    def on_gene_search_clicked(self):
        w = self._win
        search_text = w.result_panel.tab2.gene_search_edit.text().strip()
        w.result_panel.tab2.plot_gene_curves_filtered(search_text)
