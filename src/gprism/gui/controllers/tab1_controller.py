"""
gprism.gui.controllers.tab1_controller

Controller for Tab 1 (PCA).  Owns the analysis launch, result handling,
marker-based recoloring, flip toggles, and the PC1 direction confirmation
workflow.  Applies the auto-flip heuristic
(see :func:`gprism.core.tab1.pc1_direction.infer_pc1_flip`).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from PySide6.QtWidgets import QMessageBox

from gprism.core.tab1.pc1_direction import infer_pc1_flip
from gprism.core.tab1.pc2_direction import infer_pc2_flip
from gprism.gui.analysis_state import Tab1Result
from gprism.gui.stylesheet import CONFIRM_BTN_CONFIRMED_STYLE, CONFIRM_BTN_STYLE
from gprism.gui.workers.tab1_worker import Tab1Worker

if TYPE_CHECKING:
    from gprism.gui.main_window import MainWindow


class Tab1Controller:
    """Manages Tab 1 (PCA) callbacks and state updates."""

    def __init__(self, win: MainWindow):
        self._win = win

    # ------------------------------------------------------------------
    # Analysis launch
    # ------------------------------------------------------------------
    def run_analysis(self):
        w = self._win
        if w._analysis_busy:
            QMessageBox.warning(w, "Busy", "Analysis is already running.")
            return
        config = w._build_config()
        if config.count_matrix_path is None:
            QMessageBox.warning(w, "Missing input", "Please select the data file.")
            return

        w.result_panel.tab1.flip_btn.blockSignals(True)
        w.result_panel.tab1.flip_btn.setChecked(False)
        w.result_panel.tab1.flip_btn.blockSignals(False)
        w.result_panel.tab1.flip_pc2_btn.blockSignals(True)
        w.result_panel.tab1.flip_pc2_btn.setChecked(False)
        w.result_panel.tab1.flip_pc2_btn.blockSignals(False)
        w._pca_cache.flip_pc1 = False
        w._pca_cache.flip_pc2 = False
        w._pca_cache.confirmed_pc1 = None
        w.result_panel.tab1.flip_btn.setEnabled(False)
        w.result_panel.tab1.flip_pc2_btn.setEnabled(False)
        w.result_panel.tab1.hover_checkbox.setEnabled(False)
        w.input_panel.confirm_btn.setEnabled(False)
        w.input_panel.confirm_btn.setText("Confirm PC1 direction")
        w.input_panel.confirm_btn.setStyleSheet(CONFIRM_BTN_STYLE)
        w.result_panel.tab1.flip_note_label.setVisible(False)
        w.analysis_panel.run_tab2_button.setEnabled(False)
        w.analysis_panel.run_tab3_button.setEnabled(False)
        w.input_panel.run_tab1_button.setEnabled(False)
        w.log_panel.reset_progress()
        w.log_panel.append_log("=== Tab1: PCA Analysis started ===")

        w._start_worker(Tab1Worker(config), w._on_tab1_finished, 1)

    # ------------------------------------------------------------------
    # Result handling
    # ------------------------------------------------------------------
    def on_pca_finished(self, result: Tab1Result):
        """Handle Tab1Worker completion: store PCA results and draw plots."""
        w = self._win
        w.log_panel.append_log(
            f"Done.  {result.n_cells} cells / {result.n_genes} genes\n"
            f"PC1: {result.pc1_contribution_rate * 100:.1f}%  "
            f"PC2: {result.pc2_contribution_rate * 100:.1f}%"
        )
        w.log_panel.reset_progress()
        w._pca_cache.current_pc1_coordinates = result.current_pc1_coordinates.copy()
        w._pca_cache.current_pc2_coordinates = result.current_pc2_coordinates.copy()
        w._pca_cache.pc1_contribution_rate = result.pc1_contribution_rate
        w._pca_cache.pc2_contribution_rate = result.pc2_contribution_rate
        w._pca_cache.n_cells = result.n_cells
        w._pca_cache.n_genes = result.n_genes
        w._pca_cache.input_n_cells = result.input_n_cells
        w._pca_cache.input_n_genes = result.input_n_genes
        w._pca_cache.preprocessed_X = result.preprocessed_X
        w._pca_cache.gene_names = result.gene_names
        w._pca_cache.cell_ids = result.cell_ids

        count_path = w.input_panel.count_matrix_edit.text().strip()
        w.export_panel.store_input_stem(count_path)

        self.auto_flip_pc1()
        self.auto_flip_pc2()
        self.recolor_pca()

        w.export_panel.store_pca_figures(w.result_panel.tab1.get_figures())
        w.export_panel.store_tab1_log(w.log_panel.log_text.toPlainText())
        w.export_panel.store_preprocessed_data(
            result.preprocessed_X, result.gene_names, result.cell_ids
        )

        w.result_panel.tab1.flip_btn.setEnabled(True)
        w.result_panel.tab1.flip_pc2_btn.setEnabled(True)
        w.result_panel.tab1.hover_checkbox.setEnabled(True)
        w.input_panel.confirm_btn.setEnabled(True)

    # ------------------------------------------------------------------
    # Apply auto-flip heuristic
    # ------------------------------------------------------------------
    def auto_flip_pc1(self):
        """Apply :func:`~gprism.core.tab1.pc1_direction.infer_pc1_flip` and
        negate ``current_pc1_coordinates`` if needed.

        The GUI's Horizontal Flip button remains OFF after this method.
        The auto-flip result is defined as the baseline ("Horizontal Flip: OFF"
        state).  If the user later toggles Horizontal Flip ON, it means they
        disagree with the auto-flip inference.
        """
        w = self._win
        pc1 = w._pca_cache.current_pc1_coordinates
        if pc1 is None:
            return

        imm_name = w.input_panel.immaturity_marker()
        mat_name = w.input_panel.maturity_marker()
        imm_expr = self.extract_marker_expr(imm_name)
        mat_expr = self.extract_marker_expr(mat_name)

        if infer_pc1_flip(pc1, imm_expr, mat_expr):
            w._pca_cache.current_pc1_coordinates = -w._pca_cache.current_pc1_coordinates
            w.log_panel.append_log("[Auto] PC1 direction flipped based on marker expression.")

    # ------------------------------------------------------------------
    # Apply PC2 cosmetic auto-flip
    # ------------------------------------------------------------------
    def auto_flip_pc2(self):
        """Apply :func:`~gprism.core.tab1.pc2_direction.infer_pc2_flip` to keep
        the dense side of the PC2 distribution at the bottom of the plot.

        PC2 is not used by Tab2 or Tab3, so this is purely a cosmetic step;
        the Vertical Flip button stays OFF after auto-flipping (the auto
        result is treated as the baseline, mirroring PC1).
        """
        w = self._win
        pc2 = w._pca_cache.current_pc2_coordinates
        if pc2 is None:
            return

        if infer_pc2_flip(pc2):
            w._pca_cache.current_pc2_coordinates = -w._pca_cache.current_pc2_coordinates
            w.log_panel.append_log("[Auto] PC2 direction flipped for visual balance.")

    # ------------------------------------------------------------------
    # Marker expression extraction
    # ------------------------------------------------------------------
    def extract_marker_expr(self, marker_name: str):
        """Return expression array for *marker_name*, or ``None``."""
        if not marker_name:
            return None
        w = self._win
        gene_names = w._pca_cache.gene_names
        X = w._pca_cache.preprocessed_X
        if gene_names is None or X is None:
            return None
        marker_upper = marker_name.upper()
        for i, g in enumerate(gene_names):
            if g.upper() == marker_upper:
                return np.asarray(X[:, i], dtype=np.float64).copy()
        return None

    # ------------------------------------------------------------------
    # PCA recoloring
    # ------------------------------------------------------------------
    def recolor_pca(self):
        """Redraw PCA plots using current display coordinates with marker coloring.

        Flip is already reflected in ``current_pc1_coordinates`` /
        ``current_pc2_coordinates``, so this method only changes the coloring.
        """
        w = self._win
        pc1 = w._pca_cache.current_pc1_coordinates
        pc2 = w._pca_cache.current_pc2_coordinates
        if pc1 is None or pc2 is None:
            return

        cell_ids = w._pca_cache.cell_ids or list(range(len(pc1)))
        pca_df = pd.DataFrame({"PC1": pc1, "PC2": pc2}, index=cell_ids)

        imm_name = w.input_panel.immaturity_marker()
        mat_name = w.input_panel.maturity_marker()
        imm_expr = self.extract_marker_expr(imm_name)
        mat_expr = self.extract_marker_expr(mat_name)

        w.result_panel.tab1.plot_pca(
            pca_df,
            pc1_contribution_rate=w._pca_cache.pc1_contribution_rate,
            pc2_contribution_rate=w._pca_cache.pc2_contribution_rate,
            n_cells=w._pca_cache.n_cells,
            n_genes=w._pca_cache.n_genes,
            immaturity_expr=imm_expr,
            maturity_expr=mat_expr,
            immaturity_name=imm_name,
            maturity_name=mat_name,
        )

    # ------------------------------------------------------------------
    # Flip toggles
    # ------------------------------------------------------------------
    def on_flip_toggled(self, checked: bool):
        """Toggle PC1 sign.  ``checked=True`` means the user disagrees with the
        auto-flip inference."""
        w = self._win
        if w._pca_cache.current_pc1_coordinates is None:
            return
        w._pca_cache.flip_pc1 = checked
        w._pca_cache.current_pc1_coordinates = -w._pca_cache.current_pc1_coordinates
        w.result_panel.tab1.flip_btn.setText(
            "\u21c4  Horizontal Flip  [ON]" if checked else "\u21c4  Horizontal Flip"
        )
        w.log_panel.append_log(f"Horizontal Flip (PC1): {'ON' if checked else 'OFF'}")
        self.recolor_pca()
        w.export_panel.store_pca_figures(w.result_panel.tab1.get_figures())

    def on_flip_pc2_toggled(self, checked: bool):
        """Toggle PC2 sign (display only; does not affect Tab2/Tab3)."""
        w = self._win
        if w._pca_cache.current_pc2_coordinates is None:
            return
        w._pca_cache.flip_pc2 = checked
        w._pca_cache.current_pc2_coordinates = -w._pca_cache.current_pc2_coordinates
        w.result_panel.tab1.flip_pc2_btn.setText(
            "\u21c5  Vertical Flip  [ON]" if checked else "\u21c5  Vertical Flip"
        )
        w.log_panel.append_log(f"Vertical Flip (PC2): {'ON' if checked else 'OFF'}")
        self.recolor_pca()
        w.export_panel.store_pca_figures(w.result_panel.tab1.get_figures())

    # ------------------------------------------------------------------
    # Confirm PC1 direction
    # ------------------------------------------------------------------
    def on_confirm_direction(self):
        """Confirm the current PC1 direction and lock inputs.

        ``current_pc1_coordinates`` already reflects auto-flip and any manual
        flip, so it is used directly as the confirmed pseudotime.
        ``flip_pc1`` indicates whether the user manually reversed the auto-flip
        inference (True = user disagreed with auto-flip).
        """
        w = self._win
        pc1 = w._pca_cache.current_pc1_coordinates
        if pc1 is None:
            return
        w._pca_cache.confirmed_pc1 = pc1.copy()

        w.input_panel.confirm_btn.setText("Direction Confirmed \u2713")
        w.input_panel.confirm_btn.setEnabled(False)
        w.input_panel.confirm_btn.setStyleSheet(CONFIRM_BTN_CONFIRMED_STYLE)

        w.input_panel.set_locked(True)
        w.result_panel.tab1.flip_btn.setEnabled(False)
        w.result_panel.tab1.flip_pc2_btn.setEnabled(False)
        w.result_panel.tab1.flip_note_label.setVisible(True)

        w.analysis_panel.run_tab2_button.setEnabled(True)
        w.analysis_panel.run_tab3_button.setEnabled(True)
        w.export_panel.store_pc1_data(w._pca_cache.confirmed_pc1, w._pca_cache.cell_ids)

        direction = "as inferred" if not w._pca_cache.flip_pc1 else "manually reversed"
        tab1_results: dict = {
            "input_n_cells": w._pca_cache.input_n_cells,
            "input_n_genes": w._pca_cache.input_n_genes,
            "preprocessed_n_cells": w._pca_cache.n_cells,
            "preprocessed_n_genes": w._pca_cache.n_genes,
            "pc1_var": w._pca_cache.pc1_contribution_rate,
            "pc2_var": w._pca_cache.pc2_contribution_rate,
            "pc1_direction": direction,
        }
        w.export_panel.store_tab1_results(
            settings=w._collect_common_settings(),
            results=tab1_results,
        )

        w.log_panel.append_log("PC1 direction confirmed. Tab2 / Tab3 enabled.")
