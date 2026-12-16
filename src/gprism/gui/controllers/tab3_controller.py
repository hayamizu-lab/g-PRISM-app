"""
gprism.gui.controllers.tab3_controller

Controller for Tab 3 (all-gene quadratic fitting, classification, and dynamic
pattern visualization).  Owns the analysis launch, result handling, threshold /
size-metric controls, and annotation updates.

Classification uses Method B (Circular): ``assign_dynamic_class_method_b`` —
IQR-scaled distance threshold from the origin + shape-ratio R boundaries
through the origin.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from PySide6.QtWidgets import QMessageBox

from gprism.configs import DropoutConfig
from gprism.core.tab3.classify_method_b import (
    assign_dynamic_class_method_b,
    compute_iqr_and_distance,
)
from gprism.gui.analysis_state import Tab3Result
from gprism.gui.stylesheet import ANNOTATE_BTN_ACCENT_STYLE
from gprism.gui.workers.tab3_worker import Tab3Worker
from gprism.io.export.write_common_txt import _settings_txt_on_off

if TYPE_CHECKING:
    from gprism.gui.main_window import MainWindow


class Tab3Controller:
    """Manages Tab 3 (global dynamics) callbacks and state updates."""

    def __init__(self, win: MainWindow):
        self._win = win
        # After Run, suppress gene labels until user clicks Annotate at least once.
        self._annotations_applied: bool = False
        # Method B precomputed data (threshold-independent, computed once)
        self._iqr_avg_rate: float = 0.0
        self._iqr_a: float = 0.0
        self._d_scaled: np.ndarray | None = None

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

        # Reset Method B cache
        self._d_scaled = None
        self._annotations_applied = False
        ap = w.analysis_panel
        ap.annotate_btn.setEnabled(False)
        ap.annotate_btn.setStyleSheet("")

        ap.run_tab3_button.setEnabled(False)
        w.log_panel.reset_progress()
        w.log_panel.append_log("=== Tab3: All genes fitting (d=2 fixed) ===")

        config.pc1_scores = confirmed_pc1
        config.cached_X = w._pca_cache.preprocessed_X
        config.cached_gene_names = w._pca_cache.gene_names
        config.dropout_config = DropoutConfig(
            filter_dropouts=w.analysis_panel.tab3_filter_low_expr_cb.isChecked(),
            dropout_threshold_pct=w.analysis_panel.tab3_dropout_threshold_spin.value(),
        )

        w._start_worker(Tab3Worker(config), w._on_tab3_finished, 3)

    # ------------------------------------------------------------------
    # Result handling
    # ------------------------------------------------------------------
    def on_quadratic_fitting_finished(self, result: Tab3Result):
        """Handle Tab3Worker completion: classify genes and draw dynamics plot."""
        w = self._win
        w._tab3_result = result
        w.log_panel.append_log(
            f"Done.  {result.n_cells} cells / {result.n_genes} genes (d=2 fitting)"
        )
        w.log_panel.reset_progress()

        self._init_method_b(result.tab3_result_df)

    def _set_annotate_btn_ready(self) -> None:
        """Enable Annotate after the first annotation-free Tab3 map draw."""
        btn = self._win.analysis_panel.annotate_btn
        btn.setEnabled(True)
        btn.setStyleSheet(ANNOTATE_BTN_ACCENT_STYLE)

    def _init_method_b(self, dynamic_df):
        """Precompute IQR and distances for Method B after fitting completes."""
        w = self._win
        avg_rate = dynamic_df["avg_rate"].to_numpy(dtype=np.float64)
        a = dynamic_df["a"].to_numpy(dtype=np.float64)
        try:
            self._iqr_avg_rate, self._iqr_a, self._d_scaled = compute_iqr_and_distance(avg_rate, a)
        except ValueError as e:
            # GUARD: zero IQR on avg_rate or acceleration -> abort Tab3 classification
            QMessageBox.warning(w, "Method B Error", str(e))
            w.log_panel.append_log(f"[WARNING] Method B: {e}")
            return
        w.log_panel.append_log(
            f"[INFO] Method B: IQR(avg_rate)={self._iqr_avg_rate:.6g}, "
            f"IQR(acceleration)={self._iqr_a:.6g}"
        )
        self.on_method_b_threshold_changed()
        self._set_annotate_btn_ready()

    # ------------------------------------------------------------------
    # Classification, plotting, and export state
    # ------------------------------------------------------------------
    def _replot_tab3_method_b(self, dynamic_df):
        """Re-classify genes with current Method B thresholds and redraw."""
        w = self._win
        ap = w.analysis_panel
        assert self._d_scaled is not None

        classified_df = assign_dynamic_class_method_b(
            dynamic_df,
            self._d_scaled,
            self._iqr_avg_rate,
            self._iqr_a,
            p_weak=ap.get_weak_pct(),
            p_transient=ap.get_transient_pct(),
            p_linear=ap.get_linear_pct(),
        )
        self._draw_tab3_method_b(classified_df)
        return classified_df

    def _draw_tab3_method_b(self, classified_df) -> None:
        """Draw Global Dynamics Map from an already-classified DataFrame."""
        w = self._win
        ap = w.analysis_panel
        assert self._d_scaled is not None

        d_threshold = float(classified_df["d_threshold"].iloc[0])
        r_transient = float(classified_df["r_transient"].iloc[0])
        r_linear = float(classified_df["r_linear"].iloc[0])

        tab = w._collect_tab3_settings()["tab3"]
        nz = bool(tab.get("filter_dropouts", False))
        nz_t = float(tab.get("dropout_threshold_pct", 1.0))
        wk = ap.get_weak_pct()
        tr = ap.get_transient_pct()
        ln = ap.get_linear_pct()
        method_b_footer_bullets = [
            "[Quadratic Curve Fitting]",
            f"- Ignore near-zero points: {_settings_txt_on_off(nz)} (threshold={nz_t}%)",
            "[Gene Classification]",
            "- Classification method: B (Circular)",
            f"- Non-Weak: IQR-scaled distance from the origin > P{wk:g}",
            f"- Transient: |acceleration / avg_rate| > P{tr:g}",
            f"- Linear: |acceleration / avg_rate| < P{ln:g}",
            ap.get_tab3_footer_circle_size_bullet(),
        ]

        highlight = ap.get_annotation_genes() if self._annotations_applied else []
        w.result_panel.tab3.plot_dynamic(
            classified_df,
            highlight_genes=highlight,
            expr_range_top_pct=ap.get_expr_range_top_pct(),
            lower_pct=ap.get_lower_pct(),
            upper_pct=ap.get_upper_pct(),
            method_b_params={
                "iqr_avg_rate": self._iqr_avg_rate,
                "iqr_a": self._iqr_a,
                "d_threshold": d_threshold,
                "r_transient": r_transient,
                "r_linear": r_linear,
            },
            method_b_footer_bullets=method_b_footer_bullets,
        )

    def _update_result_and_export_b(self, classified_df):
        """Update cached Tab 3 result and export panel settings."""
        w = self._win
        assert w._tab3_result is not None
        w._tab3_result.tab3_result_df = classified_df
        w.export_panel.store_tab3_results(
            tab3_df=classified_df,
            tab3_widget=w.result_panel.tab3,
            settings=w._collect_tab3_settings(),
        )

    # ------------------------------------------------------------------
    # Threshold, circle-size, and annotation callbacks
    # ------------------------------------------------------------------
    def on_method_b_threshold_changed(self):
        """Re-classify and re-plot when any Method B threshold changes."""
        w = self._win
        if w._tab3_result is None or self._d_scaled is None:
            return
        classified_df = self._replot_tab3_method_b(w._tab3_result.tab3_result_df)
        self._update_result_and_export_b(classified_df)

    def on_size_metric_changed(self, _=None):
        """Re-plot when circle-size parameters (mapping, top%, cutoffs) change."""
        w = self._win
        if w._tab3_result is None or self._d_scaled is None:
            return
        classified_df = self._replot_tab3_method_b(w._tab3_result.tab3_result_df)
        self._update_result_and_export_b(classified_df)
        w.log_panel.append_log("[INFO] Circle size parameters changed.")

    def on_annotate_clicked(self) -> None:
        """User clicked Annotate — redraw with annotations, no re-classification."""
        w = self._win
        if w._tab3_result is None or self._d_scaled is None:
            return
        self._annotations_applied = True
        dynamic_df = w._tab3_result.tab3_result_df
        self._draw_tab3_method_b(dynamic_df)
        self._update_result_and_export_b(dynamic_df)
