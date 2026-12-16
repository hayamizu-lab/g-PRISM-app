"""
main_window.py
==============

Main window for the g-PRISM GUI.  This module owns the top-level layout,
shared state (PCA cache, thread lifecycle), and wires per-tab controllers
to Qt signals.

Tab-specific callback logic lives in:
- :mod:`gprism.gui.controllers.tab1_controller`
- :mod:`gprism.gui.controllers.tab2_controller`
- :mod:`gprism.gui.controllers.tab3_controller`

See Also
--------
- gprism.gui.widgets : Panel / widget definitions.
- gprism.gui.workers : Background computation workers.
- gprism.gui.analysis_state : Configuration and result dataclasses.
"""

from pathlib import Path

from PySide6.QtCore import Qt, QThread
from PySide6.QtWidgets import (
    QMainWindow,
    QMessageBox,
    QScrollArea,
    QSplitter,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from gprism.gui.analysis_state import Tab1State, Tab2Result, Tab3Result, TabWorkerInput
from gprism.gui.controllers.tab1_controller import Tab1Controller
from gprism.gui.controllers.tab2_controller import Tab2Controller
from gprism.gui.controllers.tab3_controller import Tab3Controller
from gprism.gui.widgets.analysis_panel import AnalysisPanel
from gprism.gui.widgets.export_panel import ExportPanel
from gprism.gui.widgets.input_panel import InputPanel
from gprism.gui.widgets.log_panel import LOG_PANEL_INITIAL_HEIGHT, LogPanel
from gprism.gui.widgets.result_panel import ResultPanel

_QC = Qt.ConnectionType.QueuedConnection


class MainWindow(QMainWindow):
    """Main application window for g-PRISM.

    Integrates all GUI panels, manages shared state, and delegates
    tab-specific logic to :class:`Tab1Controller`, :class:`Tab2Controller`,
    and :class:`Tab3Controller`.
    """

    def __init__(self):
        super().__init__()
        self.setWindowTitle("g-PRISM")
        self.resize(1400, 900)

        # --- Panel initialization ---
        self.input_panel = InputPanel()
        self.analysis_panel = AnalysisPanel()
        self.result_panel = ResultPanel()
        self.export_panel = ExportPanel()
        self.log_panel = LogPanel()

        # --- Shared result / data cache ---
        self._pca_cache = Tab1State()

        # --- Left panel: Tabs for input, analysis, export ---
        left_tabs = QTabWidget()
        input_scroll = QScrollArea()
        input_scroll.setWidget(self.input_panel)
        input_scroll.setWidgetResizable(True)
        input_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        left_tabs.addTab(input_scroll, "Input")

        analysis_scroll = QScrollArea()
        analysis_scroll.setWidget(self.analysis_panel)
        analysis_scroll.setWidgetResizable(True)
        analysis_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        left_tabs.addTab(analysis_scroll, "Analysis")
        export_scroll = QScrollArea()
        export_scroll.setWidget(self.export_panel)
        export_scroll.setWidgetResizable(True)
        export_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        left_tabs.addTab(export_scroll, "Export")

        left_container = QWidget()
        left_layout = QVBoxLayout()
        left_layout.setContentsMargins(0, 0, 0, 0)
        left_layout.addWidget(left_tabs, stretch=1)
        left_container.setLayout(left_layout)
        left_container.setMinimumWidth(340)

        self.analysis_panel.run_tab2_button.setEnabled(False)
        self.analysis_panel.run_tab3_button.setEnabled(False)

        # --- Main horizontal splitter ---
        self.splitter = QSplitter()
        self.splitter.addWidget(left_container)
        self.splitter.addWidget(self.result_panel.tabs)
        self.splitter.setStretchFactor(0, 1)
        self.splitter.setStretchFactor(1, 2)
        self.splitter.setSizes([420, 980])
        self.splitter.setCollapsible(0, False)
        self.splitter.setCollapsible(1, False)

        # Vertical splitter: plots/controls above, resizable log below.
        # Initial log height is about 1/3 of the previous fixed log text (120 px).
        self.v_splitter = QSplitter(Qt.Orientation.Vertical)
        self.v_splitter.addWidget(self.splitter)
        self.v_splitter.addWidget(self.log_panel)
        self.v_splitter.setStretchFactor(0, 1)
        self.v_splitter.setStretchFactor(1, 0)
        self.v_splitter.setCollapsible(0, False)
        self.v_splitter.setCollapsible(1, False)
        self.v_splitter.setHandleWidth(5)
        self.v_splitter.setStyleSheet(
            "QSplitter::handle:vertical {"
            "  background: transparent;"
            "  border-top: 1px solid rgba(128, 128, 128, 0.4);"
            "}"
            "QSplitter::handle:vertical:hover {"
            "  background: rgba(128, 128, 128, 0.2);"
            "}"
        )
        self.v_splitter.setSizes([850, LOG_PANEL_INITIAL_HEIGHT])

        # --- Central widget ---
        central = QWidget()
        layout = QVBoxLayout()
        layout.addWidget(self.v_splitter)
        central.setLayout(layout)
        self.setCentralWidget(central)

        # --- Per-tab controllers ---
        self._tab1_ctrl = Tab1Controller(self)
        self._tab2_ctrl = Tab2Controller(self)
        self._tab3_ctrl = Tab3Controller(self)

        # --- Connect signals → controllers ---
        # Tab 1
        self.input_panel.run_tab1_button.clicked.connect(self._tab1_ctrl.run_analysis)
        self.result_panel.tab1.flip_btn.toggled.connect(self._tab1_ctrl.on_flip_toggled)
        self.result_panel.tab1.flip_pc2_btn.toggled.connect(self._tab1_ctrl.on_flip_pc2_toggled)
        self.input_panel.confirm_btn.clicked.connect(self._tab1_ctrl.on_confirm_direction)

        # Tab 2
        self.analysis_panel.run_tab2_button.clicked.connect(self._tab2_ctrl.run_analysis)
        self.analysis_panel.unified_yaxis_cb.toggled.connect(self._tab2_ctrl.on_yaxis_changed)
        self.analysis_panel.yaxis_min_spin.editingFinished.connect(self._tab2_ctrl.on_yaxis_changed)
        self.analysis_panel.yaxis_max_spin.editingFinished.connect(self._tab2_ctrl.on_yaxis_changed)
        self.analysis_panel.show_fitting_curves_cb.stateChanged.connect(
            lambda: self._tab2_ctrl.on_show_fitting_curves_toggled()
        )
        self.result_panel.tab2.gene_search_btn.clicked.connect(
            self._tab2_ctrl.on_gene_search_clicked
        )
        self.result_panel.tab2.gene_search_edit.returnPressed.connect(
            self._tab2_ctrl.on_gene_search_clicked
        )

        # Tab 3
        self.analysis_panel.run_tab3_button.clicked.connect(self._tab3_ctrl.run_analysis)
        self.analysis_panel.expr_range_pct_spin.editingFinished.connect(
            self._tab3_ctrl.on_size_metric_changed
        )
        self.analysis_panel.lower_pct_combo.currentIndexChanged.connect(
            self._tab3_ctrl.on_size_metric_changed
        )
        self.analysis_panel.upper_pct_combo.currentIndexChanged.connect(
            self._tab3_ctrl.on_size_metric_changed
        )
        self.analysis_panel.annotate_btn.clicked.connect(self._tab3_ctrl.on_annotate_clicked)
        # Method B threshold controls
        self.analysis_panel.weak_pct_spin.editingFinished.connect(
            self._tab3_ctrl.on_method_b_threshold_changed
        )
        self.analysis_panel.transient_pct_spin.editingFinished.connect(
            self._tab3_ctrl.on_method_b_threshold_changed
        )
        self.analysis_panel.linear_pct_spin.editingFinished.connect(
            self._tab3_ctrl.on_method_b_threshold_changed
        )

        # Shared
        # InputPanel internally connects scrnaseq_radio.toggled -> _on_data_type_changed
        # (handles preprocessing widget visibility/defaults).
        # This second connection updates AnalysisPanel defaults for the selected data type.
        # QRadioButton.toggled does not fire when connecting to an already-checked
        # button, so apply the current data-type defaults once at startup.
        self.input_panel.scrnaseq_radio.toggled.connect(self._on_data_type_for_analysis)
        self._on_data_type_for_analysis(self.input_panel.scrnaseq_radio.isChecked())
        self.result_panel.tabs.currentChanged.connect(self._on_plot_tab_changed)

        # --- Thread / state tracking ---
        self._thread = None
        self._worker = None
        self._analysis_busy = False
        self._active_run_tab: int | None = None
        self._tab2_result: Tab2Result | None = None
        self._tab3_result: Tab3Result | None = None

    # ------------------------------------------------------------------
    # Settings collection helpers
    # ------------------------------------------------------------------
    def _collect_common_settings(self) -> dict:
        count_path = self.input_panel.count_matrix_edit.text().strip()
        pp = self.input_panel.get_preprocess_config()
        pca = self.input_panel.get_pca_config()
        is_scrna = self.input_panel.scrnaseq_radio.isChecked()
        return {
            "input_file": Path(count_path).name if count_path else "-",
            "data_type": "scRNA-seq" if is_scrna else "Other",
            "matrix_orientation": (
                "Row: cell, Col: gene"
                if self.input_panel.matrix_orientation() == "cells_x_genes"
                else "Row: gene, Col: cell"
            ),
            "preprocess": {
                "filter_cells": pp.filter_cells,
                "min_genes": pp.min_genes,
                "max_genes": pp.max_genes,
                "filter_mt": pp.filter_mt,
                "max_pct_mt": pp.max_pct_mt,
                "filter_genes": pp.filter_genes,
                "min_cells": pp.min_cells,
                "library_size_scaling": pp.library_size_scaling,
                "log_transform": pp.log_transform,
                "sampling_enabled": pp.sampling_enabled,
                "n_cells_sample": pp.n_cells_sample,
            },
            "pca": {
                "centering": pca.centering,
                "scaling": pca.scaling,
                "immaturity_marker": self.input_panel.immaturity_marker(),
                "maturity_marker": self.input_panel.maturity_marker(),
            },
        }

    def _collect_tab2_settings(self) -> dict:
        s = self._collect_common_settings()
        fc = self.analysis_panel.get_fitting_config()
        gene_set = self.analysis_panel.gene_set_edit.toPlainText().strip()
        s["tab2"] = {
            "degree_selection": fc.get("degree_selection", "manual"),
            "max_degree": fc.get("max_degree", 3),
            "cv_folds": fc.get("cv_folds", 5),
            "cv_rule": fc.get("cv_rule", "none"),
            "aicc_diff_leq": fc.get("aicc_diff_leq", 0),
            "filter_dropouts": self.analysis_panel.filter_low_expr_cb.isChecked(),
            "dropout_threshold_pct": self.analysis_panel.dropout_threshold_spin.value(),
            "gene_set": gene_set.replace("\n", ", ") if gene_set else "-",
        }
        return s

    def _collect_tab3_settings(self) -> dict:
        s = self._collect_common_settings()
        ap = self.analysis_panel
        tab3_settings: dict = {
            "filter_dropouts": ap.tab3_filter_low_expr_cb.isChecked(),
            "dropout_threshold_pct": ap.tab3_dropout_threshold_spin.value(),
            "classification_method": "method_b",
            "weak_pct": ap.get_weak_pct(),
            "transient_pct": ap.get_transient_pct(),
            "linear_pct": ap.get_linear_pct(),
            "expr_range_top_pct": ap.get_expr_range_top_pct(),
            "lower_pct": ap.get_lower_pct(),
            "upper_pct": ap.get_upper_pct(),
        }
        annotation_genes = ap.get_annotation_genes()
        tab3_settings["annotation_genes"] = ", ".join(annotation_genes) if annotation_genes else "-"
        s["tab3"] = tab3_settings
        return s

    # ------------------------------------------------------------------
    # Data type → auto-populate defaults
    # ------------------------------------------------------------------
    def _on_data_type_for_analysis(self, is_scrna: bool):
        ap = self.analysis_panel
        ap.tab3_filter_low_expr_cb.setChecked(is_scrna)
        if is_scrna:
            ap.degree_selection_combo.setCurrentIndex(2)
            ap.max_degree_spin.setValue(2)
            ap.cv_folds_spin.setValue(5)
            ap.use_subsample_cb.setChecked(False)
            ap.filter_low_expr_cb.setChecked(True)
            ap.dropout_threshold_spin.setValue(1.0)
        else:
            ap.degree_selection_combo.setCurrentIndex(1)
            ap.max_degree_spin.setValue(5)
            ap.aicc_diff_leq_spin.setValue(2)
            ap.use_subsample_cb.setChecked(False)
            ap.filter_low_expr_cb.setChecked(False)

    # ------------------------------------------------------------------
    # Plot-tab navigation guard
    # ------------------------------------------------------------------
    def _on_plot_tab_changed(self, index: int):
        if index in (1, 2) and self._pca_cache.confirmed_pc1 is None:
            QMessageBox.information(
                self,
                "Direction not confirmed",
                "Please confirm the direction of the PC1 axis first.",
            )
            self.result_panel.tabs.setCurrentIndex(0)

    # ------------------------------------------------------------------
    # Build analysis configuration
    # ------------------------------------------------------------------
    def _build_config(self) -> TabWorkerInput:
        count_path = self.input_panel.count_matrix_edit.text().strip()
        gene_set_input = self.analysis_panel.gene_set_edit.toPlainText().strip()
        fitting_config = self.analysis_panel.get_fitting_config()
        return TabWorkerInput(
            count_matrix_path=Path(count_path) if count_path else None,
            selected_genes_input=gene_set_input or None,
            matrix_orientation=self.input_panel.matrix_orientation(),
            preprocess_config=self.input_panel.get_preprocess_config(),
            pca_config=self.input_panel.get_pca_config(),
            polynomial_degree=fitting_config.get("degree", 2),
            fitting_config=fitting_config,
        )

    # ------------------------------------------------------------------
    # Thread management (shared by all tabs)
    # ------------------------------------------------------------------
    def _start_worker(self, worker, finished_slot, tab_num: int):
        """Wire *worker* onto a new QThread and start it.

        Parameters
        ----------
        worker : BaseWorker
            Background worker (already configured).
        finished_slot : callable
            Relay slot for the worker's ``finished`` signal.
        tab_num : int
            Active tab identifier (1, 2, or 3).
        """
        self._analysis_busy = True
        self._active_run_tab = tab_num
        self._thread = QThread()
        self._worker = worker
        worker.moveToThread(self._thread)
        self._thread.started.connect(worker.run)
        worker.progress.connect(self.log_panel.append_log, _QC)
        worker.progress_value.connect(self.log_panel.set_progress, _QC)
        worker.finished.connect(finished_slot, _QC)
        worker.error.connect(self._on_error, _QC)
        worker.finished.connect(self._thread.quit, _QC)
        worker.error.connect(self._thread.quit, _QC)
        self._thread.finished.connect(worker.deleteLater)
        self._thread.finished.connect(self._thread.deleteLater)
        self._thread.finished.connect(self._on_analysis_thread_finished, _QC)
        self._thread.start()

    def _on_analysis_thread_finished(self):
        self._analysis_busy = False
        self._thread = None
        self._worker = None
        tab = self._active_run_tab
        self._active_run_tab = None
        if tab == 1 and self._pca_cache.confirmed_pc1 is None:
            self.input_panel.run_tab1_button.setEnabled(True)
        elif tab == 2:
            self.analysis_panel.run_tab2_button.setEnabled(True)
        elif tab == 3:
            self.analysis_panel.run_tab3_button.setEnabled(True)

    # ------------------------------------------------------------------
    # Worker finished relay slots (QObject → controller delegation)
    # ------------------------------------------------------------------
    def _on_tab1_finished(self, result):
        self._tab1_ctrl.on_pca_finished(result)

    def _on_tab2_finished(self, result):
        self._tab2_ctrl.on_optimized_fitting_finished(result)

    def _on_tab3_finished(self, result):
        self._tab3_ctrl.on_quadratic_fitting_finished(result)

    # ------------------------------------------------------------------
    # Error handling
    # ------------------------------------------------------------------
    def _on_error(self, message: str):
        self.log_panel.append_log(f"[ERROR]\n{message}")
        last_line = message.strip().split("\n")[-1][:100]
        QMessageBox.critical(self, "Analysis error", f"{last_line}\n\n(See log panel for details)")

    # ------------------------------------------------------------------
    # Close
    # ------------------------------------------------------------------
    def closeEvent(self, event):
        if getattr(self, "_thread", None) is not None and self._analysis_busy:
            try:
                self._thread.quit()
                self._thread.wait(3000)
            except RuntimeError:
                pass
        super().closeEvent(event)
