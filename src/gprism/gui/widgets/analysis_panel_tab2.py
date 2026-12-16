"""
gprism.gui.widgets.analysis_panel_tab2
======================================

UI builder functions for Tab 2 (Individual Kinetics Modeling).

Provides parameter controls for polynomial fitting (degree selection, CV
settings, subsampling, dropout filtering) and plot appearance (y-axis, curve
display).  Widgets are registered as attributes on *owner* (typically
:class:`AnalysisPanel`).
"""

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from gprism.gui.stylesheet import (
    COMPACT_BTN_STYLE,
    INNER_MARGINS,
    NOTE_STYLE,
    RUN_BTN_STYLE,
    SECTION_STYLE,
    SUB_STYLE,
    SUB_STYLE_FIRST,
)
from gprism.gui.widgets.wrap_text import wrap_label

_SPIN_W = 70


def build_tab2_group(owner: QWidget) -> QGroupBox:
    """Build the Tab 2 ``QGroupBox`` and attach controls as attributes on *owner*.

    Parameters
    ----------
    owner : QWidget
        Typically an :class:`~gprism.gui.widgets.analysis_panel.AnalysisPanel` instance.
    """
    ikm_group = QGroupBox("Tab2: Individual Kinetics Modeling")
    ikm_group.setStyleSheet(SECTION_STYLE)
    ikm_group.setMinimumWidth(1)
    ikm = QVBoxLayout()
    ikm.setSpacing(3)
    ikm.setContentsMargins(8, 12, 8, 8)

    # --- Polynomial curve fitting ---
    pcf_lbl = QLabel("Polynomial curve fitting")
    pcf_lbl.setStyleSheet(SUB_STYLE_FIRST)
    ikm.addWidget(pcf_lbl)

    pcf = QVBoxLayout()
    pcf.setSpacing(3)
    pcf.setContentsMargins(*INNER_MARGINS)

    gs_header = QHBoxLayout()
    gs_header.setSpacing(4)
    gs_header.addWidget(QLabel("Gene set:"))
    gs_header.addStretch()
    gs_btn = QPushButton("Browse")
    gs_btn.setStyleSheet(COMPACT_BTN_STYLE)
    gs_btn.setMaximumWidth(72)
    gs_btn.clicked.connect(lambda: pick_gene_set_file(owner))
    gs_header.addWidget(gs_btn)
    pcf.addLayout(gs_header)

    owner.gene_set_edit = QPlainTextEdit()
    owner.gene_set_edit.setPlaceholderText("e.g. HMGA1, TUBB1, NFE2")
    owner.gene_set_edit.setMaximumHeight(56)
    pcf.addWidget(owner.gene_set_edit)

    h_ms = QHBoxLayout()
    h_ms.setSpacing(6)
    h_ms.addWidget(QLabel("Model selection:"))
    owner.degree_selection_combo = QComboBox()
    owner.degree_selection_combo.addItem("Fixed degree", userData="manual")
    owner.degree_selection_combo.addItem("AICc", userData="aicc")
    owner.degree_selection_combo.addItem("CV-MAE", userData="cv_mae")
    owner.degree_selection_combo.setMaximumWidth(140)
    h_ms.addWidget(owner.degree_selection_combo)
    h_ms.addStretch()
    pcf.addLayout(h_ms)

    h_md = QHBoxLayout()
    h_md.setSpacing(6)
    h_md.addWidget(QLabel("Max polynomial degree:"))
    owner.max_degree_spin = QSpinBox()
    owner.max_degree_spin.setRange(2, 9)
    owner.max_degree_spin.setValue(3)
    owner.max_degree_spin.setFixedWidth(_SPIN_W)
    owner.max_degree_spin.setToolTip(
        "Maximum polynomial degree to test (d=0,1,2,...,max_degree).\n"
        "For 'Fixed degree', only degree=max_degree is used.\n"
        "For AICc or CV-MAE, all degrees up to max_degree are tested."
    )
    h_md.addWidget(owner.max_degree_spin)
    h_md.addStretch()
    pcf.addLayout(h_md)

    h_cvf = QHBoxLayout()
    h_cvf.setSpacing(6)
    owner.cv_folds_label = QLabel("CV folds:")
    owner.cv_folds_spin = QSpinBox()
    owner.cv_folds_spin.setRange(2, 20)
    owner.cv_folds_spin.setValue(5)
    owner.cv_folds_spin.setFixedWidth(_SPIN_W)
    h_cvf.addWidget(owner.cv_folds_label)
    h_cvf.addWidget(owner.cv_folds_spin)
    h_cvf.addStretch()
    pcf.addLayout(h_cvf)

    h_cvr = QHBoxLayout()
    h_cvr.setSpacing(6)
    owner.cv_rule_label = QLabel("CV rule:")
    owner.cv_rule_combo = QComboBox()
    owner.cv_rule_combo.addItem("None (min error)", userData="none")
    owner.cv_rule_combo.addItem("1-SE rule", userData="classic_1se")
    owner.cv_rule_combo.setFixedWidth(_SPIN_W + 40)
    h_cvr.addWidget(owner.cv_rule_label)
    h_cvr.addWidget(owner.cv_rule_combo)
    h_cvr.addStretch()
    pcf.addLayout(h_cvr)

    h_aicc = QHBoxLayout()
    h_aicc.setSpacing(6)
    owner.aicc_diff_leq_label = QLabel("Allow AICc diff \u2264")
    owner.aicc_diff_leq_spin = QSpinBox()
    owner.aicc_diff_leq_spin.setRange(0, 10)
    owner.aicc_diff_leq_spin.setValue(2)
    owner.aicc_diff_leq_spin.setFixedWidth(_SPIN_W)
    owner.aicc_diff_leq_spin.setToolTip(
        "AICc difference tolerance for parsimony.\n"
        "0 = select the degree with the minimum AICc.\n"
        "1\u201310 = select the smallest degree whose AICc is\n"
        "within this value of the minimum (Burnham & Anderson, 2002)."
    )
    h_aicc.addWidget(owner.aicc_diff_leq_label)
    h_aicc.addWidget(owner.aicc_diff_leq_spin)
    h_aicc.addStretch()
    pcf.addLayout(h_aicc)
    owner.aicc_diff_leq_note = wrap_label(
        QLabel("(0\u20132: recommended; 3\u201310: risk of underfit)")
    )
    owner.aicc_diff_leq_note.setStyleSheet(NOTE_STYLE)
    pcf.addWidget(owner.aicc_diff_leq_note)

    def _update_method_controls_visibility():
        method = owner.degree_selection_combo.currentData()
        is_cv = method == "cv_mae"
        is_aicc = method == "aicc"
        owner.cv_folds_label.setVisible(is_cv)
        owner.cv_folds_spin.setVisible(is_cv)
        owner.cv_rule_label.setVisible(is_cv)
        owner.cv_rule_combo.setVisible(is_cv)
        owner.aicc_diff_leq_label.setVisible(is_aicc)
        owner.aicc_diff_leq_spin.setVisible(is_aicc)
        owner.aicc_diff_leq_note.setVisible(is_aicc)

    owner.degree_selection_combo.currentIndexChanged.connect(_update_method_controls_visibility)
    _update_method_controls_visibility()

    h_ss = QHBoxLayout()
    h_ss.setSpacing(6)
    owner.use_subsample_cb = QCheckBox("Use subsampling")
    owner.use_subsample_cb.setChecked(False)
    h_ss.addWidget(owner.use_subsample_cb)
    owner.subsample_n_spin = QSpinBox()
    owner.subsample_n_spin.setRange(10, 10000)
    owner.subsample_n_spin.setValue(500)
    owner.subsample_n_spin.setFixedWidth(_SPIN_W)
    owner.subsample_n_spin.setEnabled(False)
    h_ss.addWidget(QLabel("n ="))
    h_ss.addWidget(owner.subsample_n_spin)
    h_ss.addStretch()
    pcf.addLayout(h_ss)

    owner.use_subsample_cb.stateChanged.connect(
        lambda: owner.subsample_n_spin.setEnabled(owner.use_subsample_cb.isChecked())
    )

    owner.filter_low_expr_cb = QCheckBox("Ignore near-zero points")
    owner.filter_low_expr_cb.setChecked(True)
    pcf.addWidget(owner.filter_low_expr_cb)

    h_nz = QHBoxLayout()
    h_nz.setSpacing(6)
    h_nz.addSpacing(22)
    owner.dropout_threshold_spin = QDoubleSpinBox()
    owner.dropout_threshold_spin.setRange(0.0, 100.0)
    owner.dropout_threshold_spin.setValue(1.0)
    owner.dropout_threshold_spin.setSuffix(" %")
    owner.dropout_threshold_spin.setDecimals(1)
    owner.dropout_threshold_spin.setFixedWidth(_SPIN_W)
    h_nz.addWidget(QLabel("Threshold:"))
    h_nz.addWidget(owner.dropout_threshold_spin)
    h_nz.addStretch()
    pcf.addLayout(h_nz)

    ikm.addLayout(pcf)

    ikm.addSpacing(4)
    owner.run_tab2_button = QPushButton("\u25b6  Run: Individual Kinetics")
    owner.run_tab2_button.setMaximumWidth(260)
    owner.run_tab2_button.setStyleSheet(RUN_BTN_STYLE)
    ikm.addWidget(owner.run_tab2_button)

    app_lbl = QLabel("\U0001f3a8 Adjust appearance (Editable after run)")
    app_lbl.setStyleSheet(SUB_STYLE)
    ikm.addWidget(app_lbl)

    app = QVBoxLayout()
    app.setSpacing(3)
    app.setContentsMargins(*INNER_MARGINS)

    h_yr = QHBoxLayout()
    h_yr.setSpacing(6)
    owner.unified_yaxis_cb = QCheckBox("Fix Y-axis range:")
    owner.unified_yaxis_cb.setChecked(False)
    owner.yaxis_min_spin = QDoubleSpinBox()
    owner.yaxis_min_spin.setRange(-1e6, 1e6)
    owner.yaxis_min_spin.setValue(0.0)
    owner.yaxis_min_spin.setDecimals(2)
    owner.yaxis_min_spin.setFixedWidth(_SPIN_W)
    owner.yaxis_min_spin.setEnabled(False)
    owner.yaxis_max_spin = QDoubleSpinBox()
    owner.yaxis_max_spin.setRange(-1e6, 1e6)
    owner.yaxis_max_spin.setValue(10.0)
    owner.yaxis_max_spin.setDecimals(2)
    owner.yaxis_max_spin.setFixedWidth(_SPIN_W)
    owner.yaxis_max_spin.setEnabled(False)
    h_yr.addWidget(owner.unified_yaxis_cb)
    h_yr.addWidget(owner.yaxis_min_spin)
    h_yr.addWidget(QLabel("\u2013"))
    h_yr.addWidget(owner.yaxis_max_spin)
    h_yr.addStretch()
    app.addLayout(h_yr)

    owner.unified_yaxis_cb.stateChanged.connect(
        lambda: (
            owner.yaxis_min_spin.setEnabled(owner.unified_yaxis_cb.isChecked()),
            owner.yaxis_max_spin.setEnabled(owner.unified_yaxis_cb.isChecked()),
        )
    )

    owner.show_fitting_curves_cb = QCheckBox("Show fitting curves")
    owner.show_fitting_curves_cb.setChecked(True)
    app.addWidget(owner.show_fitting_curves_cb)

    ikm.addLayout(app)
    ikm_group.setLayout(ikm)
    return ikm_group


def get_fitting_config(panel: QWidget) -> dict:
    """Return Tab 2 fitting and model-selection parameters as a dict."""
    return {
        "degree_selection": panel.degree_selection_combo.currentData(),
        "degree": panel.max_degree_spin.value(),
        "max_degree": panel.max_degree_spin.value(),
        "cv_folds": panel.cv_folds_spin.value(),
        "cv_rule": panel.cv_rule_combo.currentData(),
        "aicc_diff_leq": panel.aicc_diff_leq_spin.value(),
        "subsample_n": (
            panel.subsample_n_spin.value() if panel.use_subsample_cb.isChecked() else None
        ),
    }


def get_plotting_config(panel: QWidget) -> dict:
    """Return Tab 2 plot appearance parameters as a dict."""
    return {
        "show_fitting_curves": panel.show_fitting_curves_cb.isChecked(),
    }


def pick_gene_set_file(panel: QWidget) -> None:
    """Open a file dialog and load the selected gene list into the text box."""
    path, _ = QFileDialog.getOpenFileName(
        panel, "Select gene set file", "", "Text files (*.csv *.tsv *.txt);;All files (*)"
    )
    if path:
        try:
            with open(path, encoding="utf-8") as f:
                panel.gene_set_edit.setPlainText(f.read())
        except Exception as e:
            panel.gene_set_edit.setPlainText(f"Error reading file: {e}")
