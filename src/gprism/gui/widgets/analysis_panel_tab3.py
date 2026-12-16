"""
gprism.gui.widgets.analysis_panel_tab3
======================================

UI builder functions for Tab 3 (Global Dynamics Map).

Provides controls for dropout filtering, classification thresholds,
circle size adjustment, and annotation gene input with optional file Browse.
Widgets are registered as attributes on *owner* (typically
:class:`AnalysisPanel`).
"""

import re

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
    QVBoxLayout,
    QWidget,
)

from gprism.core.tab3.circle_size import SIZE_METHOD_LABEL_AREA_PROP_RANGE
from gprism.gui.stylesheet import (
    COMPACT_BTN_STYLE,
    INNER_MARGINS,
    RUN_BTN_STYLE,
    SECTION_STYLE,
    SUB_STYLE,
    SUB_STYLE_FIRST,
)
from gprism.gui.widgets.wrap_text import wrap_label

_SPIN_W = 70
_PCT_COMBO_W = 84


def build_tab3_group(owner: QWidget) -> QGroupBox:
    """Build the Tab 3 ``QGroupBox`` and attach controls as attributes on *owner*.

    Parameters
    ----------
    owner : QWidget
        Typically an :class:`~gprism.gui.widgets.analysis_panel.AnalysisPanel` instance.
    """
    gdm_group = QGroupBox("Tab3: Global Dynamics Map")
    gdm_group.setStyleSheet(SECTION_STYLE)
    gdm_group.setMinimumWidth(1)
    gdm = QVBoxLayout()
    gdm.setSpacing(3)
    gdm.setContentsMargins(8, 12, 8, 8)

    qcf_lbl = QLabel("Quadratic curve fitting")
    qcf_lbl.setStyleSheet(SUB_STYLE_FIRST)
    gdm.addWidget(qcf_lbl)

    qcf = QVBoxLayout()
    qcf.setSpacing(3)
    qcf.setContentsMargins(*INNER_MARGINS)

    owner.tab3_filter_low_expr_cb = QCheckBox("Ignore near-zero points")
    owner.tab3_filter_low_expr_cb.setChecked(True)
    qcf.addWidget(owner.tab3_filter_low_expr_cb)

    h_nz3 = QHBoxLayout()
    h_nz3.setSpacing(6)
    h_nz3.addSpacing(22)
    owner.tab3_dropout_threshold_spin = QDoubleSpinBox()
    owner.tab3_dropout_threshold_spin.setRange(0.0, 100.0)
    owner.tab3_dropout_threshold_spin.setValue(1.0)
    owner.tab3_dropout_threshold_spin.setSuffix(" %")
    owner.tab3_dropout_threshold_spin.setDecimals(1)
    owner.tab3_dropout_threshold_spin.setFixedWidth(_SPIN_W)
    h_nz3.addWidget(QLabel("Threshold:"))
    h_nz3.addWidget(owner.tab3_dropout_threshold_spin)
    h_nz3.addStretch()
    qcf.addLayout(h_nz3)

    gdm.addLayout(qcf)

    gdm.addSpacing(4)
    owner.run_tab3_button = QPushButton("\u25b6  Run: Global Dynamics")
    owner.run_tab3_button.setMaximumWidth(260)
    owner.run_tab3_button.setStyleSheet(RUN_BTN_STYLE)
    gdm.addWidget(owner.run_tab3_button)

    ga_lbl = QLabel("\U0001f3a8 Adjust appearance (Editable after run)")
    ga_lbl.setStyleSheet(SUB_STYLE)
    gdm.addWidget(ga_lbl)

    ga = QVBoxLayout()
    ga.setSpacing(3)
    ga.setContentsMargins(0, 2, 0, 2)

    th_lbl = QLabel("Thresholds for trend classification")
    th_lbl.setStyleSheet(SUB_STYLE_FIRST)
    ga.addWidget(th_lbl)

    th_inner = QVBoxLayout()
    th_inner.setContentsMargins(*INNER_MARGINS)
    th_inner.setSpacing(3)

    h_bw = QHBoxLayout()
    h_bw.setSpacing(6)
    owner._method_b_weak_label = QLabel("Significant: Distance from the origin > bottom")
    h_bw.addWidget(owner._method_b_weak_label)
    owner.weak_pct_spin = QDoubleSpinBox()
    owner.weak_pct_spin.setRange(1.0, 100.0)
    owner.weak_pct_spin.setValue(10.0)
    owner.weak_pct_spin.setSingleStep(5.0)
    owner.weak_pct_spin.setDecimals(1)
    owner.weak_pct_spin.setSuffix(" %")
    owner.weak_pct_spin.setFixedWidth(_SPIN_W + 5)
    h_bw.addWidget(owner.weak_pct_spin)
    h_bw.addStretch()
    th_inner.addLayout(h_bw)

    h_bt = QHBoxLayout()
    h_bt.setSpacing(6)
    owner._method_b_trans_label = QLabel("Transient: |a / avg_rate| > bottom")
    h_bt.addWidget(owner._method_b_trans_label)
    owner.transient_pct_spin = QDoubleSpinBox()
    owner.transient_pct_spin.setRange(0.0, 100.0)
    owner.transient_pct_spin.setValue(90.0)
    owner.transient_pct_spin.setSingleStep(5.0)
    owner.transient_pct_spin.setDecimals(1)
    owner.transient_pct_spin.setSuffix(" %")
    owner.transient_pct_spin.setFixedWidth(_SPIN_W + 5)
    h_bt.addWidget(owner.transient_pct_spin)
    h_bt.addStretch()
    th_inner.addLayout(h_bt)

    h_bl = QHBoxLayout()
    h_bl.setSpacing(6)
    owner._method_b_linear_label = QLabel("Linear: |a / avg_rate| < bottom")
    h_bl.addWidget(owner._method_b_linear_label)
    owner.linear_pct_spin = QDoubleSpinBox()
    owner.linear_pct_spin.setRange(0.0, 100.0)
    owner.linear_pct_spin.setValue(10.0)
    owner.linear_pct_spin.setSingleStep(5.0)
    owner.linear_pct_spin.setDecimals(1)
    owner.linear_pct_spin.setSuffix(" %")
    owner.linear_pct_spin.setFixedWidth(_SPIN_W + 5)
    h_bl.addWidget(owner.linear_pct_spin)
    h_bl.addStretch()
    th_inner.addLayout(h_bl)

    ga.addLayout(th_inner)

    cs_lbl = QLabel("Circle size")
    cs_lbl.setStyleSheet(SUB_STYLE)
    ga.addWidget(cs_lbl)

    cs_inner = QVBoxLayout()
    cs_inner.setContentsMargins(*INNER_MARGINS)
    cs_inner.setSpacing(3)

    owner._cs_measure_lbl = wrap_label(
        QLabel(
            "Measure gene expression variability by percentile range "
            f"({SIZE_METHOD_LABEL_AREA_PROP_RANGE})"
        )
    )
    cs_inner.addWidget(owner._cs_measure_lbl)

    h_csp = QHBoxLayout()
    h_csp.setSpacing(6)
    owner.expr_range_pct_label = QLabel("Highlight top")
    owner.expr_range_pct_spin = QDoubleSpinBox()
    owner.expr_range_pct_spin.setRange(0.1, 50.0)
    owner.expr_range_pct_spin.setValue(5.0)
    owner.expr_range_pct_spin.setSingleStep(1.0)
    owner.expr_range_pct_spin.setDecimals(1)
    owner.expr_range_pct_spin.setSuffix(" %")
    owner.expr_range_pct_spin.setFixedWidth(_SPIN_W + 10)
    h_csp.addWidget(owner.expr_range_pct_label)
    h_csp.addWidget(owner.expr_range_pct_spin)
    h_csp.addStretch()
    cs_inner.addLayout(h_csp)

    h_pct_cutoff = QHBoxLayout()
    h_pct_cutoff.setSpacing(6)
    owner.lower_pct_label = QLabel("Lower cutoff")
    owner.lower_pct_combo = QComboBox()
    for v in [0, 5, 10, 25, 40]:
        owner.lower_pct_combo.addItem(f"P{v}", v)
    owner.lower_pct_combo.setCurrentIndex(0)  # P0
    owner.lower_pct_combo.setFixedWidth(_PCT_COMBO_W)
    owner.upper_pct_label = QLabel("Upper cutoff")
    owner.upper_pct_combo = QComboBox()
    for v in [60, 75, 90, 95, 100]:
        owner.upper_pct_combo.addItem(f"P{v}", v)
    owner.upper_pct_combo.setCurrentIndex(4)  # P100
    owner.upper_pct_combo.setFixedWidth(_PCT_COMBO_W)
    h_pct_cutoff.addWidget(owner.lower_pct_label)
    h_pct_cutoff.addWidget(owner.lower_pct_combo)
    h_pct_cutoff.addWidget(owner.upper_pct_label)
    h_pct_cutoff.addWidget(owner.upper_pct_combo)
    h_pct_cutoff.addStretch()
    cs_inner.addLayout(h_pct_cutoff)

    ga.addLayout(cs_inner)

    ann_header = QHBoxLayout()
    ann_header.setSpacing(4)
    ann_lbl = QLabel("Annotation genes")
    ann_lbl.setStyleSheet(SUB_STYLE)
    ann_header.addWidget(ann_lbl)
    ann_header.addStretch()
    browse_btn = QPushButton("Browse")
    browse_btn.setStyleSheet(COMPACT_BTN_STYLE)
    browse_btn.setMaximumWidth(72)
    browse_btn.clicked.connect(lambda: pick_annotation_genes_file(owner))
    ann_header.addWidget(browse_btn)
    ga.addLayout(ann_header)

    ann_inner = QVBoxLayout()
    ann_inner.setContentsMargins(*INNER_MARGINS)
    ann_inner.setSpacing(3)

    owner.annotation_genes_edit = QPlainTextEdit()
    owner.annotation_genes_edit.setPlaceholderText(
        "Gene names to annotate (comma or newline separated)"
    )
    owner.annotation_genes_edit.setMaximumHeight(56)
    ann_inner.addWidget(owner.annotation_genes_edit)

    owner.annotate_btn = QPushButton("Annotate")
    owner.annotate_btn.setMaximumWidth(100)
    owner.annotate_btn.setEnabled(False)
    ann_inner.addWidget(owner.annotate_btn)

    ga.addLayout(ann_inner)

    gdm.addLayout(ga)
    gdm_group.setLayout(gdm)
    return gdm_group


def get_expr_range_top_pct(panel: QWidget) -> float:
    """Return the percentage of top variable genes to enlarge."""
    return panel.expr_range_pct_spin.value()


def get_lower_pct(panel: QWidget) -> int:
    """Return the lower percentile cutoff for expression range."""
    return panel.lower_pct_combo.currentData()


def get_upper_pct(panel: QWidget) -> int:
    """Return the upper percentile cutoff for expression range."""
    return panel.upper_pct_combo.currentData()


def get_tab3_footer_circle_size_bullet(panel: QWidget) -> str:
    """Return the circle-size summary string for the left column of the Tab 3 footer."""
    lo = panel.lower_pct_combo.currentText()
    hi = panel.upper_pct_combo.currentText()
    top_val = panel.expr_range_pct_spin.value()
    top_suffix = panel.expr_range_pct_spin.suffix()
    head = "Circle size: Percentile Range"
    detail = (
        f"Lower cutoff {lo}, Upper cutoff {hi}, "
        f"Highlight top {top_val:.1f}{top_suffix}, {SIZE_METHOD_LABEL_AREA_PROP_RANGE}"
    )
    return f"{head}\n  {detail}"


def get_weak_pct(panel: QWidget) -> float:
    """Return the bottom percentile threshold for Weak Trend (Method B)."""
    return panel.weak_pct_spin.value()


def get_transient_pct(panel: QWidget) -> float:
    """Return the top percentile threshold for Transient classes (Method B)."""
    return panel.transient_pct_spin.value()


def get_linear_pct(panel: QWidget) -> float:
    """Return the bottom percentile threshold for Linear classes (Method B)."""
    return panel.linear_pct_spin.value()


def get_annotation_genes(panel: QWidget) -> list[str]:
    """Parse and return the annotation gene names from the text box."""
    text = panel.annotation_genes_edit.toPlainText().strip()
    if not text:
        return []
    genes = re.split(r"[,\n\r]+", text)
    return [g.strip() for g in genes if g.strip()]


def pick_annotation_genes_file(panel: QWidget) -> None:
    """Open a file dialog and load the selected gene list into the annotation box.

    File formats match Tab 2 gene-set Browse: ``.txt``, ``.csv``, and ``.tsv``.
    The file contents are placed in the text box as-is.
    """
    path, _ = QFileDialog.getOpenFileName(
        panel, "Select annotation gene file", "", "Text files (*.csv *.tsv *.txt);;All files (*)"
    )
    if path:
        try:
            with open(path, encoding="utf-8") as f:
                panel.annotation_genes_edit.setPlainText(f.read())
        except Exception as e:
            panel.annotation_genes_edit.setPlainText(f"Error reading file: {e}")
