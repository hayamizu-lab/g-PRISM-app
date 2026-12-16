"""
g-PRISM Input Panel Widget.

This module defines `InputPanel`, a QWidget for the Input tab of the g-PRISM GUI.
It provides a user interface for specifying input data files, configuring preprocessing steps,
and setting up pseudotime determination
(PC1 labeling) for single-cell or bulk RNA-seq analysis.

UI Sections:
    - Data: Selects the data type (scRNA-seq or bulk), input file, matrix layout, delimiter.
    - Preprocessing: Offers options for cell/gene/mitochondrial filtering, normalization,
      log transform, centering, scaling, and random sampling.
    - Pseudotime determination: Allows the user to specify marker genes, start the analysis,
      and confirm
      the directionality of PC1.

All logic and state transitions are connected to the backend configuration logic,
with tight correspondence of each control to PreprocessConfig attributes and pseudotime flow.
"""

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QRadioButton,
    QSizePolicy,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from gprism.configs import PcaConfig, PreprocessConfig
from gprism.gui.stylesheet import (
    CONFIRM_BTN_STYLE,
    INNER_MARGINS,
    NOTE_STYLE_INDENTED,
    RUN_BTN_STYLE,
    SECTION_STYLE,
    SUB_STYLE,
    SUB_STYLE_FIRST,
)
from gprism.gui.widgets.wrap_text import wrap_label

_SPIN_W = 70

_LSS_SCRNA_TEXT = "Library size scaling"
_LSS_SCRNA_NOTE = "(size factor = median of total count)"
_LSS_OTHER_TEXT = "Equalize total expression per sample"
_LSS_OTHER_NOTE = "(re-scaling, size factor = median of total count)"


class InputPanel(QWidget):
    """
    Main input panel widget for the g-PRISM GUI.

    Provides controls for input data specification, preprocessing configuration,
    and pseudotime marker specification.

    Attributes
    ----------
    scrnaseq_radio : QRadioButton
        Radio button for selecting single-cell RNA-seq data (GUI: Data section).
    other_radio : QRadioButton
        Radio button for selecting bulk RNA-seq data (GUI: Data section).
    count_matrix_edit : QLineEdit
        Line edit to input the filename of the count matrix (GUI: Data section).
    matrix_orientation_combo : QComboBox
        Combo box for selecting the orientation of the count matrix (GUI: Data section).
    filter_cells_cb : QCheckBox
        Checkbox for filtering cells by minimum detected genes (Preprocessing - QC section).
    min_genes_spin : QSpinBox
        SpinBox for minimum number of detected genes to keep a cell (Preprocessing - QC).
    max_genes_spin : QSpinBox
        SpinBox for maximum allowed number of detected genes per cell (QC).
    filter_mt_cb : QCheckBox
        Checkbox for filtering cells by mitochondrial content (QC).
    max_pct_mt_spin : QDoubleSpinBox
        SpinBox for the max percent MT genes (QC).
    filter_genes_cb : QCheckBox
        Checkbox for filtering genes by detected cells/samples (Gene Filtering).
    min_cells_spin : QSpinBox
        SpinBox for minimum cells/samples a gene must be detected in (Gene Filtering).
    library_size_scaling_cb : QCheckBox
        Checkbox for applying library size scaling / equalization (Normalization).
    log_transform_cb : QCheckBox
        Checkbox for log-transforming the data (Normalization).
    centering_cb : QCheckBox
        Checkbox for (pre-PC1) centering (Standardization).
    scaling_cb : QCheckBox
        Checkbox for (pre-PC1) scaling (Standardization).
    sampling_cb : QCheckBox
        Checkbox to enable random sampling of cells/samples (Random sampling).
    n_cells_sample_spin : QSpinBox
        Number of cells/samples to sample if sampling is enabled (Random sampling).
    immaturity_marker_edit : QLineEdit
        Input for immaturity marker gene (Pseudotime).
    maturity_marker_edit : QLineEdit
        Input for maturity marker gene (Pseudotime).
    run_tab1_button : QPushButton
        Button to trigger PC1 calculation (Pseudotime).
    confirm_btn : QPushButton
        Button to confirm the direction of PC1 (Pseudotime).
    """

    def __init__(self):
        """
        Initialize the InputPanel widget and create all GUI elements.

        Notes
        -----
        Assembles Data, Preprocessing, and Pseudotime determination sections.
        Each widget maps directly to an entry in configuration or controls the analysis flow.
        """
        super().__init__()
        self.setMinimumWidth(1)

        root = QVBoxLayout()
        root.setContentsMargins(4, 4, 4, 4)
        root.setSpacing(8)

        # ==============================================================
        # Data Section (GUI)
        # ==============================================================
        data_group = QGroupBox("Data")
        data_group.setStyleSheet(SECTION_STYLE)
        data_group.setMinimumWidth(1)
        d_lay = QVBoxLayout()
        d_lay.setContentsMargins(8, 12, 8, 8)
        d_lay.setSpacing(6)

        # Select data type (scRNA-seq or Bulk RNA-seq)
        dtype_row = QHBoxLayout()
        dtype_row.setSpacing(12)
        self.scrnaseq_radio = QRadioButton("Single-cell RNA-seq")
        self.other_radio = QRadioButton("Bulk RNA-seq")
        self.scrnaseq_radio.setChecked(True)
        dtype_row.addWidget(self.scrnaseq_radio)
        dtype_row.addWidget(self.other_radio)
        dtype_row.addStretch()
        d_lay.addLayout(dtype_row)

        # Data file input and orientation selection
        self.count_matrix_edit = QLineEdit()
        self.matrix_orientation_combo = QComboBox()
        self.matrix_orientation_combo.addItem("Row: cell, Col: gene (default)", "cells_x_genes")
        self.matrix_orientation_combo.addItem("Row: gene, Col: cell", "genes_x_cells")
        self.matrix_orientation_combo.setMinimumWidth(1)
        self.matrix_orientation_combo.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed
        )
        self.matrix_orientation_combo.setSizeAdjustPolicy(
            QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon
        )
        self.matrix_orientation_combo.setMinimumContentsLength(12)

        form = QFormLayout()
        form.setSpacing(6)
        form.setLabelAlignment(Qt.AlignmentFlag.AlignLeft)
        form.setFormAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
        form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        form.addRow("Count matrix:", self._browse_row(self.count_matrix_edit))
        form.addRow("Matrix layout:", self.matrix_orientation_combo)
        d_lay.addLayout(form)

        data_group.setLayout(d_lay)
        root.addWidget(data_group)

        # ==============================================================
        # Preprocessing Section (GUI)
        # ==============================================================
        pp_group = QGroupBox("Preprocessing")
        pp_group.setStyleSheet(SECTION_STYLE)
        pp_group.setMinimumWidth(1)
        pp = QVBoxLayout()
        pp.setContentsMargins(8, 12, 8, 8)
        pp.setSpacing(2)

        # --- Cell Quality Control (QC), only for scRNA-seq ---
        self._qc_lbl = QLabel("QC")
        self._qc_lbl.setStyleSheet(SUB_STYLE_FIRST)
        pp.addWidget(self._qc_lbl)

        qc_inner = QVBoxLayout()
        qc_inner.setContentsMargins(*INNER_MARGINS)
        qc_inner.setSpacing(2)

        # Minimum genes per cell filter
        h_cf1 = QHBoxLayout()
        h_cf1.setSpacing(4)
        self.filter_cells_cb = QCheckBox("Exclude cells: fewer than")
        self.filter_cells_cb.setChecked(False)
        self.min_genes_spin = QSpinBox()
        self.min_genes_spin.setRange(0, 100000)
        self.min_genes_spin.setValue(200)
        self.min_genes_spin.setFixedWidth(_SPIN_W)
        h_cf1.addWidget(self.filter_cells_cb)
        h_cf1.addWidget(self.min_genes_spin)
        h_cf1.addStretch()
        qc_inner.addLayout(h_cf1)

        # Maximum genes per cell filter
        h_cf2 = QHBoxLayout()
        h_cf2.setSpacing(4)
        h_cf2.addSpacing(28)
        self._cell_filter_lbl_or = QLabel("or more than")
        self.max_genes_spin = QSpinBox()
        self.max_genes_spin.setRange(100, 100000)
        self.max_genes_spin.setValue(8500)
        self.max_genes_spin.setSingleStep(100)
        self.max_genes_spin.setFixedWidth(_SPIN_W)
        self._cell_filter_lbl_tail = QLabel("detected genes")
        h_cf2.addWidget(self._cell_filter_lbl_or)
        h_cf2.addWidget(self.max_genes_spin)
        h_cf2.addWidget(self._cell_filter_lbl_tail)
        h_cf2.addStretch()
        qc_inner.addLayout(h_cf2)

        # List for toggling / showing relevant widgets for scRNA
        self._cell_filter_widgets = [
            self.filter_cells_cb,
            self.min_genes_spin,
            self._cell_filter_lbl_or,
            self.max_genes_spin,
            self._cell_filter_lbl_tail,
        ]

        # Mitochondrial content filter (scRNA only)
        h_mt = QHBoxLayout()
        h_mt.setSpacing(4)
        self.filter_mt_cb = QCheckBox("Exclude cells: MT genes >=")
        self.filter_mt_cb.setChecked(False)
        self.max_pct_mt_spin = QDoubleSpinBox()
        self.max_pct_mt_spin.setRange(0, 100)
        self.max_pct_mt_spin.setValue(20.0)
        self.max_pct_mt_spin.setSuffix(" %")
        self.max_pct_mt_spin.setFixedWidth(_SPIN_W)
        h_mt.addWidget(self.filter_mt_cb)
        h_mt.addWidget(self.max_pct_mt_spin)
        h_mt.addStretch()
        self._mt_widgets = [self.filter_mt_cb, self.max_pct_mt_spin]
        qc_inner.addLayout(h_mt)

        pp.addLayout(qc_inner)

        # --- Gene filtering ---
        gf_lbl = QLabel("Gene filtering")
        gf_lbl.setStyleSheet(SUB_STYLE)
        pp.addWidget(gf_lbl)

        gf_inner = QVBoxLayout()
        gf_inner.setContentsMargins(*INNER_MARGINS)
        gf_inner.setSpacing(2)
        h_fg = QHBoxLayout()
        h_fg.setSpacing(4)
        self.filter_genes_cb = QCheckBox("Keep genes detected in >=")
        self.filter_genes_cb.setChecked(False)
        self.min_cells_spin = QSpinBox()
        self.min_cells_spin.setRange(0, 100000)
        self.min_cells_spin.setValue(3)
        self.min_cells_spin.setFixedWidth(_SPIN_W)
        self._fg_lbl = QLabel("cells")
        h_fg.addWidget(self.filter_genes_cb)
        h_fg.addWidget(self.min_cells_spin)
        h_fg.addWidget(self._fg_lbl)
        h_fg.addStretch()
        gf_inner.addLayout(h_fg)
        pp.addLayout(gf_inner)

        # --- Normalization ---
        norm_lbl = QLabel("Normalization")
        norm_lbl.setStyleSheet(SUB_STYLE)
        pp.addWidget(norm_lbl)

        norm_inner = QVBoxLayout()
        norm_inner.setContentsMargins(*INNER_MARGINS)
        norm_inner.setSpacing(2)

        self.library_size_scaling_cb = QCheckBox(_LSS_SCRNA_TEXT)
        self.library_size_scaling_cb.setChecked(True)
        norm_inner.addWidget(self.library_size_scaling_cb)
        self._lss_note_label = wrap_label(QLabel(_LSS_SCRNA_NOTE))
        self._lss_note_label.setStyleSheet(NOTE_STYLE_INDENTED)
        norm_inner.addWidget(self._lss_note_label)

        self.log_transform_cb = QCheckBox("Log transformation (log\u2082(1+value))")
        self.log_transform_cb.setChecked(True)
        norm_inner.addWidget(self.log_transform_cb)

        pp.addLayout(norm_inner)

        # --- Standardization ---
        std_lbl = QLabel("Standardization")
        std_lbl.setStyleSheet(SUB_STYLE)
        pp.addWidget(std_lbl)

        std_inner = QVBoxLayout()
        std_inner.setContentsMargins(*INNER_MARGINS)
        std_inner.setSpacing(2)

        self.centering_cb = QCheckBox("Centering (subtract mean) before computing PC1")
        self.centering_cb.setChecked(True)
        std_inner.addWidget(self.centering_cb)

        self.scaling_cb = QCheckBox("Scaling (divide by s.d.) before computing PC1")
        self.scaling_cb.setChecked(True)
        std_inner.addWidget(self.scaling_cb)

        pp.addLayout(std_inner)

        # --- Random sampling ---
        samp_lbl = QLabel("Random sampling")
        samp_lbl.setStyleSheet(SUB_STYLE)
        pp.addWidget(samp_lbl)

        samp_inner = QVBoxLayout()
        samp_inner.setContentsMargins(*INNER_MARGINS)
        samp_inner.setSpacing(2)
        h_samp = QHBoxLayout()
        h_samp.setSpacing(4)
        self.sampling_cb = QCheckBox("Use only")
        self.sampling_cb.setChecked(False)
        self.n_cells_sample_spin = QSpinBox()
        self.n_cells_sample_spin.setRange(100, 100000)
        self.n_cells_sample_spin.setValue(2000)
        self.n_cells_sample_spin.setSingleStep(100)
        self.n_cells_sample_spin.setFixedWidth(_SPIN_W)
        self.n_cells_sample_spin.setEnabled(False)
        self._samp_lbl = QLabel("cells")
        h_samp.addWidget(self.sampling_cb)
        h_samp.addWidget(self.n_cells_sample_spin)
        h_samp.addWidget(self._samp_lbl)
        h_samp.addStretch()
        samp_inner.addLayout(h_samp)
        pp.addLayout(samp_inner)

        # Enable or disable cell/sample count spinbox according to sampling checkbox
        self.sampling_cb.stateChanged.connect(
            lambda: self.n_cells_sample_spin.setEnabled(self.sampling_cb.isChecked())
        )

        pp_group.setLayout(pp)
        root.addWidget(pp_group)

        # ==============================================================
        # Pseudotime determination Section (GUI)
        # ==============================================================
        pt_group = QGroupBox("Pseudotime determination")
        pt_group.setStyleSheet(SECTION_STYLE)
        pt_group.setMinimumWidth(1)
        pt = QVBoxLayout()
        pt.setContentsMargins(8, 12, 8, 8)
        pt.setSpacing(6)

        # Input for marker genes
        self.immaturity_marker_edit = QLineEdit()
        self.immaturity_marker_edit.setPlaceholderText("e.g. HMGA1")
        self.maturity_marker_edit = QLineEdit()
        self.maturity_marker_edit.setPlaceholderText("e.g. TNNT2")

        mk_form = QFormLayout()
        mk_form.setSpacing(6)
        mk_form.setLabelAlignment(Qt.AlignmentFlag.AlignLeft)
        mk_form.setFormAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
        mk_form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)
        mk_form.addRow("Immaturity marker:", self.immaturity_marker_edit)
        mk_form.addRow("Maturity marker:", self.maturity_marker_edit)
        pt.addLayout(mk_form)

        # Button for running Tab1 analysis (PC1 calculation)
        self.run_tab1_button = QPushButton("\u25b6  Run: Get PC1")
        self.run_tab1_button.setMaximumWidth(220)
        self.run_tab1_button.setStyleSheet(RUN_BTN_STYLE)
        pt.addWidget(self.run_tab1_button)

        pt.addSpacing(6)

        self._confirm_question = QLabel("Immature (Left) \u2192 Mature (Right)?")
        self._confirm_question.setStyleSheet("font-weight: bold;")
        pt.addWidget(self._confirm_question)

        # Info label for axis flipping
        self._flip_instruction = wrap_label(
            QLabel(
                "If you do not agree with the direction of PC1 axis, "
                "press the Horizontal Flip button before confirmation."
            )
        )
        pt.addWidget(self._flip_instruction)

        self.confirm_btn = QPushButton("Confirm PC1 direction")
        self.confirm_btn.setMaximumWidth(220)
        self.confirm_btn.setEnabled(False)
        self.confirm_btn.setStyleSheet(CONFIRM_BTN_STYLE)
        pt.addWidget(self.confirm_btn)

        pt_group.setLayout(pt)
        root.addWidget(pt_group)

        root.addStretch()
        self.setLayout(root)

        # Handle toggling of data type: scRNA-seq <-> Bulk RNA-seq
        self.scrnaseq_radio.toggled.connect(self._on_data_type_changed)

    def _on_data_type_changed(self, is_scrna: bool):
        """
        Callback for data type radio button change.

        Parameters
        ----------
        is_scrna : bool
            True if 'Single-cell RNA-seq' is selected, False for bulk RNA-seq.

        Notes
        -----
        Toggles visibility of relevant widgets and sets defaults/labels
        according to the data type.

        GUI Correspondence
        ------------------
        - Shows/hides QC and MT filtering features for scRNA only.
        - Sets normalization and filtering labels and default values for each data type.
        """
        # Show/hide QC and MT widgets based on data type
        for w in self._cell_filter_widgets:
            w.setVisible(is_scrna)
        for w in self._mt_widgets:
            w.setVisible(is_scrna)
        self._qc_lbl.setVisible(is_scrna)

        # Update labels and default switches according to type
        if is_scrna:
            self.library_size_scaling_cb.setText(_LSS_SCRNA_TEXT)
            self._lss_note_label.setText(_LSS_SCRNA_NOTE)
            self.library_size_scaling_cb.setChecked(True)
            self.filter_cells_cb.setChecked(False)
            self.filter_mt_cb.setChecked(False)
            self.log_transform_cb.setChecked(True)
            self._fg_lbl.setText("cells")
            self._samp_lbl.setText("cells")
        else:
            self.library_size_scaling_cb.setText(_LSS_OTHER_TEXT)
            self._lss_note_label.setText(_LSS_OTHER_NOTE)
            self.library_size_scaling_cb.setChecked(True)
            self.log_transform_cb.setChecked(True)
            self._fg_lbl.setText("samples")
            self._samp_lbl.setText("samples")

    def _browse_row(self, edit: QLineEdit) -> QWidget:
        """
        Helper to create a horizontal widget (edit and Browse button) for file selection.

        Parameters
        ----------
        edit : QLineEdit
            The QLineEdit to be filled with the selected file path.

        Returns
        -------
        QWidget
            Composite widget for inclusion in a form row.

        Notes
        -----
        Used in Data section: 'Count matrix' file selection.
        """
        btn = QPushButton("Browse")
        btn.setMaximumWidth(80)
        btn.clicked.connect(lambda: self._pick_file(edit))
        self._browse_btn = btn
        w = QWidget()
        h = QHBoxLayout()
        h.setContentsMargins(0, 0, 0, 0)
        h.setSpacing(4)
        h.addWidget(edit, 1)
        h.addWidget(btn)
        w.setLayout(h)
        return w

    def _pick_file(self, edit: QLineEdit):
        """
        Opens a file dialog and fills `edit` with the selected path.

        Parameters
        ----------
        edit : QLineEdit
            The QLineEdit to update.

        Notes
        -----
        Triggered by 'Browse' button in the Data section.
        """
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Select file",
            "",
            "Data files (*.csv *.tsv *.pkl *.pickle *.h5ad);;All files (*)",
        )
        if path:
            edit.setText(path)

    def matrix_orientation(self) -> str:
        """
        Returns the selected matrix orientation as a string identifier.

        Returns
        -------
        str
            'cells_x_genes' or 'genes_x_cells' depending on selection.

        Notes
        -----
        Used when loading input matrix for analysis;
        selection made in Data section of the GUI.
        """
        data = self.matrix_orientation_combo.currentData()
        return str(data) if data is not None else "cells_x_genes"

    def immaturity_marker(self) -> str:
        """
        Get the text for the immaturity marker.

        Returns
        -------
        str
            The entered immaturity marker gene (stripped of whitespace).

        Notes
        -----
        Used as part of marker specification for PC1 labeling.
        """
        return self.immaturity_marker_edit.text().strip()

    def maturity_marker(self) -> str:
        """
        Get the text for the maturity marker.

        Returns
        -------
        str
            The entered maturity marker gene (stripped of whitespace).

        Notes
        -----
        Used as part of marker specification for PC1 labeling.
        """
        return self.maturity_marker_edit.text().strip()

    def get_preprocess_config(self) -> PreprocessConfig:
        """
        Build a PreprocessConfig object from the UI state.

        Returns
        -------
        PreprocessConfig
            Configuration corresponding to selected preprocessing options.

        Notes
        -----
        Used by the backend to run preprocessing pipeline with settings specified in the UI.
        Each field corresponds closely to a PreprocessConfig constructor argument.

        Mathematical Notes
        -----------------
        - Log transform applies log₂(1 + value) when enabled.
        - Library size scaling factor is the median of the total count distribution.
        - Optionally, cell/MT/gene filtering and random sampling are enabled based on checkboxes.
        """
        is_scrna = self.scrnaseq_radio.isChecked()
        return PreprocessConfig(
            filter_cells=self.filter_cells_cb.isChecked() if is_scrna else False,
            min_genes=self.min_genes_spin.value(),
            filter_max_genes=self.filter_cells_cb.isChecked() if is_scrna else False,
            max_genes=self.max_genes_spin.value(),
            filter_genes=self.filter_genes_cb.isChecked(),
            min_cells=self.min_cells_spin.value(),
            filter_mt=self.filter_mt_cb.isChecked() if is_scrna else False,
            max_pct_mt=self.max_pct_mt_spin.value(),
            library_size_scaling=self.library_size_scaling_cb.isChecked(),
            log_transform=self.log_transform_cb.isChecked(),
            sampling_enabled=self.sampling_cb.isChecked(),
            n_cells_sample=self.n_cells_sample_spin.value(),
        )

    def get_pca_config(self) -> PcaConfig:
        """Build a PcaConfig object from the UI state.

        Returns
        -------
        PcaConfig
            Z-score standardization settings (centering / scaling)
            read from the Standardization checkboxes.
        """
        return PcaConfig(
            centering=self.centering_cb.isChecked(),
            scaling=self.scaling_cb.isChecked(),
        )

    def set_locked(self, locked: bool = True):
        """Lock or unlock data-input and preprocessing widgets.

        Parameters
        ----------
        locked : bool, default True
            If True, disable data-input and preprocessing widgets
            (file path, data type, QC filters, normalization, markers,
            and the Run Tab1 button).  If False, re-enable them.
            Note: the confirm button is managed separately.
        """
        enabled = not locked
        self.count_matrix_edit.setEnabled(enabled)
        self._browse_btn.setEnabled(enabled)
        self.scrnaseq_radio.setEnabled(enabled)
        self.other_radio.setEnabled(enabled)
        self.matrix_orientation_combo.setEnabled(enabled)
        self.filter_cells_cb.setEnabled(enabled)
        self.min_genes_spin.setEnabled(enabled)
        self.max_genes_spin.setEnabled(enabled)
        self.filter_mt_cb.setEnabled(enabled)
        self.max_pct_mt_spin.setEnabled(enabled)
        self.filter_genes_cb.setEnabled(enabled)
        self.min_cells_spin.setEnabled(enabled)
        self.library_size_scaling_cb.setEnabled(enabled)
        self.log_transform_cb.setEnabled(enabled)
        self.centering_cb.setEnabled(enabled)
        self.scaling_cb.setEnabled(enabled)
        self.sampling_cb.setEnabled(enabled)
        self.n_cells_sample_spin.setEnabled(enabled)
        self.immaturity_marker_edit.setEnabled(enabled)
        self.maturity_marker_edit.setEnabled(enabled)
        self.run_tab1_button.setEnabled(enabled)
