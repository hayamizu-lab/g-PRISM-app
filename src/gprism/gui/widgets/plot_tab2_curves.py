"""
g-PRISM - Tab2 (Individual Kinetics Modeling & Visualization UI)

This module provides a QWidget subclass (CurvesTab) for displaying
and managing a grid of gene kinetic curves in the g-PRISM GUI.
Each gene is visualized with a d-degree polynomial fit along PC1 pseudotime,
along with expression scatter points. The grid is paginated, searchable,
and adapts to resizing. Interaction is facilitated via Qt widgets.

Key Features
------------
- Displays kinetic curves for user-selected or searched genes in a grid layout.
- Supports pagination and fast search via gene name.
- Grid cells are adaptively sized for the available viewport.
- Interactive with the rest of the GUI: responds to search/pagination and resizing.
- Each gene cell displays expression scatter and a polynomial fit, with subtitle annotation.
"""

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from PySide6.QtCore import QCoreApplication, QEvent, QObject, Qt, QTimer
from PySide6.QtWidgets import (
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)

from gprism.gui.widgets.plot_tab1_pca import _cell_adaptive_style

_MIN_CELL_PX = 220


class _WheelForwarder(QObject):
    """
    Forwards wheel mouse events from inner canvases to the parent scroll area.

    This helper ensures that when scrolling inside a matplotlib FigureCanvas,
    the wheel event correctly scrolls the parent QScrollArea rather than being
    swallowed by the canvas itself.

    Parameters
    ----------
    target_viewport : QWidget
        The viewport (from QScrollArea) to forward wheel events to.
    parent : QObject, optional
        Parent QObject for memory management.
    """

    def __init__(self, target_viewport: QWidget, parent=None):
        super().__init__(parent)
        self._target = target_viewport

    def eventFilter(self, obj, event):
        """
        Filters and forwards QEvent.Type.Wheel events.

        Parameters
        ----------
        obj : QObject
            The object receiving the event.
        event : QEvent
            The event to filter.

        Returns
        -------
        bool
            True if event is handled and should not propagate further.
        """
        # Only catch wheel events and forward to the target viewport
        if event.type() == QEvent.Type.Wheel:
            QCoreApplication.sendEvent(self._target, event)
            return True
        return False


class CurvesTab(QWidget):
    """
    Main widget for Tab2: Visualization and modeling of individual gene kinetics.

    Provides a grid-based UI for viewing d-degree polynomial fits to gene
    expression curves along the PC1 (pseudotime) axis. Supports searching for
    genes by name, paginated navigation, and adapts its grid layout to resizing.

    Layout and widget correspondence:
      - Top: Gene search bar (QLineEdit, QPushButton)
      - Middle: Pagination controls (Prev/Next buttons, QLabel)
      - Main: Scrollable grid (QScrollArea -> QGridLayout+QWidget)
      - Each grid cell: Canvas with scatter/curve and fitted stats

    Attributes
    ----------
    gene_search_edit : QLineEdit
        Textbox for gene name search.
    gene_search_btn : QPushButton
        Button to trigger gene search.
    _curve_scroll : QScrollArea
        The scroll area containing the curve grid.
    _curve_container : QWidget
        The widget containing the curve grid.
    _curve_grid : QGridLayout
        The grid layout for gene canvases.
    _curve_canvases : list of FigureCanvas
        The currently displayed matplotlib canvases.
    _curve_gene_names : list of str
        Corresponding gene names for the displayed canvases.
    _all_curves : dict
        Currently active gene curve data (may be filtered).
    _all_curves_full : dict
        Full gene curve data cache (never filtered).
    _displayed_curves : dict
        The curves being shown on the current page.
    _tab2_result_df : pd.DataFrame or None
        Per-gene polynomial fitting results table (used to look up optimal degrees).
    _ylim : tuple or None
        y-axis limits for all plots.
    _show_curves_flag : bool
        Show/hide polynomial curve overlays.
    _tab2_page, _tab2_page_size, _tab2_gene_list, etc.
        Manage pagination and search state.

    Notes
    -----
    - Signal wiring from GUI buttons, search bar, and scroll events is done
      in __init__.
    - Most updates ultimately funnel through _render_tab2_page().
    """

    def __init__(self):
        """
        Create the curves display tab, including grids, navigation, and search widgets.
        """
        super().__init__()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(4)

        # --- Gene search UI (QLineEdit/QPushButton) ---
        self.gene_search_edit = QLineEdit()
        self.gene_search_edit.setPlaceholderText(
            "Search genes (comma-separated): e.g., TUBB1, NFE2"
        )
        self.gene_search_edit.setMaximumHeight(30)
        self.gene_search_btn = QPushButton("Search")
        self.gene_search_btn.setMaximumWidth(100)

        search_layout = QHBoxLayout()
        search_layout.addWidget(QLabel("Gene search:"))
        search_layout.addWidget(self.gene_search_edit, 1)
        search_layout.addWidget(self.gene_search_btn)
        layout.addLayout(search_layout)

        # --- Pagination controls (buttons/label) ---
        self._tab2_prev_btn = QPushButton("< Prev")
        self._tab2_next_btn = QPushButton("Next >")
        self._tab2_page_label = QLabel("- / -")
        self._tab2_prev_btn.setMaximumWidth(80)
        self._tab2_next_btn.setMaximumWidth(80)
        self._tab2_prev_btn.clicked.connect(self._tab2_go_prev)
        self._tab2_next_btn.clicked.connect(self._tab2_go_next)

        nav_layout = QHBoxLayout()
        nav_layout.addWidget(self._tab2_prev_btn)
        nav_layout.addWidget(self._tab2_page_label)
        nav_layout.addWidget(self._tab2_next_btn)
        nav_layout.addStretch()
        layout.addLayout(nav_layout)

        # --- Main display: Scrollable curve grid ---
        self._curve_scroll = QScrollArea()
        self._curve_scroll.setWidgetResizable(True)
        self._curve_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self._curve_scroll.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self._curve_container = QWidget()
        self._curve_grid = QGridLayout(self._curve_container)
        self._curve_grid.setSpacing(8)
        self._curve_grid.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
        self._curve_scroll.setWidget(self._curve_container)

        # Event/filter setup for resize/wheel forwarding
        self._wheel_forwarder = _WheelForwarder(self._curve_scroll.viewport(), self)
        self._resize_timer = QTimer(self)
        self._resize_timer.setSingleShot(True)
        self._resize_timer.setInterval(200)
        self._resize_timer.timeout.connect(self._on_viewport_resized)
        self._curve_scroll.viewport().installEventFilter(self)
        self._last_cols = 0

        layout.addWidget(self._curve_scroll, 1)

        # --- Internal state & data caches ---
        self._curve_canvases: list[FigureCanvas] = []
        self._curve_gene_names: list[str] = []
        self._all_curves: dict = {}
        self._all_curves_full: dict = {}
        self._displayed_curves: dict = {}

        self._tab2_page = 0
        self._tab2_page_size = 100
        self._tab2_gene_list: list[str] = []

        self._tab2_result_df = None
        self._ylim = None
        self._show_curves_flag = True

    # ==================================================================
    #  Resize / wheel handling
    # ==================================================================

    def eventFilter(self, obj, event):
        """
        Handles resize events on the scroll viewport to trigger grid re-layout.

        Parameters
        ----------
        obj : QObject
            The object receiving the event.
        event : QEvent
            The event to filter.

        Returns
        -------
        bool
            Whether the event was handled.
        """
        # GUI: This makes the grid responsive if the scroll area is resized
        if obj is self._curve_scroll.viewport() and event.type() == QEvent.Type.Resize:
            self._resize_timer.start()
        return super().eventFilter(obj, event)

    def _on_viewport_resized(self):
        """
        Called after scroll viewport resize events, triggers grid re-layout if needed.
        """
        if not self._tab2_gene_list:
            return
        new_cols = self._calc_cols()
        if new_cols != self._last_cols:
            self._render_tab2_page()

    def _calc_cols(self) -> int:
        """
        Dynamically calculates the optimal number of columns based on available width.

        Returns
        -------
        int
            Number of columns to display in the grid, at least 1.
        """
        available_w = max(self._curve_scroll.viewport().width(), 200)
        spacing = self._curve_grid.spacing()
        margins = self._curve_grid.contentsMargins()
        h_margins = margins.left() + margins.right()
        usable_w = available_w - h_margins
        # Grid cells must be at least _MIN_CELL_PX wide
        return max(1, (usable_w + spacing) // (_MIN_CELL_PX + spacing))

    # ==================================================================
    #  Public API
    # ==================================================================

    def plot_gene_curves(
        self,
        curves: dict,
        pca_df=None,
        tab2_result_df=None,
        ylim=None,
        show_curves: bool = True,
        *,
        sync_full_curves_cache: bool = False,
    ):
        """Main entry point: display/update all gene curves in the grid.

        Parameters
        ----------
        curves : dict
            Mapping from gene name to curve rendering data.
        pca_df : pd.DataFrame, optional
            PCA projections (not always used).
        tab2_result_df : pd.DataFrame, optional
            Per-gene polynomial fitting results table (used to look up optimal degrees).
        ylim : tuple, optional
            y-axis (expression) limits.
        show_curves : bool, optional
            Whether to overlay polynomial fit curves.
        sync_full_curves_cache : bool, default: False
            If True, update the full data cache and reset to first page.
        """
        self._all_curves = curves.copy()
        self._tab2_result_df = tab2_result_df
        self._ylim = ylim
        self._show_curves_flag = show_curves
        if sync_full_curves_cache:
            self._all_curves_full = curves.copy()
            self._tab2_gene_list = list(curves.keys())
            self._tab2_page = 0
        elif not self._tab2_gene_list and curves:
            self._tab2_gene_list = list(curves.keys())
        self._render_tab2_page()

    def plot_gene_curves_filtered(self, gene_names_str: str):
        """
        Filters gene list according to a user-provided gene search string.

        Parameters
        ----------
        gene_names_str : str
            Comma-separated gene name filters, case-insensitive prefix match.
        """
        if not self._all_curves_full:
            return
        if not gene_names_str.strip():
            # Reset to show all genes when input is empty
            self._tab2_gene_list = list(self._all_curves_full.keys())
            self._all_curves = self._all_curves_full.copy()
            self._tab2_page = 0
            self._render_tab2_page()
            return
        search_keywords = [k.strip().upper() for k in gene_names_str.split(",") if k.strip()]
        if not search_keywords:
            self._tab2_gene_list = list(self._all_curves_full.keys())
            self._all_curves = self._all_curves_full.copy()
            self._tab2_page = 0
            self._render_tab2_page()
            return
        filtered_genes = []
        for key in self._all_curves_full.keys():
            key_upper = key.upper()
            for keyword in search_keywords:
                if key_upper.startswith(keyword):
                    filtered_genes.append(key)
                    break
        if not filtered_genes:
            return
        self._tab2_gene_list = filtered_genes
        self._all_curves = {g: self._all_curves_full[g] for g in filtered_genes}
        self._tab2_page = 0
        self._render_tab2_page()

    def get_figures(self) -> dict:
        """
        Retrieves matplotlib Figure objects for all currently displayed gene canvases.

        Returns
        -------
        dict
            Maps "gene_curve_{gene_name}" to the corresponding matplotlib Figure.
        """
        figs = {}
        for canvas, gene_name in zip(self._curve_canvases, self._curve_gene_names, strict=True):
            figs[f"gene_curve_{gene_name}"] = canvas.figure
        return figs

    # ==================================================================
    #  Pagination
    # ==================================================================

    def _tab2_total_pages(self) -> int:
        """
        Returns the total number of pages for the current filtered gene list.

        Returns
        -------
        int
            Number of pages (at least 1 if empty).
        """
        n = len(self._tab2_gene_list)
        if n == 0:
            return 1
        # Each page contains self._tab2_page_size genes
        return (n + self._tab2_page_size - 1) // self._tab2_page_size

    def _tab2_go_prev(self):
        """
        Go to the previous page, if available. Updates the grid.
        """
        if self._tab2_page > 0:
            self._tab2_page -= 1
            self._render_tab2_page()

    def _tab2_go_next(self):
        """
        Go to the next page, if available. Updates the grid.
        """
        if self._tab2_page < self._tab2_total_pages() - 1:
            self._tab2_page += 1
            self._render_tab2_page()

    def _update_page_nav(self):
        """
        Updates the pagination label and Prev/Next button enabled state.
        """
        total = self._tab2_total_pages()
        # GUI: Update page indicator (e.g. 'Page 1 / 3 (55 genes)')
        self._tab2_page_label.setText(
            f"Page {self._tab2_page + 1} / {total}  ({len(self._tab2_gene_list)} genes)"
        )
        self._tab2_prev_btn.setEnabled(self._tab2_page > 0)
        self._tab2_next_btn.setEnabled(self._tab2_page < total - 1)

    # ==================================================================
    #  Page rendering
    # ==================================================================

    def _render_tab2_page(self):
        """
        Renders the current page of gene kinetic curves to the grid.

        Steps:
         - Destroys/removes all current grid cell canvases.
         - Populates grid with canvases for genes on the current page.
         - Adapts to viewport size and updates layout accordingly.
         - Handles adaptive marker size/transparency based on cell count.
         - Shows polynomial fit, scatter, dropout/low-confidence, and fit stats.

        Notes
        -----
        All grid cells are recreated for each page to keep code simple.
        Matplotlib FigureCanvas is used for each gene.
        """
        # GUI: Remove/destroy old grid canvases (prev page)
        for canvas in self._curve_canvases:
            self._curve_grid.removeWidget(canvas)
            canvas.setParent(None)
            try:
                canvas.close()
            except RuntimeError:
                pass
            canvas.deleteLater()
        self._curve_canvases.clear()
        self._curve_gene_names.clear()

        if not self._all_curves or not self._tab2_gene_list:
            self._update_page_nav()
            return

        total = self._tab2_total_pages()
        # Clamp current page to valid range
        self._tab2_page = max(0, min(self._tab2_page, total - 1))
        self._update_page_nav()

        start = self._tab2_page * self._tab2_page_size
        end = min(start + self._tab2_page_size, len(self._tab2_gene_list))
        page_genes = self._tab2_gene_list[start:end]
        if not page_genes:
            return

        curves = self._all_curves
        fit_df = self._tab2_result_df
        ylim = self._ylim
        show_curves = self._show_curves_flag

        n_display = len(page_genes)
        COLS = self._calc_cols()
        self._last_cols = COLS

        # Calculate pixel cell size for grid layout (adapts to viewport)
        available_w = max(
            self._curve_scroll.viewport().width(), self._curve_scroll.width() - 4, 400
        )
        if available_w < 100:
            available_w = 1200
        spacing = self._curve_grid.spacing()
        margins = self._curve_grid.contentsMargins()
        h_margins = margins.left() + margins.right()
        # Ensure minimum cell width, accounting for grid spacing/margins
        cell_px = max(_MIN_CELL_PX, (available_w - h_margins - spacing * (COLS - 1)) // COLS)
        n_rows = (n_display + COLS - 1) // COLS

        y_label = "Expression value (Preprocessed)"

        dpi = 100
        fig_in = cell_px / dpi

        # -- Create and render each gene's plot in its cell --
        for i, gene in enumerate(page_genes):
            if gene not in curves:
                continue
            data = curves[gene]
            curve_df = data["curve"]
            sc_x = data.get("scatter_pc1")
            sc_y = data.get("scatter_expr")

            fig = Figure(figsize=(fig_in, fig_in), dpi=dpi)
            ax = fig.add_subplot(111)
            # Scatter: cell single-gene points (can show dropout/low-qual gray points)
            if sc_x is not None and sc_y is not None:
                _ms, _a = _cell_adaptive_style(len(sc_x))
                dropout_mask = data.get("dropout_mask")
                if dropout_mask is not None:
                    dropout_mask = np.asarray(dropout_mask, dtype=bool)
                    if len(dropout_mask) == len(sc_x) and np.any(dropout_mask):
                        non_dropout = ~dropout_mask
                        if np.any(non_dropout):
                            ax.plot(
                                sc_x[non_dropout],
                                sc_y[non_dropout],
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

            # Curve: d-degree polynomial fit (red)
            if show_curves:
                ax.plot(curve_df["PC1"], curve_df["expression"], color="red", lw=2)

            # Degree annotation (if available)
            selected_degree = None
            if fit_df is not None and "optimized_degree" in fit_df.columns:
                deg_row = fit_df[fit_df["gene"] == gene]
                if not deg_row.empty:
                    try:
                        selected_degree = int(deg_row.iloc[0]["optimized_degree"])
                    except (ValueError, TypeError):
                        selected_degree = None
            title = f"{gene} (degree {selected_degree})" if selected_degree is not None else gene

            ax.set_title(title, fontsize=8, color="black", fontweight="bold", loc="left", pad=12)

            # Subtitle: compact line for GUI grid only (export PNG uses full ``subtitle``)
            subtitle_text = data.get("subtitle_grid") or ""
            if not subtitle_text and data.get("r2") is not None:
                _r2 = float(data["r2"])
                subtitle_text = f"R\u00b2 (GoF) = {_r2 * 100:.1f}%"
            if subtitle_text:
                ax.text(
                    0.0,
                    1.03,
                    subtitle_text,
                    transform=ax.transAxes,
                    fontsize=5.5,
                    color="#444444",
                    va="bottom",
                    ha="left",
                    clip_on=False,
                )

            ax.set_xlabel("Maturation Trajectory (PC1)", fontsize=6)
            ax.set_ylabel(y_label, fontsize=6)
            ax.tick_params(labelsize=6)
            fig.tight_layout(pad=1.2)
            if ylim is not None:
                ax.set_ylim(ylim)

            # Wrap matplotlib Figure in a Qt Canvas for the grid cell
            canvas = FigureCanvas(fig)
            canvas.setFixedSize(cell_px, cell_px)
            canvas.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
            # Enable wheel scrolling through parent scroll area correctly
            canvas.installEventFilter(self._wheel_forwarder)
            row_idx, col_idx = divmod(i, COLS)
            self._curve_grid.addWidget(canvas, row_idx, col_idx)
            self._curve_canvases.append(canvas)
            self._curve_gene_names.append(gene)

        # Adjust the container QWidget's size for the grid
        v_margins = margins.top() + margins.bottom()
        total_w = COLS * cell_px + (COLS - 1) * spacing + h_margins
        total_h = n_rows * (cell_px + spacing) - spacing + v_margins
        self._curve_container.setFixedSize(max(total_w, available_w), total_h)
        self._displayed_curves = {g: curves[g] for g in page_genes if g in curves}
        # Scroll to top of grid after redraw
        self._curve_scroll.verticalScrollBar().setValue(0)
