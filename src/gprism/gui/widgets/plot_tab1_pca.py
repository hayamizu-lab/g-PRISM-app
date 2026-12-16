"""
gprism.gui.widgets.plot_tab1_pca
================================

This module provides the PCA plotting widget (Tab 1) for the g-PRISM GUI,
responsible for visualizing PCA results.
- Displays up to two PCA scatter plots (side-by-side), colored by marker
  expression (immaturity and/or maturity marker).
- Provides horizontal and vertical flip buttons that affect only the plot display.
- Sample/cell IDs are shown interactively on hover for each data point.
- Adaptively scales marker size and transparency for visual clarity depending on the cell count.

This widget is intended for interactive exploration of sample position and marker distribution
on principal component space.
Widget and plot state tightly correspond to user controls for Tab 1 of the GUI.
"""

import math

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QScrollArea,
    QVBoxLayout,
    QWidget,
)

from gprism.result_appearance.constants_tab1 import (
    ADAPTIVE_STYLE_FALLBACK,
    ADAPTIVE_STYLE_THRESHOLDS,
    ANNOT_BBOX,
    ANNOT_FONTSIZE,
    ANNOT_OFFSET,
    AXIS_MARGIN_FALLBACK,
    AXIS_MARGIN_FRACTION,
    CANVAS_MIN_SIZE,
    COLORBAR_INSET_RECT,
    COLORBAR_LABEL_FONTSIZE,
    COLORBAR_TICK_LABELSIZE,
    FIGURE_SIZE,
    HOVER_FLIP_THRESHOLD,
    HOVER_XOFF_FLIPPED,
    HOVER_YOFF_FLIPPED,
    SCATTER_CMAP,
    SCATTER_DEFAULT_COLOR,
    SCATTER_LINEWIDTHS,
    SUBPLOT_BOTTOM,
    SUBPLOT_LEFT,
    SUBPLOT_RIGHT,
    SUBPLOT_TOP,
    TITLE_FONTSIZE,
    WATERMARK_COLOR,
    WATERMARK_FONTSIZE,
    WATERMARK_HA,
    WATERMARK_POSITION,
    WATERMARK_VA,
    XLABEL_FONTSIZE,
    YLABEL_FONTSIZE,
)


def _cell_adaptive_style(n_cells):
    """
    Choose point size and alpha for PCA scatter plots based on the number of cells/samples.

    Used for both Tab1 (PCA scatter) and Tab2 (gene curves) to maintain informative,
    non-overlapping plots regardless of dataset size.

    Parameters
    ----------
    n_cells : int
        Number of cells or samples to plot.

    Returns
    -------
    markersize : float
        Marker size (square root of area) for scatter points.
    alpha : float
        Transparency level for the point.

    Notes
    -----
    - As the number of cells increases, point size decreases and transparency increases,
      to prevent overplotting.
    """
    for max_n, area, alpha in ADAPTIVE_STYLE_THRESHOLDS:
        if n_cells <= max_n:
            return math.sqrt(area), alpha
    area, alpha = ADAPTIVE_STYLE_FALLBACK
    return math.sqrt(area), alpha


class PcaTab(QWidget):
    """
    Widget for Tab 1: PCA Plot with flip buttons and interactive dual canvas.

    Provides the following UI/logic:
      - Horizontal and vertical flip buttons (correspond to GUI: Tab1 control row).
      - Displays up to two PCA plots, colored by marker gene expressions.
      - Hovering over points shows the corresponding sample/cell identifier.
      - Handles adaptive canvas layout for single or dual plots.

    Notes
    -----
    - The flip buttons affect only plot appearance, not underlying directionality.
    - Canvas layout adapts between single and dual plot depending on marker data availability.
    - Figure and Canvas objects are created once in ``__init__`` and reused
      across calls to ``plot_pca()``.  Each call clears the existing figures
      and redraws onto the persistent canvases.
    - A ``_plotting`` guard flag is set during ``plot_pca()`` to prevent
      hover-event handlers from firing while figures are being rebuilt.
    - ``setUpdatesEnabled(False/True)`` is used on the canvases to suppress
      Qt-level repaints during the redraw cycle.
    """

    def __init__(self):
        super().__init__()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(4)

        # --- Flip buttons row ---
        self.flip_btn = QPushButton("\u21c4  Horizontal Flip")
        self.flip_btn.setCheckable(True)
        self.flip_btn.setEnabled(False)
        self.flip_btn.setFixedHeight(28)

        self.flip_pc2_btn = QPushButton("\u21c5  Vertical Flip")
        self.flip_pc2_btn.setCheckable(True)
        self.flip_pc2_btn.setEnabled(False)
        self.flip_pc2_btn.setFixedHeight(28)

        self.hover_checkbox = QCheckBox("Enable Hover Labels")
        self.hover_checkbox.setChecked(True)
        self.hover_checkbox.setEnabled(False)
        self.hover_checkbox.setFixedHeight(28)

        flip_row = QHBoxLayout()
        flip_row.addWidget(self.flip_btn)
        flip_row.addWidget(self.flip_pc2_btn)
        flip_row.addWidget(self.hover_checkbox)

        self.flip_note_label = QLabel(
            "(The maturation direction has already been defined. "
            "Flipping only changes the plot appearance.)"
        )
        self.flip_note_label.setStyleSheet("color: #888; font-size: 11px;")
        self.flip_note_label.setVisible(False)
        flip_row.addWidget(self.flip_note_label)
        flip_row.addStretch()
        layout.addLayout(flip_row)

        # --- Scroll area with canvas container ---
        self._pca_scroll = QScrollArea()
        self._pca_scroll.setWidgetResizable(True)
        self._pca_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self._pca_scroll.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)

        self._canvas_container = QWidget()
        self._canvas_hbox = QHBoxLayout(self._canvas_container)
        self._canvas_hbox.setContentsMargins(0, 0, 0, 0)
        self._canvas_hbox.setSpacing(8)

        self._pca_scroll.setWidget(self._canvas_container)
        layout.addWidget(self._pca_scroll, 1)

        # Permanent Canvas/Figure references
        self._pca_fig1 = Figure(figsize=FIGURE_SIZE)
        self._pca_canvas1 = FigureCanvas(self._pca_fig1)
        self._pca_canvas1.setMinimumSize(*CANVAS_MIN_SIZE)
        self._canvas_hbox.addWidget(self._pca_canvas1, 1)
        self._pca_canvas1.mpl_connect("motion_notify_event", self._on_hover_pca1)

        self._pca_fig2 = Figure(figsize=FIGURE_SIZE)
        self._pca_canvas2 = FigureCanvas(self._pca_fig2)
        self._pca_canvas2.setMinimumSize(*CANVAS_MIN_SIZE)
        self._canvas_hbox.addWidget(self._pca_canvas2, 1)
        self._pca_canvas2.mpl_connect("motion_notify_event", self._on_hover_pca2)

        # Initially hide the canvases until data is plotted
        self._pca_canvas1.setVisible(False)
        self._pca_canvas2.setVisible(False)

        # Scatter/annotation state for hover
        self._pca_scatter1 = None
        self._annot_pca1 = None
        self._pca_scatter2 = None
        self._annot_pca2 = None
        self._cell_ids = None

        # Track last hovered index to prevent redundant repaints
        self._last_hover_idx1 = None
        self._last_hover_idx2 = None

        # Guard flag: True while plot_pca() is redrawing figures
        self._plotting = False

    # ------------------------------------------------------------------
    # Main plotting entry point
    # ------------------------------------------------------------------

    def plot_pca(
        self,
        pca_df,
        *,
        pc1_contribution_rate: float,
        pc2_contribution_rate: float,
        n_cells: int,
        n_genes: int,
        immaturity_expr=None,
        maturity_expr=None,
        immaturity_name="",
        maturity_name="",
    ):
        """Draw PCA scatter plots, colored by marker gene expression.

        Shows up to two plots side-by-side:
            - Left: colored by immaturity marker (if present)
            - Right: colored by maturity marker (if both are available).
        If only one marker is available, only a single plot is shown.

        Reuses existing Figure/Canvas objects to avoid Qt threading and
        widget lifecycle issues.

        Parameters
        ----------
        pca_df : pd.DataFrame
            DataFrame with 'PC1' and 'PC2' columns, indexed by cell ID.
        pc1_contribution_rate : float
            Fraction of total variance explained by PC1 (0–1).
        pc2_contribution_rate : float
            Fraction of total variance explained by PC2 (0–1).
        n_cells : int
            Number of cells/samples after preprocessing.
        n_genes : int
            Number of genes after preprocessing.
        immaturity_expr, maturity_expr : array-like or None
            Marker gene expression values for coloring.
        immaturity_name, maturity_name : str
            Display names of the marker genes.
        """
        self._plotting = True
        try:
            self._do_plot_pca(
                pca_df,
                pc1_contribution_rate=pc1_contribution_rate,
                pc2_contribution_rate=pc2_contribution_rate,
                n_cells=n_cells,
                n_genes=n_genes,
                immaturity_expr=immaturity_expr,
                maturity_expr=maturity_expr,
                immaturity_name=immaturity_name,
                maturity_name=maturity_name,
            )
        finally:
            self._plotting = False

    def _do_plot_pca(
        self,
        pca_df,
        *,
        pc1_contribution_rate: float,
        pc2_contribution_rate: float,
        n_cells: int,
        n_genes: int,
        immaturity_expr,
        maturity_expr,
        immaturity_name,
        maturity_name,
    ):
        """Internal implementation of ``plot_pca``, called under ``_plotting`` guard."""
        # Suppress Qt-level repaints while we redraw figures
        self._pca_canvas1.setUpdatesEnabled(False)
        self._pca_canvas2.setUpdatesEnabled(False)

        # --- Clear old state ---
        self._pca_scatter1 = None
        self._pca_scatter2 = None
        self._annot_pca1 = None
        self._annot_pca2 = None
        self._last_hover_idx1 = None
        self._last_hover_idx2 = None

        self._pca_fig1.clear()
        self._pca_fig2.clear()

        # --- Prepare data ---
        self._cell_ids = list(pca_df.index.astype(str))
        n_cells = len(pca_df)
        _pt_ms, _pt_alpha = _cell_adaptive_style(n_cells)
        _pt_size = _pt_ms**2

        var1 = f"{pc1_contribution_rate * 100:.1f}"
        var2 = f"{pc2_contribution_rate * 100:.1f}"
        xlabel = f"The 1st principal component axis (PC1) [{var1}% variance explained]"
        ylabel = f"The 2nd principal component axis (PC2) [{var2}% variance explained]"

        has_imm = immaturity_expr is not None and len(immaturity_expr) == n_cells
        has_mat = maturity_expr is not None and len(maturity_expr) == n_cells
        show_two = has_imm and has_mat

        # Calculate common axis limits to ensure both plots have identical scale
        pc1_min, pc1_max = pca_df["PC1"].min(), pca_df["PC1"].max()
        pc2_min, pc2_max = pca_df["PC2"].min(), pca_df["PC2"].max()

        # Add 5% margin
        pc1_margin = (pc1_max - pc1_min) * AXIS_MARGIN_FRACTION
        pc2_margin = (pc2_max - pc2_min) * AXIS_MARGIN_FRACTION

        # If the data is completely flat (e.g. all zeros), provide a default margin
        if pc1_margin == 0:
            pc1_margin = AXIS_MARGIN_FALLBACK
        if pc2_margin == 0:
            pc2_margin = AXIS_MARGIN_FALLBACK

        common_xlim = (pc1_min - pc1_margin, pc1_max + pc1_margin)
        common_ylim = (pc2_min - pc2_margin, pc2_max + pc2_margin)

        import matplotlib.colors as mcolors

        def _make_plot(fig, vals, marker_name, title_prefix):
            """Plot onto an existing Figure."""
            ax = fig.add_subplot(111)
            if vals is not None:
                vmin, vmax = float(vals.min()), float(vals.max())
                norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
                sc = ax.scatter(
                    pca_df["PC1"],
                    pca_df["PC2"],
                    c=vals,
                    cmap=SCATTER_CMAP,
                    norm=norm,
                    s=_pt_size,
                    alpha=_pt_alpha,
                    linewidths=SCATTER_LINEWIDTHS,
                )
                cax = ax.inset_axes(COLORBAR_INSET_RECT)
                cbar = fig.colorbar(sc, cax=cax)
                cbar.set_label(marker_name, fontsize=COLORBAR_LABEL_FONTSIZE)
                cbar.ax.tick_params(labelsize=COLORBAR_TICK_LABELSIZE)
            else:
                sc = ax.scatter(
                    pca_df["PC1"],
                    pca_df["PC2"],
                    s=_pt_size,
                    alpha=_pt_alpha,
                    color=SCATTER_DEFAULT_COLOR,
                    linewidths=SCATTER_LINEWIDTHS,
                )
            ax.set_xlabel(xlabel, fontsize=XLABEL_FONTSIZE)
            ax.set_ylabel(ylabel, fontsize=YLABEL_FONTSIZE)
            title = f"{title_prefix}{marker_name}" if marker_name else "PCA"
            ax.set_title(title, fontsize=TITLE_FONTSIZE)

            # Apply common axis limits and aspect ratio
            ax.set_xlim(common_xlim)
            ax.set_ylim(common_ylim)
            ax.set_aspect("equal", adjustable="box")

            fig.text(
                *WATERMARK_POSITION,
                f"{n_cells} cells / {n_genes} genes",
                fontsize=WATERMARK_FONTSIZE,
                color=WATERMARK_COLOR,
                ha=WATERMARK_HA,
                va=WATERMARK_VA,
            )
            annot = ax.annotate(
                "",
                xy=(0, 0),
                xytext=ANNOT_OFFSET,
                textcoords="offset points",
                bbox=ANNOT_BBOX,
                fontsize=ANNOT_FONTSIZE,
                visible=False,
                zorder=10,
            )
            fig.subplots_adjust(
                left=SUBPLOT_LEFT,
                right=SUBPLOT_RIGHT,
                bottom=SUBPLOT_BOTTOM,
                top=SUBPLOT_TOP,
            )

            return sc, annot

        # --- Create plot 1 ---
        if has_imm:
            self._pca_scatter1, self._annot_pca1 = _make_plot(
                self._pca_fig1, immaturity_expr.astype(float), immaturity_name, "Immaturity: "
            )
        elif has_mat:
            self._pca_scatter1, self._annot_pca1 = _make_plot(
                self._pca_fig1, maturity_expr.astype(float), maturity_name, "Maturity: "
            )
        else:
            self._pca_scatter1, self._annot_pca1 = _make_plot(self._pca_fig1, None, "", "")

        # --- Create plot 2 (only if both markers present) ---
        if show_two:
            self._pca_scatter2, self._annot_pca2 = _make_plot(
                self._pca_fig2, maturity_expr.astype(float), maturity_name, "Maturity: "
            )

        # Re-enable Qt updates and make canvases visible in one batch
        self._pca_canvas1.setUpdatesEnabled(True)
        self._pca_canvas2.setUpdatesEnabled(True)
        self._pca_canvas1.setVisible(True)
        self._pca_canvas2.setVisible(show_two)

        # Draw the updated canvases
        self._pca_canvas1.draw_idle()
        if show_two:
            self._pca_canvas2.draw_idle()

    # ------------------------------------------------------------------
    # Figure access for export
    # ------------------------------------------------------------------

    def get_figures(self) -> dict:
        """
        Return references to the underlying matplotlib Figure objects used by the PCA canvases.
        """
        figs = {}
        if self._pca_fig1 is not None:
            figs["pca_plot"] = self._pca_fig1
        if self._pca_fig2 is not None:
            figs["pca_plot_2"] = self._pca_fig2
        return figs

    # ------------------------------------------------------------------
    # Hover handling
    # ------------------------------------------------------------------

    def _hover_pca(self, event, scatter, annot, canvas, state_attr):
        """Handle mouse hover event for a PCA scatter plot."""
        if self._plotting:
            return
        if not self.hover_checkbox.isChecked():
            return
        if scatter is None or annot is None:
            return
        if scatter.axes is None:
            return
        fig = canvas.figure

        # If mouse is outside the axes
        if not fig.axes or event.inaxes != fig.axes[0]:
            if annot.get_visible():
                annot.set_visible(False)
                setattr(self, state_attr, None)
                canvas.draw_idle()
            return

        cont, ind = scatter.contains(event)
        if cont:
            idx = ind["ind"][0]
            # Only update and redraw if we moved to a different point
            if getattr(self, state_attr) != idx:
                x, y = scatter.get_offsets()[idx]
                cell_id = self._cell_ids[idx] if self._cell_ids else str(idx)
                annot.xy = (x, y)
                annot.set_text(f"cell: {cell_id}")
                ax = scatter.axes
                xlim = ax.get_xlim()
                ylim_ax = ax.get_ylim()
                x_ratio = (x - xlim[0]) / (xlim[1] - xlim[0])
                y_ratio = (y - ylim_ax[0]) / (ylim_ax[1] - ylim_ax[0])
                xoff = HOVER_XOFF_FLIPPED if x_ratio > HOVER_FLIP_THRESHOLD else ANNOT_OFFSET[0]
                yoff = HOVER_YOFF_FLIPPED if y_ratio > HOVER_FLIP_THRESHOLD else ANNOT_OFFSET[1]
                annot.set_position((xoff, yoff))
                annot.set_visible(True)
                setattr(self, state_attr, idx)
                canvas.draw_idle()
        else:
            # Mouse is in axes but not over any point
            if annot.get_visible():
                annot.set_visible(False)
                setattr(self, state_attr, None)
                canvas.draw_idle()

    def _on_hover_pca1(self, event):
        """Event handler: hover annotation for the first PCA plot."""
        self._hover_pca(
            event, self._pca_scatter1, self._annot_pca1, self._pca_canvas1, "_last_hover_idx1"
        )

    def _on_hover_pca2(self, event):
        """Event handler: hover annotation for the second PCA plot."""
        self._hover_pca(
            event, self._pca_scatter2, self._annot_pca2, self._pca_canvas2, "_last_hover_idx2"
        )
