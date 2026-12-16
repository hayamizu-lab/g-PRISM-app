"""
gprism.gui.widgets.plot_tab3_dynamics
======================================

``DynamicsTab`` widget for Tab 3 (Global Dynamics Map).

Displays:
- A 2D scatter plot of average rate of change (avg_rate) vs. acceleration
  (a_j), colored by a continuous HSV hue wheel.
- A stacked histogram of avg_rate, colored by ``dynamic_class`` (9-class
  palette from ``TAB3_LEGEND_CLASS_HEX``).
- A settings bullets + 3x3 class summary footer, rendered as a Qt widget below
  the matplotlib canvas so its size and spacing are independent of the Figure
  pixel size.
- Interactive gene label highlighting and hover tooltips.

Color/layout constants: ``gprism.result_appearance.constants_tab3``.
Histogram drawing: ``plot_tab3_histogram``.
Footer widget: ``plot_tab3_footer``.
"""

import matplotlib.colors as mcolors
import matplotlib.patheffects as pe
import numpy as np
from matplotlib.axes import Axes
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
from PySide6.QtWidgets import QVBoxLayout, QWidget

from gprism.core.tab3.circle_size import compute_sizes as _compute_sizes_core
from gprism.gui.widgets.plot_tab3_footer import Tab3FooterWidget
from gprism.gui.widgets.plot_tab3_histogram import draw_histogram
from gprism.result_appearance.constants_tab3 import (
    CLASS_LABELS,
    DYNAMIC_FIG_HIST_BOTTOM,
    DYNAMIC_FIG_HIST_HEIGHT,
    DYNAMIC_FIG_MAP_LEFT,
    DYNAMIC_FIG_MAP_WIDTH,
    DYNAMIC_FIG_SCATTER_BOTTOM,
    DYNAMIC_FIG_SCATTER_HEIGHT,
    TAB3_LEGEND_CLASS_HEX,
    TAB3_MAP_AXIS_PAD_FRAC,
    TAB3_RAINBOW_DATA_ASPECT,
    TAB3_RAINBOW_HUE_AT_DOWN,
    TAB3_RAINBOW_SATURATION,
    TAB3_RAINBOW_SCALE_REL_FLOOR,
    TAB3_RAINBOW_VALUE,
    TAB3_SCATTER_ALPHA,
    TAB3_SCATTER_ALPHA_WEAK,
)

# Minimum height (px) for the matplotlib canvas so the scatter plot does not
# collapse when the user shrinks the window vertically.
_DYNAMIC_CANVAS_MIN_HEIGHT_PX = 300

# =====================================================================
#  Helpers for the scatter plot: color and axis scaling
# =====================================================================


def _freeze_tab3_map_axes_to_gene_data(
    ax: Axes,
    avg_rate: np.ndarray,
    acceleration: np.ndarray,
    *,
    pad_frac: float = TAB3_MAP_AXIS_PAD_FRAC,
) -> None:
    """Set x/y axes range from avg_rate and acceleration min/max
    (plus padding).

    Autoscale is turned off so later drawing (labels, boundary lines)
    does not stretch the axes.
    """
    x_lo = float(np.nanmin(avg_rate))
    x_hi = float(np.nanmax(avg_rate))
    a_lo = float(np.nanmin(acceleration))
    a_hi = float(np.nanmax(acceleration))

    x_span = x_hi - x_lo
    # EDGE: zero avg_rate span -> pad x-axis so set_xlim is valid
    if x_span <= 0.0:
        eps = max(abs(x_lo) * 1e-9, 1e-12)
        x_lo -= eps
        x_hi += eps
        x_span = x_hi - x_lo

    a_span = a_hi - a_lo
    # EDGE: zero acceleration span -> pad y-axis so set_ylim is valid
    if a_span <= 0.0:
        eps = max(abs(a_lo) * 1e-9, 1e-12)
        a_lo -= eps
        a_hi += eps
        a_span = a_hi - a_lo

    ax.set_xlim(x_lo - pad_frac * x_span, x_hi + pad_frac * x_span)
    ax.set_ylim(a_lo - pad_frac * a_span, a_hi + pad_frac * a_span)
    ax.set_autoscale_on(False)


def _tab3_rainbow_axis_scale(values: np.ndarray) -> float:
    """Return a positive per-axis divisor for rainbow hues,
    based primarily on the interquartile range (Q3 − Q1) of
    all avg_rate values or all accelerations; ``_assign_colors``
    divides each coordinate by this divisor before arctan2.
    This scaling is performed because |a| is typically much
    smaller than |avg_rate|.

    EDGE: when IQR is zero, it uses standard deviation; if that is
    also zero, max absolute value. The result is never below
    ``TAB3_RAINBOW_SCALE_REL_FLOOR`` times the median absolute value, nor
    below a small fixed floor, so division stays safe when spread is tiny.

    Parameters
    ----------
    values : ndarray
        One-dimensional avg_rate or acceleration (a_j)

    Returns
    -------
    float
        Always positive. Returns 1.0 when no finite values remain.
    """
    v = np.asarray(values, dtype=np.float64).ravel()
    v = v[np.isfinite(v)]
    # EDGE: no finite values -> return 1.0 (safe divisor for arctan2)
    if v.size == 0:
        return 1.0

    q1, q3 = np.percentile(v, [25.0, 75.0])
    iqr = float(q3 - q1)
    std = float(np.std(v))
    max_abs = float(np.max(np.abs(v)))
    med_abs = float(np.median(np.abs(v)))

    # EDGE: IQR zero -> try std, then max |value|, else 0 before flooring below
    if iqr > 0.0:
        raw = iqr
    elif std > 0.0:
        raw = std
    elif max_abs > 0.0:
        raw = max_abs
    else:
        raw = 0.0

    tiny = float(np.finfo(np.float64).tiny)
    rel_floor = max(tiny, float(TAB3_RAINBOW_SCALE_REL_FLOOR) * max(med_abs, 0.0))
    # EDGE: tiny spread -> enforce minimum scale (avoids division by zero)
    abs_floor = max(tiny, 1e-12)
    return max(raw, rel_floor, abs_floor)


def _assign_colors(avg_rate: np.ndarray, a: np.ndarray) -> np.ndarray:
    """Assign rainbow (HSV) RGB colors from each (avg_rate, a) coordinate.

    Hue is ``arctan2(y_norm, x_norm)`` mapped into Matplotlib HSV. Each axis
    is divided by a scale from ``_tab3_rainbow_axis_scale`` (IQR-first).
    avg_rate is also multiplied by ``TAB3_RAINBOW_DATA_ASPECT``. The same
    input arrays always yield the same RGB, independent of window size in
    pixels.

    Hue cycles clockwise on the plane. ``TAB3_RAINBOW_HUE_AT_DOWN`` sets the
    hue at the bottom (negative acceleration); default 1/3 is green.
    Saturation and value are uniform (``TAB3_RAINBOW_SATURATION``,
    ``TAB3_RAINBOW_VALUE``).

    Gray masking for weak-trend genes is applied later in ``plot_dynamic``.

    Parameters
    ----------
    avg_rate : ndarray of shape (n_genes,)
        Average rate of change, horizontal axis.
    a : ndarray of shape (n_genes,)
        Acceleration (a_j), vertical axis.

    Returns
    -------
    rgb : ndarray of shape (n_genes, 3), float64 in [0, 1].
    """
    scale_x = _tab3_rainbow_axis_scale(avg_rate)
    scale_a = _tab3_rainbow_axis_scale(a)
    x_norm = (avg_rate / scale_x) * float(TAB3_RAINBOW_DATA_ASPECT)
    y_norm = a / scale_a
    angles = np.arctan2(y_norm, x_norm)
    phi = np.mod(angles + np.pi, 2.0 * np.pi)
    h = np.mod(
        float(TAB3_RAINBOW_HUE_AT_DOWN) - (phi / (2.0 * np.pi) - 0.25),
        1.0,
    )
    n = int(avg_rate.shape[0])
    hsv = np.empty((n, 3), dtype=np.float64)
    hsv[:, 0] = h
    hsv[:, 1] = float(TAB3_RAINBOW_SATURATION)
    hsv[:, 2] = float(TAB3_RAINBOW_VALUE)
    rgb = mcolors.hsv_to_rgb(hsv)
    return np.clip(rgb, 0.0, 1.0).astype(np.float64)  # type: ignore[no-any-return]


class DynamicsTab(QWidget):
    """
    A QWidget for visualizing the global dynamics map (scatter + histogram + legend).

    This widget is for Tab3 ("Dynamics of All Genes") in the GUI.

    Attributes
    ----------
    dynamic_fig : matplotlib.figure.Figure
        The main Matplotlib Figure for the scatter/legend/histogram.
    dynamic_canvas : FigureCanvas
        Matplotlib FigureCanvas for embedding plots in Qt widget.
    _dynamic_df : pandas.DataFrame or None
        DataFrame for main gene dynamics summary (expects 'gene', 'avg_rate', 'a', ... columns).
    _annot_dynamic : Annotation object or None
        Annotation for scatter plot hover.
    _all_scatter : PathCollection
        The scatter plot object for all genes.
    _order : ndarray
        Ordering indices for plotting.
    _avg_rate_all : ndarray
        Cached avg_rate values (ordered).
    _a_all : ndarray
        Cached a values (ordered).
    _hist_bins, _hist_bin_centers, _hist_counts : histogram data (see plot_dynamic)
    _ax_hist : The histogram axes.
    _annot_hist : Annotation for histogram bars.
    """

    def __init__(self):
        """
        Initialize the DynamicsTab widget.

        This sets up the layout, the matplotlib canvas, and internal state.
        Connects mouse events for hover tooltips.

        GUI binding:
            - The widget is to be placed inside a tab in the main Qt GUI.
            - Plot drawing and updates handled by calling plot_dynamic().
        """
        super().__init__()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)

        self.dynamic_fig = Figure(figsize=(9, 6))
        self.dynamic_canvas = FigureCanvas(self.dynamic_fig)
        # Keep a sane minimum so the scatter does not collapse when the user
        # shrinks the window vertically; the Qt footer below has its own
        # fixed-size hint and never overlaps the canvas.
        self.dynamic_canvas.setMinimumHeight(_DYNAMIC_CANVAS_MIN_HEIGHT_PX)
        layout.addWidget(self.dynamic_canvas, stretch=1)

        # Qt-native footer: settings bullets + 3x3 class summary.
        self.footer_widget = Tab3FooterWidget(self)
        layout.addWidget(self.footer_widget, stretch=0)

        # ------- Internal state tracking -------
        self._dynamic_df = None
        self._annot_dynamic = None
        self._all_scatter = None
        self._order = None
        self._avg_rate_all = None
        self._a_all = None

        self._hist_bins = None
        self._hist_bin_centers = None
        self._hist_counts = None
        self._ax_hist = None
        self._annot_hist = None

        # Connect Matplotlib mouse-hover events for tooltips
        self.dynamic_canvas.mpl_connect("motion_notify_event", self._on_hover_dynamic)
        self.dynamic_canvas.mpl_connect("motion_notify_event", self._on_hover_hist)

    # ==================================================================
    #  Public API
    # ==================================================================

    def plot_dynamic(
        self,
        dynamic_df,
        highlight_genes=None,
        expr_range_top_pct=5.0,
        lower_pct=0,
        upper_pct=100,
        method_b_params=None,
        method_b_footer_bullets=None,
    ):
        """
        Draw the dynamics map (scatter, stacked avg_rate histogram, and legend) for all genes.

        Parameters
        ----------
        dynamic_df : pandas.DataFrame
            Table of genes with summary statistics. Must include columns:
                'gene' (str), 'avg_rate' (float), 'a' (float), and 'dynamic_class' (str).
        highlight_genes : list of str or None
            List of gene names to highlight and label in the scatter plot.
        expr_range_top_pct : float
            Top percentile for which genes to size up in scatter plot.
        lower_pct, upper_pct : int
            Percentile bounds for the circle-size range calculation.
        method_b_params : dict
            ``{'iqr_avg_rate', 'iqr_a', 'd_threshold', 'r_transient', 'r_linear'}``.
        method_b_footer_bullets : list of str
            Footer left-column settings text.

        Returns
        -------
        None
        """
        # GUARD: missing Method B parameters or footer lines -> raise explicit error
        if method_b_params is None or method_b_footer_bullets is None:
            raise ValueError("method_b_params and method_b_footer_bullets are required.")

        self._dynamic_df = dynamic_df
        self.dynamic_fig.clear()

        # --------- MAKE MAIN AXES (scatter) + histogram ---------
        scatter_bottom = DYNAMIC_FIG_SCATTER_BOTTOM
        scatter_height = DYNAMIC_FIG_SCATTER_HEIGHT

        ax = self.dynamic_fig.add_axes(
            (DYNAMIC_FIG_MAP_LEFT, scatter_bottom, DYNAMIC_FIG_MAP_WIDTH, scatter_height)
        )

        ax_hist = self.dynamic_fig.add_axes(
            (
                DYNAMIC_FIG_MAP_LEFT,
                DYNAMIC_FIG_HIST_BOTTOM,
                DYNAMIC_FIG_MAP_WIDTH,
                DYNAMIC_FIG_HIST_HEIGHT,
            ),
            sharex=ax,
        )

        avg_rate = dynamic_df["avg_rate"].to_numpy(dtype=float)
        a = dynamic_df["a"].to_numpy(dtype=float)
        genes = dynamic_df["gene"].to_numpy()
        self._avg_rate_all = avg_rate
        self._a_all = a

        # --- Compute weak-trend mask for gray coloring ---
        colors = _assign_colors(avg_rate, a)
        c_gray = np.array(
            mcolors.to_rgb(TAB3_LEGEND_CLASS_HEX["weak_trend"]),
            dtype=np.float64,
        )
        colors = colors.copy()

        iqr_avg_rate_mb = method_b_params["iqr_avg_rate"]
        iqr_a_mb = method_b_params["iqr_a"]
        d_thr_mb = method_b_params["d_threshold"]
        d_scaled_local = np.sqrt((avg_rate / iqr_avg_rate_mb) ** 2 + (a / iqr_a_mb) ** 2)
        weak_mask = d_scaled_local <= d_thr_mb

        colors[weak_mask] = c_gray

        n_pts = int(avg_rate.shape[0])
        scatter_alpha = np.full(n_pts, TAB3_SCATTER_ALPHA, dtype=np.float64)
        scatter_alpha[weak_mask] = TAB3_SCATTER_ALPHA_WEAK

        sizes = _compute_sizes_core(
            dynamic_df,
            expr_range_top_pct,
            lower_pct=lower_pct,
            upper_pct=upper_pct,
        )
        order = np.argsort(sizes)
        self._order = order
        s_param = sizes[order].astype(np.float64)

        self._all_scatter = ax.scatter(
            avg_rate[order],
            a[order],
            c=colors[order],
            s=s_param,
            alpha=scatter_alpha[order],
            linewidths=0,
            zorder=2,
            rasterized=False,
        )

        self._avg_rate_all = avg_rate[order]
        self._a_all = a[order]

        _freeze_tab3_map_axes_to_gene_data(ax, avg_rate, a)

        # --- Draw Method B radial boundary lines ---
        self._draw_method_b_boundaries(ax, avg_rate, a, method_b_params)

        # --- Highlight and label specified genes ---
        highlight_upper = {g.upper() for g in (highlight_genes or [])}

        if highlight_upper:
            h_avg_rate, h_a, h_s, h_genes = [], [], [], []
            for i, gene in enumerate(genes):
                if gene.upper() not in highlight_upper:
                    continue
                h_avg_rate.append(avg_rate[i])
                h_a.append(a[i])
                h_s.append(float(sizes[i]))
                h_genes.append(gene)
            if h_avg_rate:
                ax.scatter(
                    h_avg_rate,
                    h_a,
                    s=h_s,
                    facecolors="none",
                    edgecolors="black",
                    linewidths=0.8,
                    zorder=6,
                )
                try:
                    from adjustText import adjust_text

                    texts = [
                        ax.text(
                            gx,
                            gy,
                            gene,
                            fontsize=8,
                            color="black",
                            fontweight="normal",
                            zorder=7,
                            path_effects=[pe.withStroke(linewidth=2.5, foreground="white")],
                        )
                        for gx, gy, gene in zip(h_avg_rate, h_a, h_genes, strict=True)
                    ]
                    adjust_text(
                        texts,
                        ax=ax,
                        x=[gx for gx in h_avg_rate],
                        y=[gy for gy in h_a],
                        arrowprops=dict(
                            arrowstyle="-",
                            color="gray",
                            lw=0.5,
                            shrinkA=2,
                            shrinkB=2,
                        ),
                        expand=(2.0, 2.5),
                        force_text=(0.3, 0.5),
                        force_points=(0.3, 0.5),
                        iterations=500,
                        precision=0.05,
                        lim=500,
                    )
                except ImportError:
                    for gx, gy, gene in zip(h_avg_rate, h_a, h_genes, strict=True):
                        ax.annotate(
                            gene,
                            (gx, gy),
                            fontsize=8,
                            color="black",
                            fontweight="normal",
                            xytext=(5, 5),
                            textcoords="offset points",
                            zorder=7,
                            path_effects=[pe.withStroke(linewidth=2.5, foreground="white")],
                        )

        # acceleration=0 / avg_rate=0 reference lines
        ax.axhline(0, color="darkgray", lw=0.4, ls="-", zorder=0)
        ax.axvline(0, color="darkgray", lw=0.4, ls="-", zorder=0)
        ax.set_ylabel("Acceleration (coefficient of the quadratic term)", fontsize=9)
        ax.set_title("g-PRISM Global Dynamics Map", fontsize=10, pad=8)

        # --- Stacked histogram below scatter (colored by dynamic_class) ---
        ax.tick_params(labelbottom=False)
        dyn_cls = dynamic_df["dynamic_class"].to_numpy()
        bins, bin_centers, hist_counts = draw_histogram(
            ax_hist,
            avg_rate,
            dyn_cls,
        )
        self._hist_bins = bins
        self._hist_bin_centers = bin_centers
        self._hist_counts = hist_counts

        # --- Per-class gene counts shown in the 3x3 footer summary ---
        class_counts: dict[str, int] | None = None
        if "dynamic_class" in dynamic_df.columns:
            class_counts = {
                cls_key: int((dynamic_df["dynamic_class"] == cls_key).sum())
                for cls_key in CLASS_LABELS
            }

        n_total = int(len(dynamic_df))
        counts_for_footer: dict[str, int] = class_counts or {key: 0 for key in CLASS_LABELS}
        self.footer_widget.show_method_b(
            bullet_lines=method_b_footer_bullets,
            class_counts=counts_for_footer,
            n_total=n_total,
        )

        # Prepare annotation (tooltip) objects for hover
        self._annot_dynamic = ax.annotate(
            "",
            xy=(0, 0),
            xytext=(8, 8),
            textcoords="offset points",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="gray", lw=0.8),
            fontsize=8,
            visible=False,
            zorder=10,
        )

        self._ax_hist = ax_hist
        self._annot_hist = None
        if ax_hist is not None:
            self._annot_hist = ax_hist.annotate(
                "",
                xy=(0, 0),
                xytext=(8, 8),
                textcoords="offset points",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="gray", lw=0.8),
                fontsize=7,
                visible=False,
                zorder=10,
            )

        self.dynamic_canvas.draw_idle()

    # ==================================================================
    #  Method B boundary drawing helpers
    # ==================================================================

    def _draw_method_b_boundaries(self, ax, avg_rate, a, mb):
        """Method B: draw radial R-threshold lines only (no Weak Trend ellipse)."""
        r_transient = mb["r_transient"]
        r_linear = mb["r_linear"]

        xlim = (float(np.min(avg_rate)) * 1.1, float(np.max(avg_rate)) * 1.1)
        x_line = np.array([xlim[0], xlim[1]])

        for r_val, ls in [(r_transient, "-"), (r_linear, "-")]:
            if r_val > 0:
                ax.plot(
                    x_line,
                    r_val * x_line,
                    color="gray",
                    lw=0.5,
                    ls=ls,
                    zorder=3,
                    clip_on=True,
                )
                ax.plot(
                    x_line,
                    -r_val * x_line,
                    color="gray",
                    lw=0.5,
                    ls=ls,
                    zorder=3,
                    clip_on=True,
                )

    def get_figures(self) -> dict:
        """
        Return references to all Matplotlib Figures managed by this widget.

        Returns
        -------
        figs : dict
            Dictionary containing the key "dynamic_class" (scatter/histogram).

        """
        return {"dynamic_class": self.dynamic_fig}

    # ==================================================================
    #  Hover handlers
    # ==================================================================

    def _on_hover_dynamic(self, event):
        """
        Handle mouse hover on the main scatter plot, and display gene info tooltip.

        Parameters
        ----------
        event : MouseEvent
            Matplotlib event describing the mouse position and axes.

        Returns
        -------
        None

        Notes
        -----
        Triggered on "motion_notify_event". Only annotated if hovering
        over a scatter dot ("contains" event is true).
        """
        if self._all_scatter is None or self._annot_dynamic is None:
            return
        if event.inaxes is not self._all_scatter.axes:
            self._annot_dynamic.set_visible(False)
            self.dynamic_canvas.draw_idle()
            return
        cont, ind = self._all_scatter.contains(event)
        if cont:
            scatter_idx = ind["ind"][0]
            orig_idx = self._order[scatter_idx]
            row = self._dynamic_df.iloc[orig_idx]
            x = self._avg_rate_all[scatter_idx]
            y = self._a_all[scatter_idx]
            self._annot_dynamic.xy = (x, y)
            has_r = "shape_ratio_R" in row.index
            r_val = row.get("shape_ratio_R", float("nan")) if has_r else float("nan")
            r_str = f"{r_val:.4g}" if has_r and not np.isnan(r_val) else "N/A"
            has_d = "iqr_scaled_distance" in row.index
            d_str = f"{row['iqr_scaled_distance']:.4g}" if has_d else "N/A"
            cls_str = row.get("dynamic_class", "")
            self._annot_dynamic.set_text(
                f"{row['gene']}\n"
                f"Average rate of change: {row['avg_rate']:.5f}\n"
                f"Acceleration: {row['a']:.2e}\n"
                f"R: {r_str}\n"
                f"d_scaled: {d_str}\n"
                f"Class: {cls_str}"
            )
            ax = self._all_scatter.axes
            xlim = ax.get_xlim()
            ylim_ax = ax.get_ylim()
            x_ratio = (x - xlim[0]) / (xlim[1] - xlim[0])
            y_ratio = (y - ylim_ax[0]) / (ylim_ax[1] - ylim_ax[0])
            xoff = -90 if x_ratio > 0.7 else 10
            yoff = -40 if y_ratio > 0.7 else 10
            self._annot_dynamic.set_position((xoff, yoff))
            self._annot_dynamic.set_visible(True)
        else:
            self._annot_dynamic.set_visible(False)
        self.dynamic_canvas.draw_idle()

    def _on_hover_hist(self, event):
        """
        Handle mouse hover over the histogram; display bin counts per region.

        Parameters
        ----------
        event : MouseEvent
            Matplotlib event describing the mouse position and axes.

        Returns
        -------
        None

        Notes
        -----
        Triggered on "motion_notify_event". Shows region-wise count details for the hovered bin.
        """
        if self._hist_bins is None or self._ax_hist is None or self._annot_hist is None:
            return
        if event.inaxes is not self._ax_hist:
            if self._annot_hist.get_visible():
                self._annot_hist.set_visible(False)
                self.dynamic_canvas.draw_idle()
            return
        x = event.xdata
        if x is None:
            return
        bins = self._hist_bins
        idx = np.searchsorted(bins, x, side="right") - 1
        idx = np.clip(idx, 0, len(self._hist_bin_centers) - 1)
        cx = self._hist_bin_centers[idx]
        lines = []
        total = 0
        for label, arr in self._hist_counts.items():
            n = int(arr[idx])
            total += n
            if n > 0:
                lines.append(f"{label}: {n:,}")
        lines.append(f"Total: {total:,}")
        self._annot_hist.xy = (cx, event.ydata or 1)
        self._annot_hist.set_text("\n".join(lines))
        self._annot_hist.set_visible(True)
        self.dynamic_canvas.draw_idle()
