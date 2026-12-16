"""
Appearance constants for Tab 1 (PCA scatter plots).

Centralizes all visual parameters (sizes, colors, font sizes, spacing,
coordinates) used by :mod:`gprism.gui.widgets.plot_tab1_pca` so they can
be tuned in one place.
"""

# ======================================================================
#  Figure & Canvas
# ======================================================================

FIGURE_SIZE = (5, 5)  # matplotlib figsize (inches)
CANVAS_MIN_SIZE = (400, 400)  # QWidget minimumSize (pixels)

# ======================================================================
#  Subplot margins (fig.subplots_adjust)
#  — Fixed values so left and right plots always have identical axes
#    position/size regardless of label text differences.
# ======================================================================

SUBPLOT_LEFT = 0.15
SUBPLOT_RIGHT = 0.82
SUBPLOT_BOTTOM = 0.12
SUBPLOT_TOP = 0.92

# ======================================================================
#  Axis limits
# ======================================================================

AXIS_MARGIN_FRACTION = 0.05  # 5% margin beyond data range
AXIS_MARGIN_FALLBACK = 1.0  # fallback margin when data range is zero

# ======================================================================
#  Scatter points — adaptive style thresholds
#  Each tuple: (max_n_cells, marker_area, alpha)
#  Evaluated in order; first match wins.
# ======================================================================

ADAPTIVE_STYLE_THRESHOLDS: list[tuple[int, float, float]] = [
    (50, 40, 0.90),
    (200, 20, 0.85),
    (1000, 10, 0.80),
    (5000, 6, 0.75),
    (20000, 4, 0.70),
]
ADAPTIVE_STYLE_FALLBACK = (3, 0.65)  # (marker_area, alpha) for n_cells > 20000

# ======================================================================
#  Scatter — appearance
# ======================================================================

SCATTER_CMAP = "viridis"
SCATTER_LINEWIDTHS = 0
SCATTER_DEFAULT_COLOR = "#4E79A7"  # used when no marker expression

# ======================================================================
#  Colorbar — positioned via ax.inset_axes (axes-fraction coords)
# ======================================================================

COLORBAR_INSET_RECT = [1.03, 0.0, 0.03, 1.0]  # [x0, y0, width, height]
COLORBAR_LABEL_FONTSIZE = 8
COLORBAR_TICK_LABELSIZE = 7

# ======================================================================
#  Axis labels & title
# ======================================================================

XLABEL_FONTSIZE = 9
YLABEL_FONTSIZE = 9
TITLE_FONTSIZE = 10

# ======================================================================
#  Watermark text ("N cells / M genes")
# ======================================================================

WATERMARK_FONTSIZE = 7
WATERMARK_COLOR = "#888888"
WATERMARK_POSITION = (0.99, 0.01)  # (x, y) in figure-fraction coords
WATERMARK_HA = "right"
WATERMARK_VA = "bottom"

# ======================================================================
#  Hover annotation
# ======================================================================

ANNOT_FONTSIZE = 8
ANNOT_OFFSET = (8, 8)  # default (xoff, yoff) in points
ANNOT_BBOX = dict(boxstyle="round,pad=0.3", fc="white", ec="gray", lw=0.8)

# Hover offset logic: if data point is in the right/top 70% zone,
# flip the annotation to the opposite side to avoid clipping.
HOVER_FLIP_THRESHOLD = 0.7
HOVER_XOFF_FLIPPED = -80
HOVER_YOFF_FLIPPED = -20
