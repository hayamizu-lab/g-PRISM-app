"""
Visual constants for Tab 3 (Global Dynamics Map): colors, layout parameters,
and shared palette values for the scatter plot and histogram.

The footer (3x3 class summary; Method B settings bullets) is rendered by
``Tab3FooterWidget`` outside the matplotlib Figure, so the legend/footer
fractional-figure constants live in that widget instead of here.
"""

# =====================================================================
#  Nine dynamic class definitions: colors, labels, rendering order,
#  and 3×3 grid layout
# =====================================================================

# 3×3 grid layout matching the Global Dynamics Map (top to bottom, left to right).
TAB3_LEGEND_GRID: tuple[tuple[str, str, str], ...] = (
    ("decelerated_decrease", "transient_decrease", "accelerated_increase"),
    ("linear_decrease", "weak_trend", "linear_increase"),
    ("accelerated_decrease", "transient_increase", "decelerated_increase"),
)

# Histogram stacking order: first-listed class is drawn at the bottom of each bar.
# Must match keys in TAB3_LEGEND_CLASS_HEX.
TAB3_HIST_STACK_ORDER: tuple[str, ...] = (
    "transient_increase",
    "decelerated_increase",
    "accelerated_decrease",
    "linear_increase",
    "weak_trend",
    "linear_decrease",
    "accelerated_increase",
    "decelerated_decrease",
    "transient_decrease",
)

# Hex colors for the 9 dynamic classes (legend swatches and histogram bars).
# Independent of the scatter-plot rainbow colormap.
TAB3_LEGEND_CLASS_HEX: dict[str, str] = {
    "decelerated_decrease": "#a658ec",
    "accelerated_decrease": "#16c5e4",
    "weak_trend": "#d9d9d9",
    "decelerated_increase": "#bce749",
    "accelerated_increase": "#f84f76",
    "linear_increase": "#ee9c51",
    "transient_increase": "#43ea75",
    "linear_decrease": "#5c71e7",
    "transient_decrease": "#f867e5",
}

# Human-readable labels for each dynamic class (used in legend text).
CLASS_LABELS: dict[str, str] = {
    "accelerated_increase": "Accelerated increase",
    "linear_increase": "Linear increase",
    "decelerated_increase": "Decelerated increase",
    "transient_decrease": "Transient decrease",
    "weak_trend": "Weak trend",
    "transient_increase": "Transient increase",
    "decelerated_decrease": "Decelerated decrease",
    "linear_decrease": "Linear decrease",
    "accelerated_decrease": "Accelerated decrease",
}

# =====================================================================
#  Shared layout constants for scatter plot and histogram
# =====================================================================

# Scatter plot and histogram share the same horizontal extent.
DYNAMIC_FIG_MAP_LEFT = 0.12
DYNAMIC_FIG_MAP_WIDTH = 0.84
DYNAMIC_FIG_SCATTER_BOTTOM = 0.22
DYNAMIC_FIG_SCATTER_HEIGHT = 0.70
# The footer is rendered by Tab3FooterWidget outside this Figure, so the
# bottom margin only needs to clear the histogram x-tick labels and xlabel.
DYNAMIC_FIG_HIST_BOTTOM = 0.10
DYNAMIC_FIG_HIST_HEIGHT = 0.10

# =====================================================================
#  Scatter plot rendering parameters
# =====================================================================

# Opacity; weak-trend genes use a lower alpha to appear visually dimmer.
TAB3_SCATTER_ALPHA = 0.75
TAB3_SCATTER_ALPHA_WEAK = 0.52

# ---------------------------------------------------------------------------
# Scatter plot rainbow colormap (HSV)
# ---------------------------------------------------------------------------
# Each gene's color is mapped from the angle arctan2(a, avg_rate) onto HSV hue H.
# Weak-trend genes are overdrawn with gray in plot_dynamic after this step.

# HSV saturation S: 0 = near-gray, 1 = fully saturated. Range [0.0, 1.0].
TAB3_RAINBOW_SATURATION = 0.6

# HSV value V: near 0 = dark, near 1 = bright. Range [0.0, 1.0].
TAB3_RAINBOW_VALUE = 0.9

# Hue H in matplotlib hsv_to_rgb (0=red, 1/3=green, 2/3=blue).
# Aligned so that straight downward (a < 0) maps to this hue.
TAB3_RAINBOW_HUE_AT_DOWN = 1.0 / 3.0

# Dimensionless weight applied to normalized avg_rate when computing the hue angle.
# Set equal to the axes width/height ratio (figure fractions) for pixel-independent
# color assignment — the same data always produces the same colors.
TAB3_RAINBOW_DATA_ASPECT = DYNAMIC_FIG_MAP_WIDTH / DYNAMIC_FIG_SCATTER_HEIGHT

# Axis range for the Global Dynamics Map is determined from gene data points only.
# Boundary lines and ellipses may extend beyond without triggering autoscale.
TAB3_MAP_AXIS_PAD_FRAC = 0.05

# Relative floor on the IQR/variance scale to prevent division by near-zero values.
TAB3_RAINBOW_SCALE_REL_FLOOR = 1e-6
