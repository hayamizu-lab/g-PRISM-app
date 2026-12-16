"""
Tab3 stacked histogram drawing.

Draws the avg_rate stacked histogram below the scatter plot. The 3x3 class
legend / Method B settings footer is rendered by ``Tab3FooterWidget`` outside
the matplotlib Figure, so the footer is not part of this module.
"""

import numpy as np
from matplotlib.axes import Axes

from gprism.result_appearance.constants_tab3 import (
    CLASS_LABELS,
    TAB3_HIST_STACK_ORDER,
    TAB3_LEGEND_CLASS_HEX,
)


def draw_histogram(
    ax_hist: Axes,
    avg_rate: np.ndarray,
    dynamic_classes: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    """Average rate of change histogram: each bin counts genes per ``dynamic_class``.

    Parameters
    ----------
    ax_hist : Axes
        Axes to draw the histogram on.
    avg_rate : ndarray
        Array of average rate of change.
    dynamic_classes : ndarray
        The ``dynamic_class`` labels for each gene.

    Returns
    -------
    bins : ndarray
        Bin edges of the histogram.
    bin_centers : ndarray
        Center values of each bin.
    hist_counts : dict[str, ndarray]
        Dictionary of class labels to counts in each bin (for hover pop-up tooltip).
    """
    bins = np.histogram_bin_edges(avg_rate, bins="auto")
    bin_centers = (bins[:-1] + bins[1:]) / 2
    bin_w = (bins[1] - bins[0]) * 0.9
    n_bins = len(bin_centers)

    # Count of each class's genes in each bin (9 classes × n_bins)
    class_counts: dict[str, np.ndarray] = {cls: np.zeros(n_bins) for cls in TAB3_HIST_STACK_ORDER}
    for j, (b0, b1) in enumerate(zip(bins[:-1], bins[1:], strict=True)):
        mask = (
            (avg_rate >= b0) & (avg_rate <= b1)
            if j == n_bins - 1
            else (avg_rate >= b0) & (avg_rate < b1)
        )
        for cls in TAB3_HIST_STACK_ORDER:
            class_counts[cls][j] = np.sum(mask & (dynamic_classes == cls))

    totals = sum(
        class_counts.values(),
        start=np.zeros(n_bins, dtype=np.float64),
    )
    log_totals = np.log10(np.maximum(totals, 1))

    bottom = np.zeros(n_bins)
    for cls in TAB3_HIST_STACK_ORDER:
        vals = class_counts[cls]
        with np.errstate(invalid="ignore"):
            heights = np.where(totals > 0, log_totals * (vals / totals), 0.0)
        ax_hist.bar(
            bin_centers,
            heights,
            width=bin_w,
            bottom=bottom,
            color=TAB3_LEGEND_CLASS_HEX[cls],
            alpha=0.85,
            linewidth=0,
        )
        bottom = bottom + heights

    ax_hist.set_xlabel(
        "Average rate of change",
        fontsize=9,
    )
    ax_hist.set_ylabel("Count", fontsize=7)
    ax_hist.tick_params(labelsize=7)

    max_log = float(log_totals.max()) if len(log_totals) > 0 else 1.0
    ax_hist.set_ylim(bottom=0, top=max_log * 1.15)
    max_count = int(totals.max()) if len(totals) > 0 else 1
    tick_vals = [10**i for i in range(0, int(np.ceil(np.log10(max_count + 1))) + 1)]
    tick_positions = [np.log10(v) for v in tick_vals]
    ax_hist.set_yticks(tick_positions)
    ax_hist.set_yticklabels([str(v) for v in tick_vals])

    # Hover pop-up tooltip: (class label→counts in each bin)
    hist_counts = {CLASS_LABELS[cls]: class_counts[cls] for cls in TAB3_HIST_STACK_ORDER}
    return bins, bin_centers, hist_counts
