"""
Export constants — single source of truth for export behavior.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class TabExportConfig:
    """Per-tab PNG export settings.

    Attributes
    ----------
    dpi : int
        Output resolution in dots per inch.
        Final pixel size = ``figsize × dpi``.
    fix_figsize : bool
        If ``True``, temporarily override the figure size at save time.
        Tab 1 and Tab 3 figures are window-size-dependent; set this to
        ``True`` to produce a fixed-size PNG regardless of window size.
        Tab 2 figures are already fixed-size and do not need this.
    figsize : tuple[float, float]
        ``(width_inches, height_inches)``; used only when ``fix_figsize`` is
        ``True``.
    """

    dpi: int
    fix_figsize: bool  # If True, temporarily override Figure size at savefig time
    figsize: tuple[float, float]  # (width_inches, height_inches); used only when fix_figsize=True


# --- Per-tab image export settings ---
TAB1_EXPORT = TabExportConfig(dpi=150, fix_figsize=False, figsize=(10, 7))
TAB2_EXPORT = TabExportConfig(dpi=150, fix_figsize=False, figsize=(8, 5))
TAB3_EXPORT = TabExportConfig(dpi=600, fix_figsize=True, figsize=(14, 9.5))

# --- Subfolder names (fixed, not user-configurable) ---
SUBFOLDER_TAB0 = "tab0_preprocessing"
SUBFOLDER_TAB1 = "tab1_pca"
SUBFOLDER_TAB2 = "tab2_individual_kinetics"
SUBFOLDER_TAB3 = "tab3_global_dynamics"

# --- Timestamp format for the output root folder ---
TIMESTAMP_FORMAT = "%Y%m%d_%H%M%S"
