"""
Shared QSS style constants for the g-PRISM GUI.

Centralizes stylesheet strings shared across ``input_panel.py``,
``analysis_panel.py``, ``export_panel.py``, and ``tab1_controller.py``.
"""

SECTION_STYLE = "QGroupBox { font-size: 13px; font-weight: bold; }"
"""Bold group-box header used by both InputPanel and AnalysisPanel."""

SUB_STYLE = "font-weight: bold; margin-top: 4px;"
"""Sub-heading label style (e.g. "Polynomial curve fitting", "Thresholds")."""

SUB_STYLE_FIRST = "font-weight: bold; margin-top: 0px;"
"""Sub-heading label style for the first section inside a group box."""

NOTE_STYLE = "font-size: 11px; color: #999;"
"""Small gray note text (no indent)."""

NOTE_STYLE_INDENTED = "font-size: 11px; color: #999; margin-left: 28px;"
"""Small gray note text with left indent (used beneath checkboxes in InputPanel)."""

INNER_MARGINS = (10, 2, 0, 2)
"""Common (left, top, right, bottom) content margins for inner layouts."""

COMPACT_BTN_STYLE = "QPushButton { font-size: 11px; padding: 2px 10px; }"
"""Small inline Browse button placed on the same row as a section label."""

LOG_TEXT_STYLE = "QTextEdit { font-size: 11px; }"
"""Compact font for the bottom log panel only (leaves main controls unchanged)."""

RUN_BTN_STYLE = (
    "QPushButton { font-weight: bold; padding: 6px 16px; "
    "background-color: #1976D2; color: white; border-radius: 4px; }"
    "QPushButton:hover { background-color: #1565C0; }"
    "QPushButton:disabled { background-color: #BDBDBD; color: #777; }"
)
"""Blue action button used for Run Tab1 / Run Tab2 / Run Tab3."""

ANNOTATE_BTN_ACCENT_STYLE = RUN_BTN_STYLE
"""Accent style for Tab3 Annotate button when it is ready to be
clicked (same palette as Run button)."""

CONFIRM_BTN_STYLE = (
    "QPushButton { font-weight: bold; padding: 6px 16px; "
    "background-color: #D32F2F; color: white; border-radius: 4px; }"
    "QPushButton:hover { background-color: #C62828; }"
    "QPushButton:disabled { background-color: none; "
    "color: #999; font-weight: normal; }"
)
"""Red confirm button (active state, before direction is confirmed)."""

CONFIRM_BTN_CONFIRMED_STYLE = (
    "QPushButton { font-weight: bold; padding: 6px 16px; "
    "border-radius: 4px; }"
    "QPushButton:disabled { color: #999; }"
)
"""Neutral disabled confirm button (after direction is confirmed)."""
