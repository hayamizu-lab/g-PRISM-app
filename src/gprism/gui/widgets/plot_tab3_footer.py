"""
Tab3 footer widget (Qt native).

Renders the Global Dynamics Map footer (settings bullets on the left and the
3x3 class summary on the right) using Qt widgets so that its size and line
spacing are independent of the matplotlib Figure pixel size.

Font is fixed to DejaVu Sans 9pt to match the matplotlib default font used by
the scatter/histogram, so a composite export PNG looks visually consistent.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
from PySide6.QtCore import Qt
from PySide6.QtGui import QFont, QFontDatabase
from PySide6.QtWidgets import (
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)

from gprism.result_appearance.constants_tab3 import (
    CLASS_LABELS,
    TAB3_LEGEND_CLASS_HEX,
    TAB3_LEGEND_GRID,
)

# Font matching the matplotlib default ("DejaVu Sans") so the composite PNG
# (matplotlib upper half + Qt lower half) reads as one coherent figure.
_FOOTER_FONT_FAMILY = "DejaVu Sans"
_FOOTER_FONT_PT = 9

# Cache for the one-time font registration result.
_dejavu_registered: bool = False


def _ensure_dejavu_sans_registered() -> None:
    """Register matplotlib's bundled DejaVu Sans with Qt's font database.

    macOS does not ship DejaVu Sans, so without this call Qt silently falls
    back to a substitute font and the composite export PNG looks inconsistent
    against the matplotlib half (which always uses its bundled DejaVu Sans).
    """
    global _dejavu_registered
    if _dejavu_registered:
        return
    ttf_path = Path(matplotlib.get_data_path()) / "fonts" / "ttf" / "DejaVuSans.ttf"
    if ttf_path.is_file():
        QFontDatabase.addApplicationFont(str(ttf_path))
    _dejavu_registered = True


# Square color swatch shown next to each class label.
_SWATCH_SIDE_PX = 12

# Spacing inside the 3x3 grid (px).
_GRID_HSPACING = 8
_GRID_VSPACING = 4

# Outer margins of the whole footer (px).
_FOOTER_MARGIN = 6


def _footer_font() -> QFont:
    """Return the shared Qt font for footer labels."""
    _ensure_dejavu_sans_registered()
    return QFont(_FOOTER_FONT_FAMILY, _FOOTER_FONT_PT)


def _make_swatch(hex_color: str) -> QLabel:
    """Build a small filled square that previews a class color."""
    swatch = QLabel()
    swatch.setFixedSize(_SWATCH_SIDE_PX, _SWATCH_SIDE_PX)
    swatch.setStyleSheet(f"background-color: {hex_color}; border: 1px solid #595959;")
    return swatch


def _make_cell_label(text: str) -> QLabel:
    """Build a two-line ``label\\n n/total`` label."""
    label = QLabel(text)
    label.setFont(_footer_font())
    label.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
    return label


def _format_cell_text(class_key: str, class_counts: dict[str, int], n_total: int) -> str:
    """Return the two-line cell text shown next to each swatch."""
    cnt = int(class_counts.get(class_key, 0))
    return f"{CLASS_LABELS[class_key]}\n{cnt}/{n_total}"


class Tab3FooterWidget(QWidget):
    """Qt widget rendering the Global Dynamics Map footer.

    The widget keeps its own size hint (no fractional figure layout), so
    shrinking the parent window does not collapse line spacing — only the
    matplotlib canvas above shrinks.
    """

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)

        self._outer = QVBoxLayout(self)
        self._outer.setContentsMargins(
            _FOOTER_MARGIN, _FOOTER_MARGIN, _FOOTER_MARGIN, _FOOTER_MARGIN
        )
        self._outer.setSpacing(0)

        # Lazily-built content widget (rebuilt on each show_*).
        self._content: QWidget | None = None

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def show_method_b(
        self,
        bullet_lines: list[str],
        class_counts: dict[str, int],
        n_total: int,
    ) -> None:
        """Show bullet settings on the left and the 3x3 class summary on the right."""
        self.clear_footer()

        container = QWidget(self)
        hbox = QHBoxLayout(container)
        hbox.setContentsMargins(0, 0, 0, 0)
        hbox.setSpacing(16)

        bullet_label = QLabel("\n".join(bullet_lines))
        bullet_label.setFont(_footer_font())
        bullet_label.setWordWrap(True)
        bullet_label.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
        bullet_label.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        hbox.addWidget(bullet_label, stretch=1)

        grid_widget = self._build_class_grid(class_counts, n_total)
        grid_widget.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        hbox.addWidget(grid_widget, stretch=0, alignment=Qt.AlignmentFlag.AlignTop)

        self._content = container
        self._outer.addWidget(container)

    def clear_footer(self) -> None:
        """Remove the current footer content (if any)."""
        if self._content is None:
            return
        self._outer.removeWidget(self._content)
        self._content.setParent(None)
        self._content.deleteLater()
        self._content = None

    # ------------------------------------------------------------------
    # Internals
    # ------------------------------------------------------------------

    def _build_class_grid(self, class_counts: dict[str, int], n_total: int) -> QWidget:
        """Build the 3x3 grid of (swatch, label) cells matching TAB3_LEGEND_GRID."""
        grid_widget = QWidget(self)
        grid = QGridLayout(grid_widget)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setHorizontalSpacing(_GRID_HSPACING)
        grid.setVerticalSpacing(_GRID_VSPACING)

        for row_idx, row_classes in enumerate(TAB3_LEGEND_GRID):
            for col_idx, class_key in enumerate(row_classes):
                cell = QWidget(grid_widget)
                cell_lay = QHBoxLayout(cell)
                cell_lay.setContentsMargins(0, 0, 0, 0)
                cell_lay.setSpacing(6)
                cell_lay.addWidget(
                    _make_swatch(TAB3_LEGEND_CLASS_HEX[class_key]),
                    alignment=Qt.AlignmentFlag.AlignVCenter,
                )
                cell_lay.addWidget(
                    _make_cell_label(_format_cell_text(class_key, class_counts, n_total)),
                    stretch=1,
                )
                grid.addWidget(cell, row_idx, col_idx)

        return grid_widget
