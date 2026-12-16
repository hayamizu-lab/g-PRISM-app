"""
Entry point for the g-PRISM PySide6 GUI application.

Sets BLAS/OpenMP thread-count environment variables before any scientific
library is imported, then initializes the ``QApplication`` and displays
``MainWindow``.
"""

import os
import sys

# Limit BLAS/OpenMP thread usage prior to importing numpy or any scientific stack.
# This avoids hidden oversubscription, maximizing performance and resource fairness.
for _k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_k, "1")

from pathlib import Path

from PySide6.QtGui import QIcon
from PySide6.QtWidgets import QApplication

from gprism.gui.main_window import MainWindow

_RESOURCES_DIR = Path(__file__).resolve().parent.parent / "resources"


def main():
    """Launch the g-PRISM GUI application."""
    app = QApplication(sys.argv)
    app.setApplicationName("g-PRISM")
    # Set the app icon, visible in OS dock/taskbar and window decorations
    app.setWindowIcon(QIcon(str(_RESOURCES_DIR / "app_icon_256.png")))
    window = MainWindow()
    window.showMaximized()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
