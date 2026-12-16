"""
log_panel.py
============

This module provides the LogPanel widget for the g-PRISM GUI, which is placed at the bottom
of the application window. The LogPanel displays log messages and a progress bar that reflects
the status of ongoing background tasks (e.g., analysis workflow). It is used for direct visual
feedback to users during the execution of analyses and other time-consuming operations.

Main Features
-------------
- Read-only QTextEdit for streaming log messages from background workers or other processes.
- QProgressBar for progress indication, with capabilities for dynamic visibility and
  configurable range.
- Methods for updating the log, controlling progress display, and resetting the UI.

This widget is designed to be a general-purpose log/progress bar panel for integration
into any Qt-based workflow pane.
"""

from PySide6.QtCore import QSize
from PySide6.QtWidgets import QProgressBar, QSizePolicy, QTextEdit, QVBoxLayout, QWidget

from gprism.gui.stylesheet import LOG_TEXT_STYLE

# Previous log text used a fixed max height of 120 px.  The initial panel
# height is about one third of that so Tab 0/1 controls stay visible on
# short laptop screens.  Users can drag the main-window splitter to enlarge it.
LOG_PANEL_INITIAL_HEIGHT = 52


class LogPanel(QWidget):
    """
    A combined log output and progress bar widget for GUI status tracking.

    This panel is typically used at the bottom of the main window to report application status.
    The progress bar is hidden by default and shown when analysis or export tasks are running.
    Log messages are displayed in a read-only QTextEdit area.

    Attributes
    ----------
    progress_bar : QProgressBar
        Progress bar indicating analysis/execution progress; hidden until in use.
    log_text : QTextEdit
        Read-only text area for displaying streaming log messages.

    Notes
    -----
    - The GUI layout packs the progress bar above the log area.
    - When appending logs, the text area scrolls automatically to the latest message.
    - Methods provide direct access for background workers to report messages and progress.

    Examples
    --------
    >>> panel = LogPanel()
    >>> panel.append_log("Analysis started.")
    >>> panel.set_progress(5, 100)
    """

    def __init__(self):
        """
        Initialize the LogPanel widget.

        The panel contains a QProgressBar (hidden by default) above a read-only QTextEdit.
        All sub-widgets are arranged vertically.  The text area has no fixed max
        height; the main window's vertical splitter controls the panel size.

        The progress bar is suitable for indicating the status of ongoing tasks. The text box
        can display arbitrary log messages or updates.
        """
        super().__init__()

        layout = QVBoxLayout()
        layout.setContentsMargins(8, 2, 8, 2)
        layout.setSpacing(4)

        # QProgressBar (Top of panel): Shows task progress.
        # GUI: Shown above the log area. Initially hidden.
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setValue(0)
        self.progress_bar.setVisible(False)  # Not visible by default
        layout.addWidget(self.progress_bar)

        # QTextEdit (Bottom of panel): Read-only log output.
        # GUI: Main area for streaming log messages.
        # Height is not fixed; the main window's vertical splitter sets it.
        self.log_text = QTextEdit()
        self.log_text.setReadOnly(True)
        self.log_text.setStyleSheet(LOG_TEXT_STYLE)
        self.log_text.setMinimumHeight(24)
        self.log_text.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        layout.addWidget(self.log_text)

        self.setMinimumHeight(40)
        self.setLayout(layout)

    def sizeHint(self) -> QSize:
        """Return a short initial height so the log does not dominate the window."""
        return QSize(super().sizeHint().width(), LOG_PANEL_INITIAL_HEIGHT)

    def append_log(self, msg: str):
        """
        Append a log message to the log text area.

        Parameters
        ----------
        msg : str
            The message to append to the log. Newlines in the
            string will be rendered as line breaks.

        Notes
        -----
        GUI: This method is intended to be called by background workers (e.g., Tab1Worker)
        to stream updates/status.
        The view automatically scrolls to the latest log entry.

        Examples
        --------
        >>> panel.append_log("Done preprocessing.")
        """
        self.log_text.append(msg)
        # Scroll the vertical bar to the last line (always show newest entry)
        self.log_text.verticalScrollBar().setValue(self.log_text.verticalScrollBar().maximum())

    def set_progress(self, value: int, max_value: int = 100):
        """
        Set the progress bar value and (optionally) its maximum.

        Parameters
        ----------
        value : int
            The current value to set in the progress bar.
        max_value : int, optional
            The maximum value for the progress bar (default=100).

        Notes
        -----
        The progress bar is automatically made visible if it was hidden.
        GUI: Used by analysis or export tasks to report progress dynamically.

        Examples
        --------
        >>> panel.set_progress(42, 100)
        """
        self.progress_bar.setMaximum(max_value)
        self.progress_bar.setValue(value)
        if not self.progress_bar.isVisible():
            self.progress_bar.setVisible(True)

    def reset_progress(self):
        """
        Reset and hide the progress bar.

        Notes
        -----
        Sets progress value to zero and hides the widget from view.
        GUI: Typically called at the end of a task/analysis.

        Examples
        --------
        >>> panel.reset_progress()
        """
        self.progress_bar.setValue(0)
        self.progress_bar.setVisible(False)
