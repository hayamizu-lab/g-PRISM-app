"""
gprism.gui.workers.base_worker

Abstract base class for Tab worker objects. Provides the four standard Qt
signals (``finished``, ``error``, ``progress``, ``progress_value``) and a
``run()`` slot that wraps ``_execute()`` in a try/except, so subclasses only
need to implement ``_execute()``.
"""

import traceback

from PySide6.QtCore import QObject, Signal, Slot

from gprism.gui.analysis_state import TabWorkerInput


class BaseWorker(QObject):
    """Background worker base that is moved to a ``QThread``.

    Subclasses must override ``_execute()`` with the tab-specific computation.

    Parameters
    ----------
    config : TabWorkerInput
        User parameters and pipeline settings.
    """

    finished = Signal(object)
    error = Signal(str)
    progress = Signal(str)
    progress_value = Signal(int, int)

    def __init__(self, config: TabWorkerInput):
        super().__init__()
        self.config = config

    @Slot()
    def run(self):
        """Entry point called by ``QThread.started``.

        Delegates to ``_execute()`` and catches any unhandled exception,
        forwarding its traceback via the ``error`` signal.
        """
        try:
            self._execute()
        except Exception:
            self.error.emit(traceback.format_exc())

    def _execute(self):
        raise NotImplementedError
