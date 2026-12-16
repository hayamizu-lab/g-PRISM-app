"""
gprism.gui.workers
==================

QThread-based background workers for g-PRISM GUI analysis pipelines.

Each tab has its own worker class that inherits from :class:`BaseWorker`:

- :class:`Tab1Worker` -- PCA computation (Tab 1)
- :class:`Tab2Worker` -- Selected-gene polynomial fitting (Tab 2)
- :class:`Tab3Worker` -- All-gene fitting and classification (Tab 3)
"""

from gprism.gui.workers.base_worker import BaseWorker  # noqa: F401
from gprism.gui.workers.tab1_worker import Tab1Worker  # noqa: F401
from gprism.gui.workers.tab2_worker import Tab2Worker  # noqa: F401
from gprism.gui.workers.tab3_worker import Tab3Worker  # noqa: F401
