"""
gprism.gui.controllers
======================

Per-tab controller classes that own the callback logic extracted from
MainWindow.  Each controller receives a reference to MainWindow and
accesses shared state (panels, caches) through it.
"""

from gprism.gui.controllers.tab1_controller import Tab1Controller  # noqa: F401
from gprism.gui.controllers.tab2_controller import Tab2Controller  # noqa: F401
from gprism.gui.controllers.tab3_controller import Tab3Controller  # noqa: F401
