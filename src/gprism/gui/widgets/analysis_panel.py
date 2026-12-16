"""
gprism.gui.widgets.analysis_panel
=================================

Single ``QWidget`` that hosts the UI controls for both Tab 2
(Individual Kinetics Modeling) and Tab 3 (Global Dynamics Map).

UI construction is delegated to:

- :mod:`gprism.gui.widgets.analysis_panel_tab2` — ``build_tab2_group``
- :mod:`gprism.gui.widgets.analysis_panel_tab3` — ``build_tab3_group``
"""

from PySide6.QtWidgets import QVBoxLayout, QWidget

from gprism.gui.widgets import analysis_panel_tab2 as ap2
from gprism.gui.widgets import analysis_panel_tab3 as ap3


class AnalysisPanel(QWidget):
    """Analysis parameter panel for Tab 2 and Tab 3.

    All child widgets are direct children of this instance and can be
    accessed as ``analysis_panel.<control_name>``.
    """

    def __init__(self) -> None:
        super().__init__()
        self.setMinimumWidth(1)
        main_layout = QVBoxLayout()
        main_layout.setContentsMargins(4, 4, 4, 4)
        main_layout.setSpacing(8)

        main_layout.addWidget(ap2.build_tab2_group(self))
        main_layout.addWidget(ap3.build_tab3_group(self))
        main_layout.addStretch()

        self.setLayout(main_layout)

    def get_fitting_config(self) -> dict:
        return ap2.get_fitting_config(self)

    def get_plotting_config(self) -> dict:
        return ap2.get_plotting_config(self)

    def get_expr_range_top_pct(self) -> float:
        return ap3.get_expr_range_top_pct(self)

    def get_lower_pct(self) -> int:
        return ap3.get_lower_pct(self)

    def get_upper_pct(self) -> int:
        return ap3.get_upper_pct(self)

    def get_tab3_footer_circle_size_bullet(self) -> str:
        return ap3.get_tab3_footer_circle_size_bullet(self)

    def get_weak_pct(self) -> float:
        return ap3.get_weak_pct(self)

    def get_transient_pct(self) -> float:
        return ap3.get_transient_pct(self)

    def get_linear_pct(self) -> float:
        return ap3.get_linear_pct(self)

    def get_annotation_genes(self) -> list[str]:
        return ap3.get_annotation_genes(self)
