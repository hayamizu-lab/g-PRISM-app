"""
result_panel.py
===============

This module defines the ResultPanel widget, which acts as a container for the main results area
on the right-hand side of the g-PRISM GUI. The ResultPanel provides a QTabWidget
holding three analysis result tabs:

    - Tab 1: "Check PCA Plot" (PcaTab)
         Displays PCA scatter plots for user exploration of dimensionality reduction.
    - Tab 2: "Dynamics of Selected Genes" (CurvesTab)
         Shows detailed kinetic curves for user-selected genes along pseudotime.
    - Tab 3: "Dynamics of All Genes" (DynamicsTab)
         Presents a global map of gene dynamics (direction & acceleration).

Each tab corresponds to a separate QWidget visualization class.
Individual tab figures can be extracted for export via each tab's ``get_figures()`` method.

The ResultPanel provides a unified interface for the main result visualizations,
with tight correspondence between GUI tab and backend plot logic.
"""

from PySide6.QtWidgets import QTabWidget, QVBoxLayout, QWidget

from gprism.gui.widgets.plot_tab1_pca import PcaTab
from gprism.gui.widgets.plot_tab2_curves import CurvesTab
from gprism.gui.widgets.plot_tab3_dynamics import DynamicsTab


class ResultPanel(QWidget):
    """
    Panel that hosts the three main result tabs of the g-PRISM GUI.

    This widget bundles three major result views under a single QTabWidget interface:

        - Tab 1: PCA plot visualization (see `PcaTab`).
        - Tab 2: Gene kinetic (curve) plots for selected genes (see `CurvesTab`).
        - Tab 3: Global dynamics map for all genes (see `DynamicsTab`).

    The ResultPanel is placed on the right side of the main application window.

    Attributes
    ----------
    tabs : QTabWidget
        The tab container holding the three analysis result tabs.
    tab1 : PcaTab
        Widget for the PCA scatter plot visualization. (GUI Tab: "Check PCA Plot")
    tab2 : CurvesTab
        Widget for the gene kinetic curve visualization. (GUI Tab: "Dynamics of Selected Genes")
    tab3 : DynamicsTab
        Widget for the global gene dynamics visualization. (GUI Tab: "Dynamics of All Genes")
    """

    def __init__(self):
        """
        Initialize the ResultPanel widget and all contained analysis tabs.

        All three result tabs are instantiated as sub-widgets of the QTabWidget.
        The order and labels of the tabs correspond directly to the main GUI.

        Tab/Widget correspondence:
          - Tab1: PcaTab
          - Tab2: CurvesTab
          - Tab3: DynamicsTab
        """
        super().__init__()
        self.tabs = QTabWidget()

        # GUI Tab 1: PCA scatter plot (data embedding overview)
        self.tab1 = PcaTab()
        # GUI Tab 2: Detailed kinetic curves for selected genes
        self.tab2 = CurvesTab()
        # GUI Tab 3: Global gene directionality/acceleration map
        self.tab3 = DynamicsTab()

        # Add the tabs to the QTabWidget with user-facing labels
        self.tabs.addTab(self.tab1, "0: Preprocessing → 1: Pseudotime Determination")
        self.tabs.addTab(self.tab2, "2: Individual Kinetics Modeling")
        self.tabs.addTab(self.tab3, "3: Global Dynamics Map")

        # Main (vertical) layout, margins = 0 for flush integration
        layout = QVBoxLayout()
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.tabs)
        self.setLayout(layout)
