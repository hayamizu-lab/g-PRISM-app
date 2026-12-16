"""
g-PRISM
==================

g-PRISM is a Python package for interactive and automated analysis of global
gene expression dynamics in time-course bulk and single-cell RNA-seq datasets.
It provides both a graphical user interface (GUI) and command-line / programmatic
APIs for the following core functionalities:

    - Exploratory visualization of gene expression via standardized PCA-based
      dimensionality reduction.
    - Pseudotime inference and flexible polynomial kinetic modeling for selected or
      all genes.
    - Quantitative classification and summary of dynamic gene patterns on the
      Global Dynamics Map.
    - Export utilities for all intermediate and final analysis results.

The main GUI integrates panels for workflow input, analysis, result visualization, and export,
with all long-running analysis dispatched via QThread-based worker classes that communicate
results and progress using Qt signals/slots.

Notes
-----
- PySide6 is used for the cross-platform GUI layer, while computation leverages numpy, pandas,
  and scikit-learn for efficient data processing.
- All public modules, functions, and classes include NumPy-style docstrings, clarifying I/O,
  options, and expected data types.
- Key mathematical operations and interface correspondences are documented inline within code
  and class docstrings for maintainability and onboarding.
- See submodules `gprism.gui` (including `gprism.gui.analysis_state`) and `gprism.core` for the full
  implementation.

GUI Correspondence
------------------
The GUI application consists of main window orchestration (`MainWindow`), associated tabbed
panels for input, analysis, result summary, export, and a log panel for reporting progress.
Threaded computation (PCA, polynomial fitting, classification) is performed via dedicated
worker classes which emit updates/results to the front end.

"""
