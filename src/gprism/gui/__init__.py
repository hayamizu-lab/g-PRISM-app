"""
gprism.gui
==========

This module initializes the GUI package for g-PRISM, a PySide6-based graphical user interface
application for visualizing and analyzing gene expression dynamics. It provides
the frontend for all core functionalities including data import, PCA computation, kinetic curve
fitting for selected genes, and classification of global gene dynamics.

Features
--------
- Implements a multi-tab interface for stepwise analysis:
    - Tab 1: PCA plot and pseudotime determination.
    - Tab 2: Polynomial kinetic curve fitting for user-selected genes.
    - Tab 3: Comprehensive visual summary and classification of all dynamic gene patterns.
- Coordinates background computation via QThread workers and updates GUI with results, errors,
  and progress via signals and slots integration.
- Provides utilities for seamless figure extraction and export.

Notes
-----
- The logic for specific widgets, worker threads, and backend/frontend correspondence is
  implemented in submodules of this package (see `gprism.gui.widgets` and
  `gprism.gui.workers`).
- All public-facing classes and functions follow the NumPy-style docstring format with
  clear input, output, and attribute documentation.
- Inline comments are added throughout the codebase to clarify GUI-backend data flow, key
  mathematical steps, and widget analysis mapping for maintainability and rapid onboarding.

Module-to-GUI correspondence:
    - widgets: Core GUI panels, layouts, and interactive plots presented to the user.
    - workers: QThread-based computation, result passing, and progress reporting.
    - This __init__ file serves as the namespace initializer for the GUI layer.

"""
