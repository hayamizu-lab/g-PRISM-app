"""gprism.core -- numerical calculations, GUI-free.

Each subfolder corresponds to one tab of the GUI (representative modules in
parentheses):

    core/
        tab0/           preprocessing (preprocess)
        tab1/           PCA and PC1 orientation (pca, pc1_direction)
                        -- pc2_direction is a cosmetic helper that orients
                           PC2 for plotting only; it has no effect on any
                           downstream analysis.
        tab2/           per-gene polynomial fitting and degree selection
                        (degree_selection, fitting)
        tab3/           quadratic fitting, Global Dynamics Map, classification
                        (quadratic_fitting, circle_metrics, circle_size,
                        classify_method_b)
        tab2tab3shared/ shared utilities for Tab2/Tab3 (dropout_filter)

After Tab1 completes, Tab2 and Tab3 run independently.  Z-score scaling and
other preprocessing steps that belong to PCA are confined to Tab1.
Classification is performed by classify_method_b.assign_dynamic_class_method_b
(Method B).
"""
