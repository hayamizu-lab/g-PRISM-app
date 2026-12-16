"""
gprism.gui.workers.tab2_worker

Background worker for Tab 2 (selected-gene polynomial fitting). Resolves user-
selected genes, fits polynomial curves of configurable degree, computes per-gene
metrics, and emits a ``Tab2Result`` with fitted curves and a summary table.
"""

import numpy as np
import pandas as pd

from gprism.core.tab2.degree_selection import InsufficientSamplesForCVError
from gprism.core.tab2.fitting import fit_selected_genes
from gprism.gui.analysis_state import Tab2Result
from gprism.gui.workers._worker_utils import (
    emit_progress_value,
    load_or_use_cache,
    mem_gb,
)
from gprism.gui.workers.base_worker import BaseWorker
from gprism.io.export.write_tab2 import format_tab2_subtitle, format_tab2_subtitle_compact


class Tab2Worker(BaseWorker):
    """Selected-gene fitting worker for Tab 2."""

    def _execute(self):
        """Resolve gene selection, fit polynomial curves, and emit Tab2Result."""
        if self.config.pc1_scores is None:
            self.error.emit("ERROR: PC1 not confirmed. Run Tab1 and confirm direction first.")
            return

        pc1 = self.config.pc1_scores
        X, gene_names = load_or_use_cache(self.config, self.progress, self.progress_value)

        fitting_config = self.config.fitting_config or {}
        degree = fitting_config.get("degree", self.config.polynomial_degree)
        degree_selection = fitting_config.get("degree_selection", "manual")
        max_degree = fitting_config.get("max_degree", 3)
        cv_folds = fitting_config.get("cv_folds", 5)
        cv_rule = fitting_config.get("cv_rule", "none")
        aicc_diff_leq = fitting_config.get("aicc_diff_leq", 0)

        # Resolve selected genes (case-insensitive)
        selected_genes = []
        if self.config.selected_genes_input:
            gene_text = str(self.config.selected_genes_input).strip()
            selected_genes = [
                g.strip() for g in gene_text.replace("\n", ",").split(",") if g.strip()
            ]

        gene_name_map = {g.upper(): g for g in gene_names}
        resolved, not_found = [], []
        for g in selected_genes:
            canonical = gene_name_map.get(g.upper())
            if canonical:
                resolved.append(canonical)
            else:
                not_found.append(g)
        if not_found:
            self.progress.emit(
                f"[WARNING] {len(not_found)} gene(s) not found in data: " + ", ".join(not_found)
            )
        selected_genes = resolved

        selected_gene_scatter = {}
        for gene in selected_genes:
            idx = gene_names.index(gene)
            selected_gene_scatter[gene] = X[:, idx].copy()

        if degree_selection == "manual":
            self.progress.emit(f"Fitting degree-{degree} polynomial curves...[{mem_gb():.2f}GB]")
        else:
            self.progress.emit(
                f"Fitting with {degree_selection} degree selection...[{mem_gb():.2f}GB]"
            )

        def fitting_progress(current, total, phase=None):
            self.progress.emit(f"  Fitting genes: {current}/{total}")
            emit_progress_value(self.progress_value, "fitting", current, total)

        selected_gene_indices = [i for i, gene in enumerate(gene_names) if gene in selected_genes]
        self.progress.emit(f"Optimizing {len(selected_gene_indices)} selected genes...")

        try:
            fit_df, dropout_masks, retained_cell_indices = fit_selected_genes(
                X=X,
                gene_names=gene_names,
                pc1_scores=pc1,
                selected_gene_indices=selected_gene_indices,
                degree=degree,
                degree_selection=degree_selection,
                max_degree=max_degree,
                cv_folds=cv_folds,
                aicc_diff_leq=aicc_diff_leq,
                subsample_n=fitting_config.get("subsample_n", 500),
                dropout_config=self.config.dropout_config,
                progress_callback=fitting_progress,
                cv_rule=cv_rule,
            )
        except InsufficientSamplesForCVError as exc:
            self.error.emit(str(exc))
            return
        emit_progress_value(self.progress_value, "fitting")

        emit_progress_value(self.progress_value, "classification")

        # Build fitted curves used by both the plot widget and the export panel (self._curves)
        selected_gene_curves = {}
        if selected_genes:
            self.progress.emit(f"Computing curves for {len(selected_genes)} selected genes...")
            x_range = np.linspace(pc1.min(), pc1.max(), 200)
            n_genes_total = len(fit_df)
            for gene_idx, gene in enumerate(selected_genes):
                fit_row = fit_df[fit_df["gene"] == gene]
                if fit_row.empty:
                    continue
                import ast as _ast

                coeffs = fit_row.iloc[0]["coeffs"]
                if isinstance(coeffs, str):
                    coeffs = _ast.literal_eval(coeffs)
                y_curve = np.polyval(coeffs, x_range)

                r2_val = float(fit_row.iloc[0]["r2"]) if "r2" in fit_row.columns else None
                rmse_val = float(fit_row.iloc[0]["rmse"]) if "rmse" in fit_row.columns else None
                degree_val = (
                    int(fit_row.iloc[0]["optimized_degree"])
                    if "optimized_degree" in fit_row.columns
                    else None
                )

                # Cell counts and prediction/fitting metric
                # (at most one of cv_mae / delta_aicc is non-NaN)
                row0 = fit_row.iloc[0]
                n_total_val = int(row0["n_total"]) if "n_total" in fit_row.columns else None
                n_fitted_val = int(row0["n_fitted"]) if "n_fitted" in fit_row.columns else None
                cv_mae_val = float(row0["cv_mae"]) if "cv_mae" in fit_row.columns else None
                delta_aicc_val = (
                    float(row0["delta_aicc"]) if "delta_aicc" in fit_row.columns else None
                )

                subtitle = format_tab2_subtitle(
                    degree_selection,
                    cv_rule=cv_rule,
                    aicc_diff_leq=aicc_diff_leq,
                    cv_folds=cv_folds,
                    n_total=n_total_val,
                    n_fitted=n_fitted_val,
                    r2=r2_val,
                    cv_mae=cv_mae_val,
                    delta_aicc=delta_aicc_val,
                )
                subtitle_grid = format_tab2_subtitle_compact(
                    degree_selection,
                    r2=r2_val,
                    cv_mae=cv_mae_val,
                    delta_aicc=delta_aicc_val,
                )

                dropout_mask = dropout_masks.get(gene) if dropout_masks else None
                scatter_pc1_final = (
                    pc1[retained_cell_indices] if retained_cell_indices is not None else pc1
                )
                scatter_expr_final = selected_gene_scatter.get(gene)
                if scatter_expr_final is not None and retained_cell_indices is not None:
                    scatter_expr_final = scatter_expr_final[retained_cell_indices]
                dropout_mask_final = None
                if dropout_mask is not None and retained_cell_indices is not None:
                    dropout_mask_final = dropout_mask[retained_cell_indices]
                elif dropout_mask is not None:
                    dropout_mask_final = dropout_mask

                selected_gene_curves[gene] = {
                    "curve": pd.DataFrame({"PC1": x_range, "expression": y_curve}),
                    "scatter_pc1": scatter_pc1_final,
                    "scatter_expr": scatter_expr_final,
                    "r2": r2_val,
                    "rmse": rmse_val,
                    "degree": degree_val,
                    "n_genes": n_genes_total,
                    "dropout_mask": dropout_mask_final,
                    "subtitle": subtitle,
                    "subtitle_grid": subtitle_grid,
                    "n_total": n_total_val,
                    "n_fitted": n_fitted_val,
                    "cv_mae": cv_mae_val,
                    "delta_aicc": delta_aicc_val,
                }
                emit_progress_value(
                    self.progress_value, "compute_curves", gene_idx + 1, len(selected_genes)
                )
        emit_progress_value(self.progress_value, "compute_curves")

        result = Tab2Result(
            tab2_result_df=fit_df,
            selected_gene_curves=selected_gene_curves,
            selected_genes=selected_genes or None,
            n_cells=len(pc1),
            n_genes=len(fit_df),
        )
        self.finished.emit(result)
