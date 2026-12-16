"""
gprism.gui.workers.tab3_worker

Background worker for Tab 3 (all-gene degree-2 fitting, metric computation, and
dynamic pattern classification). Emits a ``Tab3Result`` containing the
classified gene table for volcano/dynamics plotting.
"""

import gc
import time

from gprism.core.tab3.circle_metrics import compute_tab3_circle_metrics
from gprism.core.tab3.quadratic_fitting import fit_all_genes_d2
from gprism.gui.analysis_state import Tab3Result
from gprism.gui.workers._worker_utils import (
    emit_progress_value,
    load_or_use_cache,
    mem_gb,
)
from gprism.gui.workers.base_worker import BaseWorker


class Tab3Worker(BaseWorker):
    """All-gene fitting and classification worker for Tab 3."""

    def _execute(self):
        """Fit degree-2 polynomials to all genes, compute metrics, and emit Tab3Result."""
        if self.config.pc1_scores is None:
            self.error.emit("ERROR: PC1 not confirmed. Run Tab1 and confirm direction first.")
            return

        pc1 = self.config.pc1_scores
        t_start = time.time()

        X, gene_names = load_or_use_cache(self.config, self.progress, self.progress_value)

        self.progress.emit(f"Fitting degree-2 polynomial curves (all genes)...[{mem_gb():.2f}GB]")

        def fitting_progress(current, total, phase=None):
            if current % 100 == 0 or current == total:
                self.progress.emit(f"  Fitting genes: {current}/{total}")
                emit_progress_value(self.progress_value, "fitting", current, total)

        fit_df, dropout_masks = fit_all_genes_d2(
            X=X,
            gene_names=gene_names,
            pc1_scores=pc1,
            dropout_config=self.config.dropout_config,
            progress_callback=fitting_progress,
        )
        emit_progress_value(self.progress_value, "fitting")

        self.progress.emit(f"Computing size metrics...[{mem_gb():.2f}GB]")
        fit_df = compute_tab3_circle_metrics(X, gene_names, fit_df)
        gc.collect()

        self.progress.emit(f"Classifying dynamic patterns...[{mem_gb():.2f}GB]")
        self.progress.emit(f"Dynamic patterns classified: {len(fit_df)} genes")
        emit_progress_value(self.progress_value, "classification")

        t_end = time.time()
        self.progress.emit(f"[PROFILE] Tab3 total: {t_end - t_start:.2f}s")

        result = Tab3Result(
            tab3_result_df=fit_df,
            n_cells=len(pc1),
            n_genes=len(fit_df),
        )
        self.finished.emit(result)
