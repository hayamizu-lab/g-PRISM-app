"""
gprism.gui.workers.tab1_worker

Background worker for Tab 1 (PCA analysis). Loads a count matrix, applies
preprocessing, runs PCA, and emits a ``Tab1Result`` with PCA coordinates,
variance explained, and the preprocessed data matrix.
"""

import gc

import numpy as np

from gprism.core.tab0.preprocess import run_preprocessing
from gprism.core.tab1.pca import run_pca
from gprism.gui.analysis_state import Tab1Result
from gprism.gui.workers._worker_utils import emit_progress_value, mem_gb
from gprism.gui.workers.base_worker import BaseWorker
from gprism.io.data_loader import load_count_matrix


class Tab1Worker(BaseWorker):
    """PCA worker for Tab 1.

    Loads the expression matrix, preprocesses it, and runs PCA.
    """

    def _execute(self):
        self.progress.emit(f"Loading count matrix...[{mem_gb():.2f}GB]")
        expr_df = load_count_matrix(
            self.config.count_matrix_path,
            matrix_orientation=self.config.matrix_orientation,
        )
        input_n_cells, input_n_genes = expr_df.shape
        self.progress.emit(f"  {input_n_cells} cells × {input_n_genes} genes [{mem_gb():.2f}GB]")

        preproc_cfg = self.config.preprocess_config
        if preproc_cfg is not None:
            expr_df = run_preprocessing(expr_df, preproc_cfg, progress_cb=self.progress.emit)
        else:
            self.progress.emit("  Preprocessing skipped.")
        emit_progress_value(self.progress_value, "preprocessing")

        gene_names = list(expr_df.columns)
        cell_ids = list(expr_df.index)
        X = expr_df.to_numpy(dtype=np.float32, copy=False)
        del expr_df
        gc.collect()
        self.progress.emit(f"Count matrix converted to numpy array. [{mem_gb():.2f}GB]")

        self.progress.emit(f"Running PCA...[{mem_gb():.2f}GB]")
        pca_cfg = self.config.pca_config
        do_centering = pca_cfg.centering if pca_cfg else True
        do_scaling = pca_cfg.scaling if pca_cfg else True
        self.progress.emit(f"  centering={do_centering}, scaling={do_scaling}")

        scores, explained_variance_ratio = run_pca(
            X,
            centering=do_centering,
            scaling=do_scaling,
            n_components=2,
        )

        pc1 = scores[:, 0].copy()
        pc2 = scores[:, 1].copy()
        if not np.isfinite(pc1).all():
            pc1 = np.nan_to_num(pc1, nan=0.0)

        self.progress.emit(
            f"  PC1: {explained_variance_ratio[0] * 100:.1f}%  "
            f"PC2: {explained_variance_ratio[1] * 100:.1f}%"
        )
        emit_progress_value(self.progress_value, "pca")

        result = Tab1Result(
            current_pc1_coordinates=pc1,
            current_pc2_coordinates=pc2,
            pc1_contribution_rate=float(explained_variance_ratio[0]),
            pc2_contribution_rate=float(explained_variance_ratio[1]),
            n_cells=len(cell_ids),
            n_genes=len(gene_names),
            input_n_cells=input_n_cells,
            input_n_genes=input_n_genes,
            preprocessed_X=X,
            gene_names=gene_names,
            cell_ids=cell_ids,
        )
        self.finished.emit(result)
