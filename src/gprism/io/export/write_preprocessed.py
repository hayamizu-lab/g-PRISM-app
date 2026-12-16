"""
Export the preprocessed expression matrix.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from gprism.io.export.write_common_txt import (
    _header_lines,
    _input_data_lines,
    _preprocessing_result_lines,
    _preprocessing_setting_lines,
)


def write_preprocessed(
    X: np.ndarray,
    gene_names: list | None,
    cell_ids: list | None,
    path: Path,
) -> None:
    """Export the preprocessed expression matrix.

    The output format (CSV / TSV / pickle / h5ad) is inferred from the file
    extension of *path*. For ``.h5ad``, the matrix is wrapped into
    ``AnnData(X=values)`` with ``obs_names`` = cell labels and
    ``var_names`` = gene labels, matching the convention used by
    ``g-prism-qc-recode-10x`` so g-PRISM can re-load the file via
    ``load_count_matrix`` (which reads ``adata.X``).

    Unsupported extensions raise ``ValueError`` (fail-loud) rather than
    silently falling back to CSV.

    Parameters
    ----------
    X : np.ndarray
        Preprocessed matrix (samples x genes).
    gene_names : list or None
        Column labels.  Falls back to ``gene_0, gene_1, ...``.
    cell_ids : list or None
        Row labels.  Falls back to integer indices.
    path : Path
        Destination file path.

    Raises
    ------
    ValueError
        If ``path`` has an unsupported suffix.
    """
    labels = cell_ids or list(range(X.shape[0]))
    cols = gene_names or [f"gene_{i}" for i in range(X.shape[1])]
    df = pd.DataFrame(X, index=labels, columns=cols)
    suffix = Path(path).suffix.lower()
    if suffix in (".pkl", ".pickle"):
        df.to_pickle(path)
    elif suffix == ".tsv":
        df.to_csv(path, sep="\t")
    elif suffix == ".csv":
        df.to_csv(path)
    elif suffix == ".h5ad":
        import anndata as ad

        adata = ad.AnnData(
            X=df.values.astype(np.float32, copy=False),
            obs=pd.DataFrame(index=df.index.astype(str)),
            var=pd.DataFrame(index=df.columns.astype(str)),
        )
        adata.write_h5ad(path, compression="gzip")
    else:
        raise ValueError(
            f"Unsupported export format: '{suffix}'. Supported: .csv, .tsv, .pkl, .pickle, .h5ad"
        )


def write_tab0_settings_txt(path: Path, settings: dict, results: dict) -> None:
    """Write settings/results TXT for Tab 0 (Preprocessing).

    Sections: [Input data], [Preprocessing setting], [Preprocessing result].

    Parameters
    ----------
    path : Path
        Destination file path.
    settings : dict
        Common settings from ``_collect_common_settings()``.
    results : dict
        Tab 1 results dict (provides matrix sizes for input/preprocessed summary).
    """
    lines: list[str] = []
    lines.extend(_header_lines())
    lines.extend(_input_data_lines(settings, results))
    lines.extend(_preprocessing_setting_lines(settings))
    lines.extend(_preprocessing_result_lines(results))
    path.write_text("\n".join(lines), encoding="utf-8")
