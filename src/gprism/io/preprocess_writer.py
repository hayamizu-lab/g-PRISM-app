"""Write final preprocessed count matrices for g-PRISM input (pickle and/or h5ad)."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

_OUTPUT_FORMATS = frozenset({"pickle", "h5ad", "both"})


def _write_final_matrix(
    df: pd.DataFrame,
    outdir: Path,
    stem: str,
    output_format: str,
) -> list[Path]:
    """Write the final cells x genes matrix as pickle and/or h5ad.

    For h5ad, ``df`` is wrapped into ``AnnData(X=df.values)``; cell barcodes go to
    ``obs_names`` and gene symbols to ``var_names``. No layers are written.
    Note: this writes raw denoised counts (sf+log2 not yet applied);
    g-PRISM Tab0 should be configured with library_size_scaling=ON,
    log_transform=ON when reading these files.

    Parameters
    ----------
    df : pandas.DataFrame
        Dense cells x genes matrix to persist.
    outdir : Path
        Output directory (created if missing).
    stem : str
        Base filename without extension (e.g. ``04_qc_recode_10x_denoised``).
    output_format : {'pickle', 'h5ad', 'both'}
        Which file format(s) to write.

    Returns
    -------
    list of Path
        Paths of files written, in pickle-then-h5ad order when both are requested.

    Raises
    ------
    ValueError
        If ``output_format`` is not one of ``pickle``, ``h5ad``, or ``both``.
    """
    if output_format not in _OUTPUT_FORMATS:
        raise ValueError(
            f"output_format must be one of {sorted(_OUTPUT_FORMATS)!r}; got {output_format!r}."
        )

    outdir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []

    if output_format in ("pickle", "both"):
        pickle_path = outdir / f"{stem}.pickle"
        df.to_pickle(pickle_path)
        written.append(pickle_path)

    if output_format in ("h5ad", "both"):
        h5ad_path = outdir / f"{stem}.h5ad"
        matrix = np.asarray(df.to_numpy(), dtype=np.float32)
        adata = ad.AnnData(X=matrix)
        adata.obs_names = df.index.astype(str)
        adata.var_names = df.columns.astype(str)
        adata.write_h5ad(h5ad_path)
        written.append(h5ad_path)

    return written
