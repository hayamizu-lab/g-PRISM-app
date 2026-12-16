"""
I/O utilities for loading count matrices and user-selected gene lists.

Supports CSV, TSV, Pickle, and AnnData ``.h5ad`` formats.  All loaders return
a unified ``pd.DataFrame`` with shape (cells × genes).

For ``.h5ad``, only ``adata.X`` is read; ``layers[...]`` are ignored.  g-PRISM
expects a *final preprocessed* matrix (e.g. output of ``g-prism-qc-recode-10x``
after Tab0 library-size scaling and log transform when applicable).

Note: user-selected gene lists are for Tab 2 / Tab 3 only, not Tab 1.
"""

from pathlib import Path

import numpy as np
import pandas as pd


def _load_h5ad_X(path: Path) -> pd.DataFrame:
    """Read an AnnData ``.h5ad`` and return ``adata.X`` as cells x genes DataFrame.

    Only ``adata.X`` is read; ``layers[...]`` are ignored. g-PRISM expects this
    to be a *final preprocessed* matrix (e.g. output of ``g-prism-qc-recode-10x``);
    intermediate AnnData such as ``03_recode.h5ad`` produced midway through
    preprocessing—whose ``X`` is still raw UMI—should not be passed here.

    Parameters
    ----------
    path : Path
        Path to the ``.h5ad`` file.

    Returns
    -------
    pandas.DataFrame
        Dense matrix with rows=cells, columns=genes (not yet cast to float32).
    """
    import anndata as ad
    from scipy import sparse as sp

    adata = ad.read_h5ad(path)
    x = adata.X
    if sp.issparse(x):
        x = x.toarray()
    return pd.DataFrame(np.asarray(x), index=adata.obs_names, columns=adata.var_names)


def load_count_matrix(
    path: str | Path,
    *,
    matrix_orientation: str = "cells_x_genes",
) -> pd.DataFrame:
    """
    Load a count matrix from a supported file format and unify to cells x genes layout.

    Supported formats: CSV (.csv), TSV (.tsv), Pickle (.pkl, .pickle),
    and AnnData (.h5ad, ``adata.X`` only).

    Parameters
    ----------
    path : str or Path
        File path to the count matrix.
    matrix_orientation : {'cells_x_genes', 'genes_x_cells'}, optional
        Indicates how to interpret the original file layout:
            - 'cells_x_genes': Rows = cells, columns = genes (default)
            - 'genes_x_cells': Rows = genes, columns = cells (transposed internally)

    Returns
    -------
    pandas.DataFrame
        Dense matrix with rows=cells, columns=genes, all numeric (float32).

    Raises
    ------
    ValueError
        If the file format is not supported.
    """
    path = Path(path)
    suffix = path.suffix.lower()

    if suffix in (".pkl", ".pickle"):
        df = pd.read_pickle(path)
    elif suffix == ".csv":
        df = pd.read_csv(path, index_col=0, sep=",")
    elif suffix == ".tsv":
        df = pd.read_csv(path, index_col=0, sep="\t")
    elif suffix == ".h5ad":
        df = _load_h5ad_X(path)
    else:
        raise ValueError(
            f"Unsupported file format: '{suffix}'. "
            "Supported formats: .csv, .tsv, .pkl, .pickle, .h5ad"
        )

    # Unify matrix orientation to cells x genes according to GUI toggle.
    if matrix_orientation == "genes_x_cells":
        # GUI: If user declares "rows=genes/cols=cells" mode, transpose.
        df = df.T

    # Remove non-numeric columns (defensive, e.g., for legacy datasets or user confusion)
    non_numeric = [c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c])]
    if non_numeric:
        df = df.drop(columns=non_numeric)
    # Use float32 (memory and performance reason)
    df = df.astype("float32")
    return df


def load_selected_genes(source: str | Path | None) -> list[str]:
    """
    Parse a user-specified gene set from a string or file path.

    Recognizes gene lists in the following forms:
        1. source is None or an empty string → returns []
        2. Comma-separated string (e.g., "HMGA1,TUBB1,NFE2") → split as a gene list
        3. File path (.txt or .csv): parses one gene per line or comma-separated per line.

    Parameters
    ----------
    source : str, Path, or None
        A gene set descriptor: file path or comma-delimited string, or None.

    Returns
    -------
    list of str
        List of non-empty gene names, whitespace-trimmed.

    Notes
    -----
    Used by the GUI's gene selection/upload dialog and by backend batch importers.
    - File path is only assumed if the string is short enough to be a plausible path.
    """
    if source is None:
        return []

    s = str(source).strip()
    if not s:
        return []

    # Attempt file path parsing only if string is short (not a bulk list pasted into a textbox).
    if len(s) < 256:
        try:
            p = Path(s)
            if p.exists() and p.is_file():
                genes = []
                with open(p, encoding="utf-8") as f:
                    for line in f:
                        # Accept either single gene or CSV per line
                        for gene in line.strip().split(","):
                            gene = gene.strip()
                            if gene:
                                genes.append(gene)
                return genes
        except OSError:
            pass

    # Otherwise, treat as a comma-separated list
    return [g.strip() for g in s.split(",") if g.strip()]
