"""CLI: 10x mtx QC (Scanpy) + RECODE denoise + significant-gene subset for g-PRISM.

Subcommands ``qc``, ``recode``, and ``all`` implement the preprocessing stages
before g-PRISM Tab0 (library-size scaling and log2 transform are NOT applied
here in this script, so the user must apply them in Tab0).

Output convention: g-PRISM-ready matrices are ``04_qc_recode_10x_denoised.h5ad``
and/or ``.pickle`` (raw denoised counts on significant genes only).
Intermediate RECODE artifacts include ``03_recode.h5ad`` and ``03_recode_report.png``.
"""

from __future__ import annotations

import argparse
import random
import sys
import time
from pathlib import Path

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse

matplotlib.use("Agg")

try:
    import scanpy as sc
    import screcode
except ImportError as exc:
    raise SystemExit(
        "g-prism-qc-recode-10x requires extra dependencies. Install with:\n"
        "  pip install -e \".[preprocess]\"\n"
        f"(Original error: {exc})"
    ) from exc

from gprism.io.preprocess_writer import _write_final_matrix

SCRIPT_TAG = "g-prism-qc-recode-10x"
FINAL_OUTPUT_STEM = "04_qc_recode_10x_denoised"
RECODE_REPORT_STEM = "03_recode_report"

_QC_DEFAULTS = {
    "min_genes": 200,
    "min_cells": 3,
    "max_genes": 8500,
    "max_pct_mt": 20.0,
    "mt_prefix": "MT-",
    "outdir": Path("output/qc_recode_10x/"),
}

_RECODE_DEFAULTS = {
    "solver": "full",
    "assay": "RNA",
    "negative_floor": 1e-6,
    "output_format": "both",
    "outdir": Path("output/qc_recode_10x/"),
}


def _now() -> str:
    """Return an ISO-like local timestamp string for log lines."""
    return time.strftime("%Y-%m-%d %H:%M:%S")


def _append_log(log_path: Path, lines: list[str]) -> None:
    """Append timestamped lines to ``log_path``, creating parents if needed."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as fh:
        for line in lines:
            fh.write(f"[{_now()}] {line}\n")


def _parse_batch(value: str) -> tuple[str, Path]:
    """Parse ``LABEL:PATH`` batch specification from CLI."""
    if ":" not in value:
        raise argparse.ArgumentTypeError(f"Expected LABEL:PATH, got {value!r}")
    label, _, path_str = value.partition(":")
    label = label.strip()
    if not label:
        raise argparse.ArgumentTypeError(f"Empty batch label in {value!r}")
    return label, Path(path_str.strip())


def load_and_concat_10x(batches: list[tuple[str, Path]]) -> AnnData:
    """Load Cell Ranger mtx directories and concatenate along cells.

    Parameters
    ----------
    batches : list of (str, Path)
        Ordered ``(label, filtered_feature_bc_matrix_dir)`` pairs from ``--batch``.

    Returns
    -------
    AnnData
        Concatenated AnnData. Each barcode is prefixed with ``"<label>_"``;
        ``obs["day"]`` carries the batch label (must not be named ``"batch"``,
        otherwise screcode v2 triggers iRECODE / Harmony integration).
    """
    if not batches:
        raise ValueError("At least one --batch LABEL:PATH is required.")
    labels = [label for label, _ in batches]
    per_batch: list[AnnData] = []
    for label, path in batches:
        if not path.exists():
            raise FileNotFoundError(f"{label} matrix directory not found: {path}")
        adata = sc.read_10x_mtx(path, var_names="gene_symbols", make_unique=True)
        adata.obs_names = [f"{label}_{bc}" for bc in adata.obs_names]
        per_batch.append(adata)
    merged = ad.concat(
        per_batch,
        axis=0,
        join="outer",
        label="day",
        keys=labels,
        index_unique=None,
    )
    merged.obs["day"] = merged.obs["day"].astype("category")
    return merged


def apply_qc(
    adata: AnnData,
    *,
    min_genes: int,
    min_cells: int,
    max_genes: int,
    max_pct_mt: float,
    mt_prefix: str = "MT-",
) -> AnnData:
    """Apply the four QC steps from logic.md section 2.1.

    Step 1: drop cells with detected genes < ``min_genes``.
    Step 2: drop genes expressed in < ``min_cells`` cells.
    Step 3: drop cells with detected genes > ``max_genes`` (boundary: ``<=`` is kept).
    Step 4: drop cells with mitochondrial percentage >= ``max_pct_mt`` (kept: ``< max_pct_mt``).

    Parameters
    ----------
    adata : AnnData
        Raw merged AnnData (X = UMI counts).
    min_genes, min_cells, max_genes : int
        Scanpy QC thresholds.
    max_pct_mt : float
        Mitochondrial percentage threshold.
    mt_prefix : str
        Mitochondrial gene symbol prefix (case-insensitive).

    Returns
    -------
    AnnData
        QC-passed AnnData with ``adata.X`` still raw UMI counts.
    """
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=min_cells)
    sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
    keep_genes = adata.obs["n_genes_by_counts"].to_numpy() <= max_genes
    adata = adata[keep_genes].copy()
    prefix_upper = mt_prefix.upper()
    adata.var["mt"] = adata.var_names.str.upper().str.startswith(prefix_upper)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    keep_mt = adata.obs["pct_counts_mt"].to_numpy() < max_pct_mt
    adata = adata[keep_mt].copy()
    return adata


def _save_recode_report(model: screcode.RECODE, report_stem: Path) -> Path:
    """Write screcode ``RECODE.report()`` PNG to ``report_stem``.png."""
    report_stem.parent.mkdir(parents=True, exist_ok=True)
    model.report(
        save=True,
        save_filename=str(report_stem),
        save_format="png",
        show=False,
    )
    report_path = report_stem.with_suffix(".png")
    if not report_path.exists():
        raise FileNotFoundError(f"screcode did not write RECODE report: expected {report_path}")
    return report_path


def run_recode(
    adata: AnnData,
    *,
    assay: str = "RNA",
    solver: str = "full",
    report_stem: Path,
) -> AnnData:
    """Run RECODE (no internal scaling/log), save report PNG, validate outputs.

    Parameters
    ----------
    adata : AnnData
        QC-filtered AnnData (X = raw UMI).
    assay : str
        screcode ``assay`` parameter.
    solver : str
        screcode ``solver`` parameter (``full`` = no downsampling).
    report_stem : Path
        Output path stem for ``RECODE.report()`` (writes ``.png``).

    Returns
    -------
    AnnData
        AnnData with ``layers["RECODE"]`` and ``var["RECODE_significance"]`` populated.
    """
    model = screcode.RECODE(
        assay=assay,
        solver=solver,
        log_normalize=False,
    )
    out = model.fit_transform(adata)
    result = out if isinstance(out, AnnData) else adata
    if "RECODE" not in result.layers:
        raise KeyError(
            "RECODE did not populate adata.layers['RECODE']. "
            f"Layers present: {list(result.layers.keys())}"
        )
    if "RECODE_significance" not in result.var.columns:
        raise KeyError(
            "RECODE did not populate adata.var['RECODE_significance']. "
            f"var columns present: {list(result.var.columns)}"
        )
    _save_recode_report(model, report_stem)
    return result


def subset_significant(adata: AnnData) -> AnnData:
    """Restrict to genes flagged as ``significant`` by RECODE."""
    sig_mask = adata.var["RECODE_significance"].astype(str) == "significant"
    return adata[:, sig_mask.to_numpy()].copy()


def _dense_layer(adata: AnnData, layer: str) -> np.ndarray:
    """Return ``adata.layers[layer]`` as a dense float64 ndarray."""
    x = adata.layers[layer]
    if sparse.issparse(x):
        x = x.toarray()
    return np.asarray(x, dtype=np.float64)


def _enforce_nonnegativity(
    counts: np.ndarray,
    log_path: Path,
    floor: float = 1e-6,
) -> np.ndarray:
    """Clip tiny roundoff-negative entries to zero; fail loudly for real negatives.

    Parameters
    ----------
    counts : ndarray
        RECODE-denoised cells x genes matrix.
    log_path : Path
        File to append a warning line when clipping is applied.
    floor : float
        Magnitude threshold for tiny negatives (clip if ``-floor <= x < 0``).

    Returns
    -------
    ndarray
        Same shape as input with sub-threshold negatives clipped to 0.

    Raises
    ------
    AssertionError
        When ``counts`` contains any entry below ``-floor``.
    """
    min_val = float(counts.min())
    if min_val < -floor:
        n_below = int((counts < -floor).sum())
        raise AssertionError(
            f"RECODE-denoised layer has {n_below} entries below -{floor:.1e} "
            f"(min={min_val:.6e}). These are not roundoff and would distort "
            "the size factor. Refusing to silently clip; inspect the RECODE "
            "output (03_recode.h5ad) before proceeding."
        )
    if min_val < 0.0:
        n_clip = int((counts < 0.0).sum())
        _append_log(
            log_path,
            [
                f"WARNING: clipped {n_clip} roundoff-negative entries to 0 "
                f"(min={min_val:.6e}, threshold=-{floor:.1e})."
            ],
        )
        counts = np.maximum(counts, 0.0)
    return counts


def _assert_shape(
    actual: tuple[int, int],
    expected: tuple[int, int] | None,
    label: str,
) -> None:
    """Hard-fail when an optional expected shape does not match."""
    if expected is None:
        return
    if actual != expected:
        raise AssertionError(f"{label}: expected shape {expected}, got {actual}.")


def _denoised_dataframe(
    sig: AnnData,
    log_path: Path,
    negative_floor: float,
) -> pd.DataFrame:
    """Build the final cells x genes DataFrame from the RECODE layer."""
    counts = _dense_layer(sig, "RECODE")
    counts = _enforce_nonnegativity(counts, log_path, floor=negative_floor)
    return pd.DataFrame(
        counts.astype(np.float32, copy=False),
        index=sig.obs_names,
        columns=sig.var_names,
    )


def run_qc_stage(
    batches: list[tuple[str, Path]],
    outdir: Path,
    log_path: Path,
    *,
    min_genes: int,
    min_cells: int,
    max_genes: int,
    max_pct_mt: float,
    mt_prefix: str,
    expected_merged_shape: tuple[int, int] | None,
    expected_qc_shape: tuple[int, int] | None,
) -> Path:
    """Run merge + QC and write ``01_merged_raw.h5ad`` / ``02_qc_filtered.h5ad``."""
    merged = load_and_concat_10x(batches)
    _append_log(log_path, [f"merged: {merged.n_obs} cells x {merged.n_vars} genes"])
    _assert_shape(merged.shape, expected_merged_shape, "merged 10x")
    merged.write_h5ad(outdir / "01_merged_raw.h5ad", compression="gzip")

    qc = apply_qc(
        merged,
        min_genes=min_genes,
        min_cells=min_cells,
        max_genes=max_genes,
        max_pct_mt=max_pct_mt,
        mt_prefix=mt_prefix,
    )
    _append_log(log_path, [f"QC: {qc.n_obs} cells x {qc.n_vars} genes"])
    _assert_shape(qc.shape, expected_qc_shape, "QC-filtered")
    qc_h5ad = outdir / "02_qc_filtered.h5ad"
    qc.write_h5ad(qc_h5ad, compression="gzip")
    return qc_h5ad


def run_recode_stage(
    qc_h5ad: Path,
    outdir: Path,
    log_path: Path,
    *,
    assay: str,
    solver: str,
    negative_floor: float,
    output_format: str,
    expected_significant_shape: tuple[int, int] | None,
) -> list[Path]:
    """Run RECODE + significant subset and write final pickle/h5ad outputs."""
    if not qc_h5ad.exists():
        raise FileNotFoundError(f"QC h5ad not found: {qc_h5ad}. Run the qc subcommand first.")
    qc = ad.read_h5ad(qc_h5ad)
    _append_log(log_path, [f"loaded QC h5ad: {qc.n_obs} cells x {qc.n_vars} genes"])

    report_stem = outdir / RECODE_REPORT_STEM
    denoised = run_recode(qc, assay=assay, solver=solver, report_stem=report_stem)
    denoised.write_h5ad(outdir / "03_recode.h5ad", compression="gzip")
    _append_log(log_path, ["RECODE: layers['RECODE'] and var['RECODE_significance'] verified"])
    _append_log(log_path, [f"wrote {report_stem.with_suffix('.png').name}"])

    sig = subset_significant(denoised)
    _append_log(
        log_path,
        [f"RECODE-significant subset: {sig.n_obs} cells x {sig.n_vars} genes"],
    )
    _assert_shape(sig.shape, expected_significant_shape, "RECODE-significant")

    df = _denoised_dataframe(sig, log_path, negative_floor)
    _append_log(
        log_path,
        [f"final output: {df.shape[0]} cells x {df.shape[1]} genes (float32, denoised, no sf/log)"],
    )
    written = _write_final_matrix(df, outdir, FINAL_OUTPUT_STEM, output_format)
    for path in written:
        _append_log(log_path, [f"wrote {path.name}"])
    return written


def _add_qc_arguments(parser: argparse.ArgumentParser) -> None:
    """Register QC-stage CLI arguments on ``parser``."""
    parser.add_argument(
        "--batch",
        action="append",
        type=_parse_batch,
        required=True,
        metavar="LABEL:PATH",
        help="10x filtered_feature_bc_matrix directory with batch label prefix",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=_QC_DEFAULTS["outdir"],
        help=f"Output directory (default: {_QC_DEFAULTS['outdir']})",
    )
    parser.add_argument(
        "--min-genes",
        type=int,
        default=_QC_DEFAULTS["min_genes"],
        help=f"Scanpy QC: minimum detected genes per cell (default: {_QC_DEFAULTS['min_genes']})",
    )
    parser.add_argument(
        "--min-cells",
        type=int,
        default=_QC_DEFAULTS["min_cells"],
        help=f"Scanpy QC: minimum expressing cells per gene (default: {_QC_DEFAULTS['min_cells']})",
    )
    parser.add_argument(
        "--max-genes",
        type=int,
        default=_QC_DEFAULTS["max_genes"],
        help=(
            "Scanpy QC: maximum detected genes per cell, <= kept "
            f"(default: {_QC_DEFAULTS['max_genes']})"
        ),
    )
    parser.add_argument(
        "--max-pct-mt",
        type=float,
        default=_QC_DEFAULTS["max_pct_mt"],
        help=(
            f"Scanpy QC: mitochondrial %% threshold, < kept (default: {_QC_DEFAULTS['max_pct_mt']})"
        ),
    )
    parser.add_argument(
        "--mt-prefix",
        type=str,
        default=_QC_DEFAULTS["mt_prefix"],
        help=f"Mitochondrial gene prefix, case-insensitive (default: {_QC_DEFAULTS['mt_prefix']})",
    )
    parser.add_argument(
        "--expected-merged-shape",
        type=int,
        nargs=2,
        metavar=("N_CELLS", "N_GENES"),
        default=None,
        help="Optional expected (n_cells, n_genes) shape check after merging",
    )
    parser.add_argument(
        "--expected-qc-shape",
        type=int,
        nargs=2,
        metavar=("N_CELLS", "N_GENES"),
        default=None,
        help="Optional hard assertion on QC-filtered shape",
    )


def _add_recode_arguments(parser: argparse.ArgumentParser, *, qc_h5ad_required: bool) -> None:
    """Register RECODE-stage CLI arguments on ``parser``."""
    parser.add_argument(
        "--qc-h5ad",
        type=Path,
        required=qc_h5ad_required,
        default=None,
        help="QC output h5ad from the qc subcommand (02_qc_filtered.h5ad)",
    )
    if not qc_h5ad_required:
        parser.set_defaults(qc_h5ad=None)
    parser.add_argument(
        "--solver",
        type=str,
        default=_RECODE_DEFAULTS["solver"],
        help=f"screcode solver (default: {_RECODE_DEFAULTS['solver']})",
    )
    parser.add_argument(
        "--assay",
        type=str,
        default=_RECODE_DEFAULTS["assay"],
        help=f"screcode assay (default: {_RECODE_DEFAULTS['assay']})",
    )
    parser.add_argument(
        "--negative-floor",
        type=float,
        default=_RECODE_DEFAULTS["negative_floor"],
        help=(
            "Clip RECODE roundoff negatives with magnitude <= this value; "
            f"fail loudly below -threshold (default: {_RECODE_DEFAULTS['negative_floor']})"
        ),
    )
    parser.add_argument(
        "--expected-significant-shape",
        type=int,
        nargs=2,
        metavar=("N_CELLS", "N_GENES"),
        default=None,
        help="Optional hard assertion on RECODE-significant subset shape",
    )
    parser.add_argument(
        "--output-format",
        choices=["pickle", "h5ad", "both"],
        default=_RECODE_DEFAULTS["output_format"],
        help=f"Final matrix format (default: {_RECODE_DEFAULTS['output_format']})",
    )


def _build_parser() -> argparse.ArgumentParser:
    """Build the ``g-prism-qc-recode-10x`` argument parser."""
    parser = argparse.ArgumentParser(
        prog="g-prism-qc-recode-10x",
        description=(
            "10x mtx QC (Scanpy) + RECODE denoise + significant-gene subset. "
            "Apply library-size scaling and log2 in g-PRISM Tab0."
        ),
    )
    sub = parser.add_subparsers(dest="command", required=True)

    qc_parser = sub.add_parser("qc", help="Merge 10x batches and apply Scanpy QC")
    _add_qc_arguments(qc_parser)

    recode_parser = sub.add_parser("recode", help="RECODE denoise + significant subset")
    recode_parser.add_argument(
        "--outdir",
        type=Path,
        default=_RECODE_DEFAULTS["outdir"],
        help=f"Output directory (default: {_RECODE_DEFAULTS['outdir']})",
    )
    _add_recode_arguments(recode_parser, qc_h5ad_required=True)

    all_parser = sub.add_parser("all", help="Run qc then recode in one invocation")
    _add_qc_arguments(all_parser)
    _add_recode_arguments(all_parser, qc_h5ad_required=False)

    return parser


def _shape_tuple(raw: list[int] | None) -> tuple[int, int] | None:
    if raw is None:
        return None
    return int(raw[0]), int(raw[1])


def _run_qc_command(args: argparse.Namespace, log_path: Path) -> Path:
    outdir: Path = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    batches: list[tuple[str, Path]] = args.batch
    return run_qc_stage(
        batches,
        outdir,
        log_path,
        min_genes=args.min_genes,
        min_cells=args.min_cells,
        max_genes=args.max_genes,
        max_pct_mt=args.max_pct_mt,
        mt_prefix=args.mt_prefix,
        expected_merged_shape=_shape_tuple(args.expected_merged_shape),
        expected_qc_shape=_shape_tuple(args.expected_qc_shape),
    )


def _run_recode_command(args: argparse.Namespace, log_path: Path, qc_h5ad: Path) -> None:
    outdir: Path = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    run_recode_stage(
        qc_h5ad,
        outdir,
        log_path,
        assay=args.assay,
        solver=args.solver,
        negative_floor=args.negative_floor,
        output_format=args.output_format,
        expected_significant_shape=_shape_tuple(args.expected_significant_shape),
    )


def main(argv: list[str] | None = None) -> int:
    """Entry point. Returns exit code (0 = success, 1 = failure)."""
    args = _build_parser().parse_args(argv)
    np.random.seed(0)
    random.seed(0)

    outdir: Path = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    log_path = outdir / "preprocess_log.txt"
    _append_log(log_path, [f"{SCRIPT_TAG} {args.command}: START"])

    try:
        if args.command == "qc":
            _run_qc_command(args, log_path)
        elif args.command == "recode":
            qc_h5ad = args.qc_h5ad
            _run_recode_command(args, log_path, qc_h5ad)
        elif args.command == "all":
            qc_h5ad = _run_qc_command(args, log_path)
            _run_recode_command(args, log_path, qc_h5ad)
        else:
            raise ValueError(f"Unknown command: {args.command!r}")

        _append_log(log_path, [f"{SCRIPT_TAG} {args.command}: DONE"])
        return 0

    except Exception as exc:
        _append_log(log_path, [f"{SCRIPT_TAG} {args.command}: ERROR: {exc!r}"])
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
