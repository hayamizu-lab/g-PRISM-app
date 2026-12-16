"""
tab2batch.py -- Command Line Interface for Batch Individual Kinetics Modeling (Tab 2)

This script provides a command-line interface (CLI) to automatically run polynomial
curve fitting (kinetics modeling) across all genes (or a selected subset) in a given dataset.
It is the batch-processing equivalent of the "Tab 2" functionality in the g-PRISM GUI.

For each gene, the script:
1. Fits polynomial curves (up to a specified maximum degree).
2. Selects the optimal model complexity using methods like AICc or Cross-Validation (CV).
3. Exports the final model parameters and statistics to a summary CSV file.
4. Generates and saves a scatter plot overlaid with the fitted curve as a PNG image.

Two profiles are available:
  - `sc`   : Optimized defaults for single-cell RNA-seq data (CV-MAE, filters dropouts).
  - `bulk` : Optimized defaults for bulk RNA-seq data (AICc, uses all data points).

Output Directory:
  Results are saved to a timestamped subdirectory that is automatically created inside
  the --outdir folder. The subdirectory name follows the pattern:
      {outdir}/{prefix}_{suffix}_{YYYYMMDDHHmm}/
  For example: output/tab2batch_out/LVCM_deg3fit_202605060323/

Output Files (inside the timestamped subdirectory):
  - {prefix}_{suffix}_individual_kinetics.csv :
      Table containing optimal degrees, R^2, and coefficients.
  - {prefix}_{suffix}_tab2batch_settings.txt  : A log of the exact parameters used for the run.
  - png/{prefix}_{gene}_{suffix}.png :
      Individual scatter plot and curve for each processed gene.

Basic Usage:
    g-prism-batch sc   --data matrix.pickle --pc1 pc1.csv --prefix iPS --suffix deg2fit
    g-prism-batch bulk --data matrix.csv    --pc1 pc1.csv --prefix LVCM --suffix deg3fit

For detailed parameter options, run:
    g-prism-batch sc --help
    g-prism-batch bulk --help
"""

import argparse
import ast
import gc
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

# =====================================================================
#  Profile-specific defaults (mirrors main_window._on_data_type_for_analysis)
# =====================================================================

_PROFILE_DEFAULTS = {
    "sc": {
        "degree_selection": "cv_mae",
        "max_degree": 2,
        "aicc_diff_leq": 0,
        "filter_dropouts": True,
        "dropout_threshold": 1.0,
    },
    "bulk": {
        "degree_selection": "aicc",
        "max_degree": 5,
        "aicc_diff_leq": 2,
        "filter_dropouts": False,
        "dropout_threshold": 1.0,
    },
}

# =====================================================================
#  argparse
# =====================================================================


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="tab2batch",
        description="Batch Tab2 (Individual Kinetics Modeling) for g-PRISM.",
    )
    sub = parser.add_subparsers(dest="profile", help="Data type profile")
    sub.required = True

    for name, desc in [("sc", "scRNA-seq defaults"), ("bulk", "Bulk RNA-seq defaults")]:
        p = sub.add_parser(name, help=desc)
        defs = _PROFILE_DEFAULTS[name]

        p.add_argument(
            "--data",
            required=True,
            type=Path,
            help="Preprocessed matrix (CSV or Pickle, cells x genes)",
        )
        p.add_argument(
            "--pc1", required=True, type=Path, help="PC1 coordinates CSV (columns: cell_label, PC1)"
        )
        p.add_argument(
            "--outdir",
            type=Path,
            default=Path("output/tab2batch_out"),
            help="Output folder (default: output/tab2batch_out/)",
        )
        p.add_argument(
            "--genes", type=Path, default=None, help="Gene set file (default: all genes)"
        )
        p.add_argument(
            "--degree-selection",
            choices=["aicc", "cv_mae"],
            default=defs["degree_selection"],
            help=f"Degree selection method (default: {defs['degree_selection']})",
        )
        p.add_argument(
            "--max-degree",
            type=int,
            default=defs["max_degree"],
            choices=range(2, 10),
            metavar="{2..9}",
            help=f"Max polynomial degree (default: {defs['max_degree']})",
        )
        p.add_argument(
            "--cv-folds", type=int, default=5, help="CV folds (default: 5, only used with cv_mae)"
        )
        p.add_argument(
            "--cv-rule",
            type=str,
            default="none",
            choices=["none", "classic_1se"],
            help="CV degree-selection rule: none (min CV error) or "
            "classic_1se (1-SE rule). Default: none",
        )
        p.add_argument(
            "--aicc-diff-leq",
            type=int,
            default=defs["aicc_diff_leq"],
            choices=range(0, 11),
            metavar="{0..10}",
            help=f"AICc difference tolerance (default: {defs['aicc_diff_leq']}). "
            "0 = off. When > 0, select the smallest degree whose "
            "AICc is within this value of the minimum.",
        )
        p.add_argument(
            "--subsample-n",
            type=int,
            default=None,
            help="Subsample cells for degree selection (default: off)",
        )

        dropout_grp = p.add_mutually_exclusive_group()
        if defs["filter_dropouts"]:
            dropout_grp.add_argument(
                "--filter-dropouts",
                action="store_true",
                default=True,
                dest="filter_dropouts",
                help="Enable near-zero filtering (default for sc)",
            )
            dropout_grp.add_argument(
                "--no-filter-dropouts",
                action="store_false",
                dest="filter_dropouts",
                help="Disable near-zero filtering",
            )
        else:
            dropout_grp.add_argument(
                "--filter-dropouts",
                action="store_true",
                default=False,
                dest="filter_dropouts",
                help="Enable near-zero filtering",
            )
            dropout_grp.add_argument(
                "--no-filter-dropouts",
                action="store_false",
                dest="filter_dropouts",
                help="Disable near-zero filtering (default for bulk)",
            )

        p.add_argument(
            "--dropout-threshold",
            type=float,
            default=defs["dropout_threshold"],
            help="Dropout threshold %% (default: 1.0)",
        )
        p.add_argument(
            "--ymin", type=float, default=None, help="Fix Y-axis minimum (default: auto)"
        )
        p.add_argument(
            "--ymax", type=float, default=None, help="Fix Y-axis maximum (default: auto)"
        )
        p.add_argument("--prefix", type=str, required=True, help="Output file prefix (e.g. LVCM)")
        p.add_argument(
            "--suffix", type=str, required=True, help="Output file suffix (e.g. deg3fit)"
        )
        p.add_argument("--dpi", type=int, default=150, help="PNG resolution (default: 150)")
        p.add_argument(
            "--no-png", action="store_true", default=False, help="Skip PNG output (CSV only)"
        )
        p.add_argument(
            "--no-histogram",
            action="store_true",
            default=False,
            help="Skip degree distribution histogram output",
        )

    return parser


# =====================================================================
#  Degree distribution histogram
# =====================================================================


def _render_degree_histogram(
    out_path: Path,
    degrees: np.ndarray,
    max_degree: int,
    prefix: str,
    degree_selection: str,
    aicc_diff_leq: int = 0,
    cv_rule: str = "none",
):
    """Save a histogram of optimized polynomial degrees."""
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator

    prev_params = dict(mpl.rcParams)
    try:
        mpl.rcParams.update(
            {
                "font.family": "sans-serif",
                "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
                "font.size": 10,
                "axes.linewidth": 0.4,
                "axes.spines.top": False,
                "axes.spines.right": False,
                "xtick.major.width": 0.8,
                "ytick.major.width": 0.8,
            }
        )

        d_range = list(range(0, max_degree + 1))
        bins = np.arange(0, max_degree + 2) - 0.5
        counts, _ = np.histogram(degrees, bins=bins)

        fig = Figure(figsize=(3.5, 3.5), dpi=300, facecolor="white")
        ax = fig.add_subplot(111)
        ax.bar(d_range, counts, width=0.6, color="#5a7d9a", edgecolor="none")
        ax.set_xticks(d_range)
        ax.set_xlabel("Optimized degree", fontsize=5)
        ax.set_ylabel("Number of genes", fontsize=5)
        ax.tick_params(labelsize=5, width=0.4, length=2)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))

        line1 = "Distribution of optimal polynomial degrees"
        if degree_selection == "aicc":
            line2 = f"({prefix}, d_max={max_degree}, AICc diff \u2264 {aicc_diff_leq})"
        elif degree_selection == "cv_mae":
            method = "CV-MAE"
            rule = " + 1-SE rule" if cv_rule == "classic_1se" else ""
            line2 = f"({prefix}, d_max={max_degree}, {method}{rule})"
        else:
            line2 = f"({prefix}, d_max={max_degree}, {degree_selection})"
        ax.set_title(f"{line1}\n{line2}", fontsize=8, fontweight="normal")
        ax.title.set_fontsize(8)
        ax.title.set_position((0.5, 1.0))
        fig.text(0.5, 0.97, line1, ha="center", va="top", fontsize=8)
        fig.text(0.5, 0.935, line2, ha="center", va="top", fontsize=7)
        ax.set_title("")

        fig.tight_layout(rect=(0, 0, 1, 0.92))
        FigureCanvasAgg(fig).draw()
        fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white", transparent=False)
        plt.close(fig)
    finally:
        mpl.rcParams.update(prev_params)


# =====================================================================
#  Main
# =====================================================================


def main(argv: list[str] | None = None):
    parser = _build_parser()
    args = parser.parse_args(argv)
    t0 = time.time()

    from gprism.core.tab2.degree_selection import InsufficientSamplesForCVError
    from gprism.core.tab2.fitting import fit_selected_genes
    from gprism.io.data_loader import load_count_matrix, load_selected_genes
    from gprism.io.export.write_tab2 import (
        format_tab2_subtitle,
        write_gene_curve_png,
        write_tab2_csv,
        write_tab2batch_settings_txt,
    )

    pfx = args.prefix
    sfx = args.suffix

    timestamp = datetime.now().strftime("%Y%m%d%H%M")
    args.outdir = args.outdir / f"{pfx}_{sfx}_{timestamp}"

    if args.ymin is not None and args.ymax is not None:
        ylim = (args.ymin, args.ymax)
    elif args.ymin is not None or args.ymax is not None:
        sys.exit("ERROR: --ymin and --ymax must be specified together.")
    else:
        ylim = None

    # --- 1. Load preprocessed matrix ---
    print(f"Loading data: {args.data}")
    expr_df = load_count_matrix(args.data)
    gene_names = list(expr_df.columns)
    X = expr_df.to_numpy(dtype=np.float32, copy=False)
    del expr_df
    gc.collect()
    n_cells, n_genes = X.shape
    print(f"  {n_cells} cells x {n_genes} genes")

    # --- 2. Load PC1 coordinates ---
    print(f"Loading PC1: {args.pc1}")
    pc1_df = pd.read_csv(args.pc1)
    pc1 = pc1_df["PC1"].to_numpy(dtype=np.float64)
    if len(pc1) != n_cells:
        sys.exit(f"ERROR: PC1 has {len(pc1)} rows but data has {n_cells} cells.")
    print(f"  PC1 range: [{pc1.min():.4f}, {pc1.max():.4f}]")

    # --- 3. Resolve gene set ---
    if args.genes is not None:
        raw_genes = load_selected_genes(str(args.genes))
        gene_name_map = {g.upper(): g for g in gene_names}
        selected_genes, not_found = [], []
        for g in raw_genes:
            canonical = gene_name_map.get(g.upper())
            if canonical:
                selected_genes.append(canonical)
            else:
                not_found.append(g)
        if not_found:
            print(
                f"  WARNING: {len(not_found)} gene(s) not found: "
                + ", ".join(not_found[:10])
                + ("..." if len(not_found) > 10 else "")
            )
    else:
        selected_genes = gene_names

    selected_gene_indices = [gene_names.index(g) for g in selected_genes]
    n_selected = len(selected_gene_indices)
    print(f"  Fitting {n_selected} genes")

    if n_selected == 0:
        sys.exit("ERROR: No genes to fit.")

    # --- 4. Prepare config ---
    from gprism.configs import DropoutConfig

    dropout_config = DropoutConfig(
        filter_dropouts=args.filter_dropouts,
        dropout_threshold_pct=args.dropout_threshold,
    )

    # --- 5. Curve fitting ---
    method_label = args.degree_selection.upper()
    print(f"Running curve fitting ({method_label}, max_degree={args.max_degree})...")

    _prev_phase = [None]

    def _progress(current, total, phase="fitting"):
        if phase != _prev_phase[0]:
            if _prev_phase[0] is not None:
                print()
            label = "Selecting degrees" if phase == "selecting" else "Fitting curves"
            print(f"  {label}:")
            _prev_phase[0] = phase
        step = max(1, total // 100)
        if current % step == 0 or current == total:
            pct = current * 100 // total
            print(f"\r    {current}/{total} ({pct}%)", end="", flush=True)

    try:
        fit_df, dropout_masks, retained_cell_indices = fit_selected_genes(
            X=X,
            gene_names=gene_names,
            pc1_scores=pc1,
            selected_gene_indices=selected_gene_indices,
            degree=args.max_degree,
            degree_selection=args.degree_selection,
            max_degree=args.max_degree,
            cv_folds=args.cv_folds,
            aicc_diff_leq=args.aicc_diff_leq,
            subsample_n=args.subsample_n,
            dropout_config=dropout_config,
            progress_callback=_progress,
            cv_rule=args.cv_rule,
        )
    except InsufficientSamplesForCVError as exc:
        print()
        sys.exit(f"ERROR: {exc}")
    print()
    gc.collect()

    # --- 6. Create output directory ---
    args.outdir.mkdir(parents=True, exist_ok=True)

    # --- 7. CSV export ---
    csv_path = args.outdir / f"{pfx}_{sfx}_individual_kinetics.csv"
    write_tab2_csv(fit_df, csv_path)
    print(f"CSV saved: {csv_path}")

    # --- 8. Degree distribution histogram ---
    if not args.no_histogram and "optimized_degree" in fit_df.columns:
        hist_path = args.outdir / f"{pfx}_{sfx}_degree_histogram.png"
        _render_degree_histogram(
            hist_path,
            fit_df["optimized_degree"].to_numpy(dtype=int),
            args.max_degree,
            pfx,
            degree_selection=args.degree_selection,
            aicc_diff_leq=args.aicc_diff_leq,
            cv_rule=args.cv_rule,
        )
        print(f"Histogram saved: {hist_path}")

    # --- 9. Per-gene PNG export (streaming) ---
    if not args.no_png:
        png_dir = args.outdir / "png"
        png_dir.mkdir(exist_ok=True)
        x_range = np.linspace(pc1.min(), pc1.max(), 200)

        sc_pc1 = pc1[retained_cell_indices] if retained_cell_indices is not None else pc1

        print(f"Rendering {n_selected} PNGs to {png_dir}/")
        for idx, (_, row) in enumerate(fit_df.iterrows(), 1):
            gene = row["gene"]
            gene_idx = gene_names.index(gene)
            sc_expr = X[:, gene_idx]
            if retained_cell_indices is not None:
                sc_expr = sc_expr[retained_cell_indices]

            dm = None
            if dropout_masks and gene in dropout_masks:
                dm = dropout_masks[gene]
                if retained_cell_indices is not None:
                    dm = dm[retained_cell_indices]

            coeffs = row["coeffs"]
            if isinstance(coeffs, str):
                coeffs = ast.literal_eval(coeffs)
            curve_y = np.polyval(coeffs, x_range)
            degree_val = int(row["optimized_degree"]) if "optimized_degree" in row.index else None
            r2_val = float(row["r2"]) if "r2" in row.index else None

            n_total_val = int(row["n_total"]) if "n_total" in row.index else None
            n_fitted_val = int(row["n_fitted"]) if "n_fitted" in row.index else None
            cv_mae_val = float(row["cv_mae"]) if "cv_mae" in row.index else None
            delta_aicc_val = float(row["delta_aicc"]) if "delta_aicc" in row.index else None

            subtitle = format_tab2_subtitle(
                args.degree_selection,
                cv_rule=args.cv_rule,
                aicc_diff_leq=args.aicc_diff_leq,
                cv_folds=args.cv_folds,
                n_total=n_total_val,
                n_fitted=n_fitted_val,
                r2=r2_val,
                cv_mae=cv_mae_val,
                delta_aicc=delta_aicc_val,
            )

            write_gene_curve_png(
                png_dir / f"{pfx}_{gene}_{sfx}.png",
                gene,
                sc_pc1,
                sc_expr,
                curve_x=x_range,
                curve_y=curve_y,
                degree=degree_val,
                subtitle=subtitle,
                dropout_mask=dm,
                dpi=args.dpi,
                ylim=ylim,
            )

            if idx % max(1, n_selected // 20) == 0 or idx == n_selected:
                pct = idx * 100 // n_selected
                print(f"\r  PNG: {idx}/{n_selected} ({pct}%)", end="", flush=True)

        print()
        print(f"PNGs saved: {png_dir}/")

    # --- 10. Settings file ---
    elapsed = time.time() - t0
    settings_path = args.outdir / f"{pfx}_{sfx}_tab2batch_settings.txt"
    write_tab2batch_settings_txt(settings_path, args, n_cells, n_genes, fit_df, elapsed)
    print(f"Settings saved: {settings_path}")
    print(f"Done in {elapsed:.1f}s")


if __name__ == "__main__":
    main()
