# Command-Line Reference & FAQ

In addition to the desktop GUI (`g-prism`), g-PRISM installs two command-line utilities:

1. **`g-prism-batch`** — Fits polynomial kinetic curves and exports summary tables and individual gene plots across all genes (or a specified gene list) from the command line.
2. **`g-prism-qc-recode-10x`** — Merges raw 10x Genomics `filtered_feature_bc_matrix` directories, applies Scanpy quality control, and performs RECODE denoising.

---

## 1. `g-prism-batch` (Command-Line Individual Kinetics Modeling)

`g-prism-batch` performs the same per-gene polynomial curve fitting as GUI Tab 2 (Individual Kinetics Modeling), using a preprocessed expression matrix and confirmed PC1 coordinates exported from the GUI **Export** tab (`tab0_preprocessing/*_preprocessed.{csv,pickle,h5ad}` and `tab1_pca/*_pc1_coordinates.csv`). It is especially convenient when fitting and exporting plots across thousands of genes.

Results are written into a new timestamped subdirectory under `--outdir` (default `output/tab2batch_out/`), including:
- `*_individual_kinetics.csv` — Per-gene optimal degree, coefficients, $R^2$, RMSE, and CV-MAE or $\Delta\text{AICc}$.
- `*_degree_histogram.png` — Bar chart summarizing selected polynomial degrees across fitted genes (unless `--no-histogram` is passed).
- `png/*.png` — Individual gene scatter + fitted curve plots (unless `--no-png` is passed).
- `*_tab2batch_settings.txt` — Complete record of run settings and summary statistics.

### Inspect Available Options

```bash
g-prism-batch --help
g-prism-batch bulk --help   # Defaults tailored to bulk RNA-seq (AICc, d_max=5, AICc diff <= 2, dropout filter OFF)
g-prism-batch sc --help     # Defaults tailored to scRNA-seq (CV-MAE, d_max=2, K=5, dropout filter ON at 1.0%)
```

### Bulk RNA-seq Example

1. Complete Tab 0 and Tab 1 in the GUI on `data/hPSC-LV-CM/GSE203375_norm_counts_TPM.csv`, and export **Preprocessed count matrix (CSV)** and **PC1 coordinates (CSV)** from the **Export** tab.
2. Pass those exported files to `g-prism-batch bulk`:

```bash
g-prism-batch bulk \
  --data output/<exported_folder>/tab0_preprocessing/GSE203375_norm_counts_TPM_preprocessed.csv \
  --pc1  output/<exported_folder>/tab1_pca/GSE203375_norm_counts_TPM_pc1_coordinates.csv \
  --genes data/hPSC-LV-CM/GSE203375_norm_counts_TPM_markers_validonly.txt \
  --degree-selection aicc \
  --max-degree 5 \
  --aicc-diff-leq 2 \
  --no-filter-dropouts \
  --prefix LVCM \
  --suffix deg5fit \
  --outdir output/tab2batch_out \
  --ymin -0.50 \
  --ymax 14.50 \
  --dpi 150
```

*(Omit `--genes` to fit all genes in the matrix; add `--no-png` if you only need the summary CSV and degree histogram.)*

### Single-Cell RNA-seq Example

```bash
g-prism-batch sc \
  --data output/<exported_folder>/tab0_preprocessing/toy_scrnaseq_recode_denoised_preprocessed.h5ad \
  --pc1  output/<exported_folder>/tab1_pca/toy_scrnaseq_recode_denoised_pc1_coordinates.csv \
  --degree-selection cv_mae \
  --max-degree 2 \
  --cv-folds 5 \
  --filter-dropouts \
  --dropout-threshold 1.0 \
  --prefix toy_sc \
  --suffix deg2fitCVMAE \
  --outdir output/tab2batch_out \
  --ymin -0.50 \
  --ymax 7.50 \
  --dpi 150
```

---

## 2. `g-prism-qc-recode-10x` (10x Genomics Preprocessing)

Requires the optional `preprocess` extra (`pip install -e ".[preprocess]"`). See the [Single-Cell RNA-seq Tutorial](scrnaseq.md) for a step-by-step example on the toy dataset.

### Subcommands

- `g-prism-qc-recode-10x all` — Runs batch concatenation + Scanpy QC + RECODE denoising + significant-gene subsetting in one step (recommended).
- `g-prism-qc-recode-10x qc` — Runs only batch concatenation and Scanpy QC (`01_merged_raw.h5ad` and `02_qc_filtered.h5ad`), useful when tuning QC cutoffs.
- `g-prism-qc-recode-10x recode` — Runs RECODE denoising and significant-gene selection starting from an existing `02_qc_filtered.h5ad` (`--qc-h5ad`).

```bash
g-prism-qc-recode-10x --help
g-prism-qc-recode-10x qc --help
g-prism-qc-recode-10x recode --help
g-prism-qc-recode-10x all --help
```

### Output Files

| File | Stage | Description |
|---|---|---|
| `01_merged_raw.h5ad` | `qc` / `all` | Concatenated raw UMI matrix across `--batch` inputs (intermediate) |
| `02_qc_filtered.h5ad` | `qc` / `all` | Cell- and gene-filtered raw UMI matrix (intermediate) |
| `03_recode.h5ad` | `recode` / `all` | Full matrix with RECODE denoised layer and `RECODE_significance` labels (intermediate) |
| `03_recode_report.png` | `recode` / `all` | RECODE variance-normalization diagnostic figure |
| `04_qc_recode_10x_denoised.pickle` / `.h5ad` | `recode` / `all` | **Final input for g-PRISM Tab 0** (significant genes only; enable Library size scaling and Log transformation in Tab 0) |
| `preprocess_log.txt` | all | Timestamped log of parameters and matrix shapes at every step |

*(Intermediate `01_`–`03_` `.h5ad` files can be deleted once `04_qc_recode_10x_denoised.*` is generated.)*

---

## 3. Troubleshooting & FAQ

### `g-prism-qc-recode-10x` fails with `No module named 'scanpy'` or `No module named 'screcode'`
The optional preprocessing packages are not installed yet. Activate your virtual environment and run:

```bash
source venv_gprism/bin/activate
pip install -e ".[preprocess]"
```

*(You can run this at any time, even if you already ran `pip install -e .` earlier.)*

### `command not found: g-prism` (or `g-prism-batch` / `g-prism-qc-recode-10x`)
Make sure your virtual environment is activated (`source venv_gprism/bin/activate` on macOS/Linux, or `venv_gprism\Scripts\activate` on Windows). You can also invoke any entry point directly via `python -m`:

| CLI Command | Equivalent `python -m` Invocation |
|---|---|
| `g-prism` | `python -m gprism.gui.app` |
| `g-prism-batch` | `python -m gprism.cli.tab2batch` |
| `g-prism-qc-recode-10x` | `python -m gprism.cli.qc_recode_10x` |
