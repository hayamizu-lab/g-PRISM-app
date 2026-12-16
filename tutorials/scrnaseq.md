# Single-Cell RNA-seq Tutorial (10x Genomics Preprocessing & GUI)

For 10x Genomics Cell Ranger v3 count outputs (`filtered_feature_bc_matrix/` directories containing `barcodes.tsv.gz`, `features.tsv.gz`, and `matrix.mtx.gz`), we strongly recommend preprocessing raw UMI counts with the **`g-prism-qc-recode-10x`** command-line tool before loading the data into the g-PRISM GUI.

**[RECODE](https://github.com/yusuke-imoto-lab/RECODE)** reduces technical drop-out noise while preserving biological variance and identifies statistically significant genes, enabling Tab 1 PCA to recover a clean maturation trajectory along PC1.

This tutorial uses the synthetic time-course scRNA-seq toy dataset in `data/toy_scrnaseq/` (`Day0`, `Day2`, `Day3`). *(Note: this dataset is synthetically generated solely to illustrate the software workflow; do not draw biological conclusions from it.)*

> **Want to try the GUI right away without running the CLI?**
> If you are using the standalone macOS app (which does not include CLI tools) or simply wish to skip Step 1, jump directly to **Step 2** and load the bundled RECODE-denoised matrix `data/toy_scrnaseq/toy_scrnaseq_recode_denoised.h5ad` (the exact output of Step 1 below).

---

## Prerequisite: Install Preprocessing Dependencies (for Step 1)

Make sure the optional `preprocess` dependencies (`scanpy` and `screcode`) are installed in your virtual environment:

```bash
pip install -e ".[preprocess]"
```

---

## Step 1 — Run `g-prism-qc-recode-10x` on Raw 10x Matrices

`g-prism-qc-recode-10x all` executes three stages in a single command:

1. **Batch concatenation (Scanpy):** Merges one or more `filtered_feature_bc_matrix` directories, prefixing cell barcodes with `<LABEL>_` (e.g. `Day0_`, `Day2_`, `Day3_`) → writes `01_merged_raw.h5ad`.
2. **Quality control & gene filtering (Scanpy):** Excludes low-quality cells, rarely expressed genes, high-gene-count outliers, and high-mitochondrial cells → writes `02_qc_filtered.h5ad`.
3. **Denoising & significant-gene selection (RECODE):** Runs `screcode.RECODE(assay="RNA", solver="full", log_normalize=False)` across all QC-retained genes, saves diagnostic plot `03_recode_report.png` and `03_recode.h5ad`, subsets to `RECODE_significance == "significant"`, and writes the g-PRISM input matrix `04_qc_recode_10x_denoised.h5ad` and/or `.pickle` (plus `preprocess_log.txt`).

> **Why `log_normalize=False`?**
> `g-prism-qc-recode-10x` intentionally outputs denoised raw-scale counts without library-size scaling or log transformation so that library-size scaling (to the median total count) and $\log_2(x + 1)$ transformation are performed consistently inside **g-PRISM Tab 0**.

### Run on the Example Toy Dataset (Default QC Parameters)

The synthetic 10x mtx toy dataset in `data/toy_scrnaseq/raw_10x_mtx/` runs with the standard default QC thresholds and completes in a few seconds:

```bash
g-prism-qc-recode-10x all \
  --batch Day0:data/toy_scrnaseq/raw_10x_mtx/Day0/filtered_feature_bc_matrix \
  --batch Day2:data/toy_scrnaseq/raw_10x_mtx/Day2/filtered_feature_bc_matrix \
  --batch Day3:data/toy_scrnaseq/raw_10x_mtx/Day3/filtered_feature_bc_matrix \
  --outdir output/qc_recode_10x_toy/ \
  --output-format both
```

To preprocess your own 10x dataset, replace the `--batch` paths with your own Cell Ranger `filtered_feature_bc_matrix` directories and adjust QC thresholds if needed:

| Option | Description | Default |
|---|---|---:|
| `--batch <LABEL>:<PATH>` | 10x `filtered_feature_bc_matrix` directory and barcode prefix (repeatable) | *(required)* |
| `--outdir` | Output directory | `output/qc_recode_10x` |
| `--min-genes` | Exclude cells with fewer detected genes (`<` excluded) | `200` |
| `--min-cells` | Exclude genes expressed in fewer cells (`<` excluded) | `3` |
| `--max-genes` | Exclude cells with more detected genes (`>` excluded) | `8500` |
| `--max-pct-mt` | Exclude cells with mitochondrial percentage $\ge$ cutoff | `20.0` |
| `--output-format` | Output format (`pickle`, `h5ad`, or `both`) | `both` |

---

## Step 2 — Tab 0 & Tab 1: Normalization and PC1 Pseudotime in the GUI

Launch `g-prism` and configure the **Input** tab:

1. **Data**:
   - Select **Single-cell RNA-seq**.
   - **Count matrix**: Browse to `output/qc_recode_10x_toy/04_qc_recode_10x_denoised.h5ad` (or `.pickle`), **or** load the pre-generated bundled file `data/toy_scrnaseq/toy_scrnaseq_recode_denoised.h5ad` directly.
   - **Matrix layout**: **Row: cell, Col: gene (default)**.
2. **Preprocessing**:
   - **QC** (`Exclude cells...`, `MT genes >=`) and **Gene filtering** (`Keep genes detected in >=`): Keep **all OFF** *(already performed by `g-prism-qc-recode-10x`)*.
   - **Library size scaling**: Checked (**ON**).
   - **Log transformation**: Checked (**ON**), applying $\log_2(1 + \text{value})$.
   - **Standardization**: Keep **Centering** and **Scaling** before computing PC1 checked (**ON**).
3. **Pseudotime determination**:
   - **Immaturity marker**: `gene7` *(or another decreasing gene: `gene5` or `gene6`)*
   - **Maturity marker**: `gene1` *(or another increasing gene: `gene2` or `gene3`)*
   - Click **▶ Run: Get PC1**, verify that `Day0_` cells lie on the left and `Day2_` / `Day3_` cells progress to the right (enable **Hover Labels** above the plot to inspect cell IDs), and click **Confirm PC1 direction**.

---

## Step 3 — Tab 2: Individual Kinetics Modeling (`CV-MAE`)

Switch to the **Analysis** tab under **Tab2: Individual Kinetics Modeling**:

1. **Gene set**: Click **Browse** and select `data/toy_scrnaseq/toy_keymarkers.txt` (or type `gene1, gene2, gene3, gene4, gene5, gene6, gene7, gene8`).
2. Verify the single-cell RNA-seq defaults:
   - **Model selection**: `CV-MAE`
   - **Max polynomial degree**: `2`
   - **CV folds**: `5`
   - **CV rule**: `None (min error)`
     - *`None (min error)` (default):* Selects the degree $d \in \{0, \dots, d_{\max}\}$ that strictly minimizes the mean CV-MAE across $K$ folds (recommended when $d_{\max} = 2$).
     - *`1-SE rule`:* Selects the smallest degree $d$ whose mean CV-MAE is no more than one standard error above the minimum ($\bar{E}_d \le \bar{E}_{d_{\min}} + \mathrm{SE}_{d_{\min}}$; Hastie, Tibshirani & Friedman, 2009), providing a more conservative choice when exploring larger $d_{\max}$.
   - **Use subsampling**: Unchecked (OFF) *(optional random cell subsampling without replacement for fast exploratory runs on very large datasets)*.
   - **Ignore near-zero points**: Checked (**ON**), **Threshold**: `1.0 %`.
     *(For each gene $j$, points with expression below $(\max_j - \min_j) \times (\text{threshold} / 100)$ are excluded from curve fitting to stabilize trajectories against technical drop-outs; this filter is automatically skipped for any gene where $\ge 30\%$ of cells would be removed.)*
3. Click **▶ Run: Individual Kinetics**.

---

## Step 4 — Tab 3: Global Dynamics Map

Under **Tab3: Global Dynamics Map**:

1. Keep the single-cell default (**Ignore near-zero points**: **ON**, **Threshold**: `1.0 %`) and click **▶ Run: Global Dynamics**.
2. Paste `gene1, gene2, gene3, gene4, gene5, gene6, gene7, gene8` into **Annotation genes** and click **Annotate**.
3. Adjust **Thresholds for trend classification** interactively. Class labels depend on these thresholds; they are not properties of the gene names. A typical starting point on this toy dataset is Significant (Weak) `25`–`50 %`, Transient `90 %`, Linear `10 %`.
4. Adjust **Circle size** if desired, and export figures and CSV tables from the **Export** tab.
