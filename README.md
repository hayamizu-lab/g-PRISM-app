# g-PRISM

**g-PRISM** (*Gene expression dynamics modeling along the PRIncipal trajectory of Stem cell Maturation*) is an interactive GUI and command-line toolkit for modeling gene expression kinetics along a principal maturation trajectory from time-course bulk or single-cell RNA-seq data.

Starting from a count matrix of stem cell-derived maturing cells, g-PRISM determines a 1D maturation pseudotime axis via standardized PCA, fits polynomial kinetic curves for individual genes with principled model selection, and summarizes transcriptome-wide kinetic trends on a 2D **Global Dynamics Map** with interactive 9-class pattern classification.

In addition to the desktop GUI (`g-prism`), g-PRISM provides two command-line utilities:
- **`g-prism-qc-recode-10x`** — Preprocesses raw 10x Genomics Cell Ranger scRNA-seq count matrices (Scanpy quality control + RECODE denoising) into `.h5ad` or `.pickle` format ready for g-PRISM.
- **`g-prism-batch`** — Fits polynomial kinetic curves and exports summary tables and plots across all genes (or a user-specified gene list) from the command line.

![g-PRISM desktop GUI overview](images/gui_overview.png)

---

## Installation

### Standalone macOS App (No Python Required)

macOS users on Apple Silicon can download `g-PRISM-<version>-macos-arm64.zip` from [GitHub Releases](https://github.com/hayamizu-lab/g-PRISM-app/releases), unzip it, and double-click `g-PRISM.app` to launch. Because this build is not Apple-notarized, macOS blocks the very first launch by default: click **Done** on the warning dialog, open **System Settings → Privacy & Security**, scroll down to **Security**, and click **Open Anyway** next to `"g-PRISM" was blocked` (on older macOS versions, right-click `g-PRISM.app` and choose **Open**). From the second launch onward, `g-PRISM.app` opens normally by double-clicking (the initial startup may take ~10 seconds while macOS verifies bundled libraries).

This zip is the desktop GUI only. To use the command-line tools (`g-prism-batch`, `g-prism-qc-recode-10x`), install from source as described below.

### Install from source

**Requirements:** Python 3.10 or later (tested on macOS Apple Silicon; cross-platform via PySide6).

Run the following commands from the root of this repository (if another virtual environment is active, run `deactivate` first):

```bash
# Create and activate a dedicated virtual environment (Python 3.12 recommended)
python3 -m venv venv_gprism
source venv_gprism/bin/activate        # macOS / Linux
# venv_gprism\Scripts\activate         # Windows

# Install g-PRISM (GUI and command-line curve-fitting tool)
pip install -e .

# Optional: install Scanpy and screcode for 10x Genomics scRNA-seq preprocessing
pip install -e ".[preprocess]"
```

### Launching the GUI

```bash
g-prism
```

> If the `g-prism` command is not found on your `PATH`, verify that the virtual environment is activated or run `python -m gprism.gui.app`.

---

## Analysis Workflow

Once **Tab 0** and **Tab 1** are completed and the PC1 pseudotime direction is confirmed, **Tab 2** and **Tab 3** can be run independently in either order.

- **Tab 0 — Data Loading & Preprocessing**
  Loads the count matrix and applies optional cell/gene QC filtering, library-size scaling (rescaling total counts per cell/sample to the median total count), and $\log_2(x + 1)$ transformation.
- **Tab 1 — PC1 Pseudotime Determination**
  Applies gene-wise Z-score standardization (mean 0, unit variance) *exclusively* for PCA so that genes across expression scales contribute equally to the maturation axis, computes PC1 and PC2, orients PC1 from immature (left) to mature (right) using user-specified marker genes, and confirms PC1 coordinates as pseudotime.
  *(Downstream curve fitting in Tab 2 and Tab 3 uses the unstandardized log-transformed expression values from Tab 0 together with the confirmed PC1 pseudotime.)*
- **Tab 2 — Individual Kinetics Modeling**
  For each selected gene, fits a polynomial of degree $d$ along PC1 pseudotime by ordinary least squares (OLS). To select the optimal degree $d$ for each gene, g-PRISM uses different model-selection strategies depending on the data modality (a uniform fixed degree across genes can also be specified):
  - **Bulk RNA-seq:** Minimizes the small-sample corrected AIC (AICc, default $d_{\max} = 5$) with Burnham & Anderson's parsimony rule, $\Delta\text{AICc} \le 2$.
  - **Single-cell RNA-seq:** Minimizes the cross-validation mean absolute error across $K$ folds (CV-MAE, default $d_{\max} = 2$, $K = 5$; an optional one-standard-error rule is also available when exploring larger $d_{\max}$).
- **Tab 3 — Global Dynamics Map & 9-Class Gene Classification**
  Fits a quadratic curve $f_j(x) = a_j x^2 + b_j x + c_j$ to every gene $j$, projects each gene $j$ onto the 2D parameter plane of **average rate of change** $\overline{f'_j}$ versus **acceleration** $a_j$, and classifies all genes into 9 kinetic trend classes using interactive thresholds on the IQR-scaled distance from the origin and the shape ratio $|a_j / \overline{f'_j}|$.

### Supported Formats

- **Inputs:** CSV / TSV (default layout: rows = cells/samples, columns = genes; transposed layout selectable in GUI), pandas DataFrame `.pickle`, and AnnData `.h5ad` (`adata.X`).
  *For raw 10x Genomics Cell Ranger `filtered_feature_bc_matrix` directories, run `g-prism-qc-recode-10x` first to produce a denoised `.h5ad` or `.pickle` file.*
- **Exports (via the Export tab):** Timestamped output directories containing publication-ready PNG figures, CSV result tables (PC1 coordinates, per-gene polynomial fits, or all-gene Global Dynamics metrics and 9-class labels), preprocessed matrices, and plain-text settings/result summaries.

---

## Tutorials & Command-Line Reference

Step-by-step tutorials and command-line documentation are available in [`tutorials/`](tutorials/):

- **[Bulk RNA-seq Tutorial](tutorials/bulk_rnaseq.md)** — Step-by-step GUI tutorial (Tab 0 through Tab 3) reanalyzing published time-course bulk RNA-seq data of hPSC-derived left ventricular cardiomyocyte (hPSC-LV-CM) maturation (Dark et al., 2023; GEO: **GSE203375**; included in `data/hPSC-LV-CM/`).
- **[Single-Cell RNA-seq Tutorial](tutorials/scrnaseq.md)** — Step-by-step guide to preprocessing raw 10x Genomics count matrices with `g-prism-qc-recode-10x` and running the GUI workflow on a synthetic time-course scRNA-seq toy dataset (`data/toy_scrnaseq/`, including both raw 10x mtx inputs and a ready-to-load RECODE-denoised `.h5ad` file).
- **[CLI Reference & FAQ](tutorials/cli_usage.md)** — Command-line usage for fitting polynomial kinetic curves across all genes or a gene list (`g-prism-batch`), `g-prism-qc-recode-10x` options, and troubleshooting FAQ.

---

## Repository Layout

```text
g-PRISM/
├── pyproject.toml                  # Package metadata, dependencies, and CLI entry points
├── LICENSE                         # MIT License
├── README.md                       # Overview and installation guide (this file)
├── packaging/pyinstaller/          # Standalone macOS .app build configuration and license notices
├── tutorials/                      # Step-by-step GUI tutorials and CLI documentation
│   ├── bulk_rnaseq.md
│   ├── scrnaseq.md
│   └── cli_usage.md
├── images/                         # GUI overview and tutorial screenshots
├── data/                           # Example datasets and marker gene lists for tutorials
│   ├── hPSC-LV-CM/                 # Published bulk RNA-seq dataset (Dark et al., 2023; GSE203375)
│   └── toy_scrnaseq/               # Synthetic scRNA-seq toy dataset (10x mtx + RECODE-denoised h5ad)
└── src/gprism/
    ├── configs.py                  # Shared configuration dataclasses
    ├── core/                       # GUI-independent numerical core (tab0, tab1, tab2, tab3, tab2tab3shared)
    ├── io/                         # Matrix loading/writing and Tab 0–3 export helpers
    ├── result_appearance/          # Shared color palettes and figure layout constants
    ├── cli/                        # CLI entry points (tab2batch, qc_recode_10x)
    └── gui/                        # PySide6 desktop GUI (app, controllers, widgets, workers)
```

---

## Citation

If you use g-PRISM in your research, please cite:

> Takumu Maehashi, Yukino Kawai, Si Jing Chen, Yasuo Harada, Takuya Yamamoto, Naoya Takayama, Koji Eto, and Momoko Hayamizu.
> *Characterizing transcriptome dynamics during human iPSC-derived megakaryocyte maturation with g-PRISM: a simple and versatile framework.* (Manuscript in preparation; preprint forthcoming on bioRxiv.)

---

## Related Resources, Contact & License

- **Interactive Results Browser (all-gene kinetics & Global Dynamics Map):** [https://g-prism.hayamizu-lab.jp/](https://g-prism.hayamizu-lab.jp/)
- **Paper Reproduction Code:** [https://github.com/hayamizu-lab/g-PRISM-paper](https://github.com/hayamizu-lab/g-PRISM-paper)
- **Contact:** Momoko Hayamizu (`hayamizu@waseda.jp`)
- **License:** Released under the [MIT License](LICENSE). Copyright (c) 2026 Momoko Hayamizu.
