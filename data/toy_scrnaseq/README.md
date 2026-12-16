# Synthetic Single-Cell RNA-seq Toy Dataset

This directory contains a **synthetic** time-course single-cell RNA-seq dataset simulating stem cell maturation across three sampling days (`Day0`, `Day2`, `Day3`). It is provided solely for testing the **g-PRISM** preprocessing CLI (`g-prism-qc-recode-10x`) and desktop GUI (`g-prism`); **do not use it for biological conclusions**.

## Contents

- `raw_10x_mtx/` — Simulated 10x Genomics Cell Ranger v3 `filtered_feature_bc_matrix` directories (`Day0`, `Day2`, `Day3`; 616 cells × 800 genes total, including a small number of low-UMI and high-mitochondrial cells so default QC filters operate as on real data).
- `toy_scrnaseq_recode_denoised.h5ad` — The exact denoised output (`04_qc_recode_10x_denoised.h5ad`; 600 cells × 683 RECODE-significant genes) produced by running `g-prism-qc-recode-10x all` with default QC parameters on `raw_10x_mtx/`. Users who want to try the GUI directly (including standalone macOS app users without Python) can load this file straight into **Tab 0**.
- `toy_keymarkers.txt` — Single-line comma-separated list of eight tutorial genes (`gene1`–`gene8`) for **Tab 2** / **Tab 3**.

Non-mitochondrial genes are named `gene1`, `gene2`, … . Mitochondrial genes keep the `MT-` prefix so Scanpy QC can detect them.

`gene1`–`gene8` sit in distinct regions of the Global Dynamics Map (increasing vs decreasing; near-linear vs curved vs hill/valley). Their 9-class labels are **not** fixed: they depend on the Method B thresholds you set in Tab 3. With a typical choice such as Significant (Weak) 25–50%, Transient 90%, Linear 10%, they occupy eight different non-weak sectors, which is useful for exploring Tab 2 curves and Tab 3 annotation. For Tab 1, use an increasing gene (`gene1`, `gene2`, or `gene3`) as the maturity marker and a decreasing gene (`gene5`, `gene6`, or `gene7`) as the immaturity marker.

## Usage

See [`tutorials/scrnaseq.md`](../../tutorials/scrnaseq.md) for the step-by-step preprocessing and GUI workflow.
