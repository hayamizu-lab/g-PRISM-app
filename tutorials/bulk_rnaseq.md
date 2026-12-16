# Bulk RNA-seq Tutorial (hPSC-LV-CM Maturation)

This tutorial provides a step-by-step guide to analyzing time-course bulk RNA-seq data in the **g-PRISM** GUI—from matrix loading and PC1 pseudotime determination to individual gene kinetics modeling, Global Dynamics Map visualization, and result export—without any external preprocessing tools.

## Dataset Overview

We reanalyze published time-course bulk RNA-seq data from **Dark et al. (2023)** (GEO accession **GSE203375**), provided in `data/hPSC-LV-CM/GSE203375_norm_counts_TPM.csv`. The dataset profiles human pluripotent stem cell-derived left ventricular cardiomyocytes (hPSC-LV-CM) from Day 0 to Day 60 of maturation. Starting from the NCBI-generated TPM matrix (51 samples × 16,383 genes), one outlier sample (`H9.h32.d60`) was excluded during quality control, yielding **50 samples × 16,383 genes**.

Launch the GUI from the repository root:

```bash
g-prism
```

---

## Step 1 — Tab 0: Data Loading & Preprocessing

In the left **Input** tab:

1. **Data**: Select **Bulk RNA-seq**.
2. **Count matrix**: Click **Browse** and select `data/hPSC-LV-CM/GSE203375_norm_counts_TPM.csv`.
3. **Matrix layout**: Keep the default **Row: cell, Col: gene (default)** (50 sample rows × 16,383 gene columns).
4. **Preprocessing**: Keep the default settings for bulk RNA-seq:
   - **Gene filtering**: Unchecked (OFF).
   - **Equalize total expression per sample**: Checked (**ON**).
     *(Although the input values are TPMs, the NCBI-generated gene table does not span every transcript, so per-sample sums are not identical. Rescaling each sample to the median total count makes expression levels comparable across samples.)*
   - **Log transformation**: Checked (**ON**), applying $\log_2(1 + \text{value})$.
   - **Standardization**: Keep both **Centering (subtract mean) before computing PC1** and **Scaling (divide by s.d.) before computing PC1** checked (**ON**).
     *(Z-score standardization is applied only when computing PCA in Tab 1; Tab 2 and Tab 3 fit curves directly to the log-transformed expression values from Tab 0.)*
   - **Random sampling**: Unchecked (OFF).

---

## Step 2 — Tab 1: PC1 Pseudotime Determination

Still in the **Input** tab, under **Pseudotime determination**:

1. Enter an **Immaturity marker** (expected to decrease during maturation) and/or a **Maturity marker** (expected to increase during maturation):
   - **Immaturity marker**: `HMGA1` *(pluripotency markers such as `POU5F1`, `SOX2`, or `NANOG` also work)*
   - **Maturity marker**: `TNNT2` *(cardiomyocyte maturation marker)*
2. Click **▶ Run: Get PC1**.
   - g-PRISM standardizes each gene across samples, runs PCA, and displays side-by-side PCA plots colored by the two markers.
   - PC1 orientation is inferred automatically so that immature samples appear on the **left** and mature samples appear on the **right** (negatively correlated with the immaturity marker and positively correlated with the maturity marker).
   - Hovering over points (when sample-ID hover is enabled above the plot) lets you verify that Day 0 samples lie on the left.

   > **Expected result:** `PC1: 30.8%` variance explained, `PC2: 11.4%` variance explained (50 samples / 16,383 genes).

   ![Tab 1 PCA view for hPSC-LV-CM](../images/tutorial_tab1.png)

3. Verify the orientation and click **Confirm PC1 direction**:
   - If the inferred horizontal direction does not match biological expectations, re-check your marker choice or click **⇄ Horizontal Flip** before confirming.
   - **⇅ Vertical Flip** only mirrors PC2 for visual convenience; it has no effect on PC1 coordinates or any downstream results in Tab 2 or Tab 3.
   - Once **Confirm PC1 direction** is clicked, the **Analysis** tab is unlocked, allowing you to run Tab 2 and Tab 3 in any order.

---

## Step 3 — Tab 2: Individual Kinetics Modeling

Switch to the left **Analysis** tab and locate **Tab2: Individual Kinetics Modeling**:

1. **Gene set**: Enter gene symbols (comma- or newline-separated) or click **Browse** and load `data/hPSC-LV-CM/GSE203375_norm_counts_TPM_markers_validonly.txt`.
2. Verify the bulk RNA-seq defaults:
   - **Model selection**: `AICc`
   - **Max polynomial degree**: `5`
   - **Allow AICc diff ≤**: `2` *(Burnham & Anderson's parsimony rule: selects the smallest degree $d \in \{0, \dots, 5\}$ within 2 AICc units of the minimum)*
   - **Use subsampling**: Unchecked (OFF)
   - **Ignore near-zero points**: Unchecked (OFF)
3. Click **▶ Run: Individual Kinetics**.
   - Fitted polynomial curves for each gene are displayed in the **2: Individual Kinetics Modeling** tab on the right (use the search box at the top to jump to any gene).
   - Under **Adjust appearance**, you can fix a shared Y-axis range across panels or toggle curve overlays on and off in real time.

   ![Tab 2 individual kinetics view for hPSC-LV-CM](../images/tutorial_tab2.png)

---

## Step 4 — Tab 3: Global Dynamics Map

In the **Analysis** tab, scroll down to **Tab3: Global Dynamics Map**:

1. Keep the bulk RNA-seq default (**Ignore near-zero points**: OFF) and click **▶ Run: Global Dynamics**.
   - g-PRISM fits a quadratic polynomial $f_j(x) = a_j x^2 + b_j x + c_j$ to every gene $j$ (all 16,383 genes) and plots each gene $j$ in the 2D parameter plane of **average rate of change** $\overline{f'_j}$ (horizontal axis) versus **acceleration** $a_j$ (vertical axis).
2. **Annotate genes of interest**: Paste marker names (e.g. `SOX2, NANOG, POU5F1, TBXT, MSX1, GATA4, TNNT2, NKX2-5, HMGA1`) into **Annotation genes** and click **Annotate**.
3. **Interactive appearance & classification controls** (updated immediately without refitting):
   - **Thresholds for trend classification** (Method B, Circular):
     - `Significant: Distance from the origin > bottom` (default `10.0 %`): Genes at or below this IQR-scaled distance percentile are assigned to **Weak trend**.
     - `Transient: |a / avg_rate| > bottom` (default `90.0 %`): Non-weak genes above this shape-ratio percentile are classified as **Transient increase** (hill-shaped, with $a_j < 0$) or **Transient decrease** (valley-shaped, with $a_j > 0$).
     - `Linear: |a / avg_rate| < bottom` (default `10.0 %`): Non-weak genes below this shape-ratio percentile are classified as **Linear increase** or **Linear decrease**.
   - **Circle size**: Enlarges the top variable genes (`Highlight top`, default `5.0 %`) with marker area proportional to the expression percentile range (`area ∝ range`, default `P0` to `P100`). Circle sizing is purely visual and independent of the 9-class assignment.

> **Expected 9-class counts** (all 16,383 genes at default thresholds `10%` / `90%` / `10%`):
>
> | Class | Genes |
> |---|---:|
> | Accelerated decrease | 3,189 |
> | Decelerated increase | 3,169 |
> | Accelerated increase | 2,832 |
> | Decelerated decrease | 2,604 |
> | Weak trend | 1,639 |
> | Transient increase | 1,011 |
> | Linear decrease | 778 |
> | Linear increase | 697 |
> | Transient decrease | 464 |
> | **Total** | **16,383** |

![Tab 3 Global Dynamics Map view for hPSC-LV-CM](../images/tutorial_tab3.png)

---

## Step 5 — Exporting Results

Switch to the left **Export** tab, choose the items you want to save (preprocessed matrix, PCA plots and PC1 coordinates CSV, individual gene curve PNGs and CSV, Global Dynamics Map PNG and CSV, plus settings/results `.txt` summaries), select an output directory, and click **Export**. All files are written into a new timestamped folder (`<stem>_<YYYYMMDD_HHMMSS>/`) organized by stage (`tab0_preprocessing/`, `tab1_pca/`, `tab2_individual_kinetics/`, `tab3_global_dynamics/`).
