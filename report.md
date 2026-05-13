# PCA on Breast Cancer Gene Expression Data

**Name:** Tanish  
**Dataset:** GSE5325 (Gene Expression Omnibus)  
**Reference:** Ringner, M. "What is principal component analysis?" *Nature Biotechnology*, 26, 303–304 (2008)

---

## 1. Introduction

Breast cancer tumors are classified based on the expression of certain receptors. One important classification is based on estrogen receptor (ER) status: **ER+ (positive)** and **ER- (negative)**. This distinction is critical because ER+ and ER- tumors respond differently to treatments.

In this project, we use **Principal Component Analysis (PCA)** to analyze gene expression data from 105 breast cancer patients and show how PCA can reveal the underlying structure that separates ER+ from ER- tumors using just two genes: **XBP1** and **GATA3**.

## 2. Dataset Description

The data comes from GEO accession [GSE5325](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5325) and consists of:

| File | Description |
|------|-------------|
| `data/class.tsv` | Class labels for 105 patients: 1 (ER+), 0 (ER-) |
| `data/filtered.tsv.gz` | Gene expression matrix (105 patients × 16,174 genes) |
| `data/columns.tsv.gz` | Gene ID to gene name mapping |

- **Total patients:** 105
- **ER+ patients:** 45
- **ER- patients:** 60

Using the `columns.tsv.gz` mapping file, we identified:
- **XBP1** (X-box binding protein 1) → Gene ID **4404**
- **GATA3** (GATA binding protein 3) → Gene ID **4359**

## 3. Methods

### 3.1 Extracting Gene Expression

We extracted the expression values for XBP1 and GATA3 from the complete expression matrix using their gene IDs (4404 and 4359 respectively). This gives us a 105 × 2 matrix where each row is a patient and the two columns are GATA3 and XBP1 expression levels.

### 3.2 PCA Procedure

PCA was performed manually (without using sklearn's PCA) on the 2D data (GATA3, XBP1) using the following steps:

1. **Center the data** by subtracting the mean of each gene across all patients.
2. **Compute the covariance matrix** of the centered 2D data.
3. **Find eigenvalues and eigenvectors** of the covariance matrix.
4. **Sort** eigenvectors by eigenvalues in descending order. The first eigenvector is PC1.
5. **Project** each patient's centered data point onto PC1 by computing the dot product.

The covariance matrix we obtained was:

```
[[2.0587, 1.0972],
 [1.0972, 1.8837]]
```

The eigenvalues were **3.0719** (PC1) and **0.8705** (PC2), meaning PC1 captures **77.9%** of the total variance in the data.

## 4. Results

### 4.1 Figure 1a — Scatter Plot of XBP1 vs GATA3

This scatter plot shows the expression of XBP1 (y-axis) versus GATA3 (x-axis) for all 105 patients. Each point is colored based on ER status:
- **Black squares:** ER- patients
- **Red squares:** ER+ patients

![Figure 1a: XBP1 vs GATA3 scatter plot](./figure_1a.png)

**Observation:** There is a clear trend — ER+ patients tend to have higher expression of both XBP1 and GATA3, and they cluster towards the upper-right of the plot. ER- patients are more spread out and tend to occupy the lower-left region. The two groups show a positive correlation between GATA3 and XBP1 expression, with visible separation between the two classes. This pattern matches Figure 1a from the reference paper.

### 4.2 Figure 1b — PCA Directions on Scatter Plot

This figure shows the same scatter plot as Figure 1a, but with the two principal component directions (PC1 and PC2) drawn as arrows through the data mean. The arrows indicate the directions of maximum and minimum variance found by PCA.

![Figure 1b: PCA directions overlaid on scatter plot](./figure_1b.png)

**Observation:** PC1 points from lower-left to upper-right, which is the direction of maximum variance in the data — this aligns with the axis that best separates ER- from ER+ patients. PC2 is perpendicular to PC1 and captures the remaining variance. Together, these two directions form a new coordinate system that is more meaningful for separating the two tumor types than the original GATA3/XBP1 axes. This matches Figure 1b from the reference paper.

### 4.3 Figure 1c — Projection onto PC1

After performing PCA on the 2D (GATA3, XBP1) data, we projected all 105 points onto PC1. The result is displayed as three 1D strip plots:

1. **All** — All 105 patients shown together
2. **ER-** — Only the 60 ER- patients (black)
3. **ER+** — Only the 45 ER+ patients (red)

![Figure 1c: Projection onto PC1](./figure_1c.png)

**Observation:** When projected onto PC1, the ER- patients cluster on the left (negative values) and ER+ patients cluster on the right (positive values). This shows that PC1 alone is sufficient to largely separate the two tumor types. The separation is not perfect — there is some overlap in the middle — but the overall trend is very clear. This demonstrates the power of PCA in reducing 2D data to 1D while preserving the most important variation (the distinction between ER+ and ER-).

## 5. Discussion

- PCA successfully identified a direction (PC1) in the 2D gene expression space that maximally separates ER+ and ER- breast cancer patients.
- PC1 explains **77.9%** of the variance, indicating that most of the variation in XBP1 and GATA3 expression can be captured by a single direction.
- The positive correlation between XBP1 and GATA3 expression creates a dominant direction of variation that aligns with ER status.
- This analysis demonstrates why PCA is useful: even with just two genes, we can find a 1D representation that meaningfully separates two biologically distinct groups.

## 6. Conclusion

By applying PCA to the expression levels of just two genes (XBP1 and GATA3) across 105 breast cancer patients, we were able to reproduce the key results from Figure 1 of the Nature Biotechnology PCA primer. The scatter plot (Figure 1a) shows visible clustering by ER status, the PCA direction plot (Figure 1b) reveals the principal components that capture the most variance, and the PC1 projection (Figure 1c) confirms that PCA can reduce this 2D data to 1D while preserving the essential distinction between ER+ and ER- tumors.

---

## Code

The complete analysis code is in `pca_analysis.py`. The code uses numpy for PCA (eigendecomposition of covariance matrix), pandas for data loading, and matplotlib for plotting.
