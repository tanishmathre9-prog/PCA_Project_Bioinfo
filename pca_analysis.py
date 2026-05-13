"""
PCA Analysis on Breast Cancer Gene Expression Data (GSE5325)
============================================================
This script reproduces Figure 1a and Figure 1c from the Nature Biotechnology
PCA Primer paper using gene expression data from 105 breast cancer patients.

Figure 1a: Scatter plot of XBP1 vs GATA3 expression, colored by ER status
Figure 1c: 1-D projection of these 2-D points onto PC1
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend for saving plots


# ============================================================
# Step 1: Load the data
# ============================================================

# Load class labels (1 = ER+, 0 = ER-)
labels = pd.read_csv('data/class.tsv', header=None, names=['class'])
print(f"Number of patients: {len(labels)}")
print(f"ER+ patients: {(labels['class'] == 1).sum()}")
print(f"ER- patients: {(labels['class'] == 0).sum()}")

# Load gene expression matrix
# Header row contains gene IDs, each row is a patient
expression = pd.read_csv('data/filtered.tsv.gz', sep='\t', compression='gzip')

# Clean column names (remove extra whitespace)
expression.columns = expression.columns.str.strip()
print(f"\nExpression matrix shape: {expression.shape}")
print(f"(rows=patients, columns=genes)")


# ============================================================
# Step 2: Extract XBP1 and GATA3 expression values
# ============================================================

# From the columns.tsv.gz mapping file:
# Gene ID 4404 -> XBP1 (X-box binding protein 1)
# Gene ID 4359 -> GATA3 (GATA binding protein 3)

xbp1 = expression['4404'].values
gata3 = expression['4359'].values
class_labels = labels['class'].values

print(f"\nXBP1 expression range: [{xbp1.min():.4f}, {xbp1.max():.4f}]")
print(f"GATA3 expression range: [{gata3.min():.4f}, {gata3.max():.4f}]")


# ============================================================
# Step 3: Figure 1a - Scatter plot of XBP1 vs GATA3
# ============================================================

fig1, ax1 = plt.subplots(figsize=(6, 5))

# Separate ER+ and ER- patients
er_pos = class_labels == 1
er_neg = class_labels == 0

# Plot ER- first (black), then ER+ (red) to match the paper
ax1.scatter(gata3[er_neg], xbp1[er_neg], c='black', s=30, marker='s',
            label='ER- (class 0)', zorder=2)
ax1.scatter(gata3[er_pos], xbp1[er_pos], c='red', s=30, marker='s',
            label='ER+ (class 1)', zorder=3)

ax1.set_xlabel('GATA3', fontsize=13, fontstyle='italic')
ax1.set_ylabel('XBP1', fontsize=13, fontstyle='italic')
ax1.set_title('Figure 1a: XBP1 vs GATA3 Expression', fontsize=14, fontweight='bold')
ax1.legend(fontsize=10)
ax1.grid(False)
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)

fig1.tight_layout()
fig1.savefig('figure_1a.png', dpi=150, bbox_inches='tight')
print("\nFigure 1a saved as 'figure_1a.png'")


# ============================================================
# Step 4: PCA on the 2D data (XBP1, GATA3)
# ============================================================

# Create the 2D data matrix (GATA3 as x, XBP1 as y)
data_2d = np.column_stack([gata3, xbp1])

# Center the data (subtract mean)
mean_vec = data_2d.mean(axis=0)
data_centered = data_2d - mean_vec

# Compute covariance matrix
cov_matrix = np.cov(data_centered.T)
print(f"\nCovariance matrix:\n{cov_matrix}")

# Compute eigenvalues and eigenvectors
eigenvalues, eigenvectors = np.linalg.eigh(cov_matrix)

# Sort by eigenvalue in descending order
idx = np.argsort(eigenvalues)[::-1]
eigenvalues = eigenvalues[idx]
eigenvectors = eigenvectors[:, idx]

pc1_direction = eigenvectors[:, 0]  # first principal component
pc2_direction = eigenvectors[:, 1]  # second principal component

# Flip PC1 sign so ER+ projects to the right (positive), matching the paper
# (Eigenvectors have arbitrary sign in PCA)
pc1_direction = -pc1_direction

print(f"\nPC1 direction: {pc1_direction}")
print(f"PC2 direction: {pc2_direction}")
print(f"Eigenvalues: {eigenvalues}")
print(f"Variance explained by PC1: {eigenvalues[0]/eigenvalues.sum()*100:.1f}%")


# ============================================================
# Step 4b: Figure 1b - Scatter plot with PC1 and PC2 directions
# ============================================================

fig1b, ax1b = plt.subplots(figsize=(6, 5))

# Plot the same scatter as Figure 1a
ax1b.scatter(gata3[er_neg], xbp1[er_neg], c='black', s=30, marker='s', zorder=2)
ax1b.scatter(gata3[er_pos], xbp1[er_pos], c='red', s=30, marker='s', zorder=3)

# Draw PC1 and PC2 direction lines through the mean
# Scale the arrows so they span a good portion of the plot
scale = 3.5

# PC1 line (draw a full line across the plot through the mean)
ax1b.annotate('', xy=(mean_vec[0] + scale * pc1_direction[0],
                      mean_vec[1] + scale * pc1_direction[1]),
              xytext=(mean_vec[0] - scale * pc1_direction[0],
                      mean_vec[1] - scale * pc1_direction[1]),
              arrowprops=dict(arrowstyle='->', lw=1.5, color='black'))
ax1b.annotate('PC1', xy=(mean_vec[0] + scale * pc1_direction[0] + 0.15,
                          mean_vec[1] + scale * pc1_direction[1] + 0.15),
              fontsize=12, fontweight='bold')

# PC2 line
ax1b.annotate('', xy=(mean_vec[0] + scale * pc2_direction[0],
                      mean_vec[1] + scale * pc2_direction[1]),
              xytext=(mean_vec[0] - scale * pc2_direction[0],
                      mean_vec[1] - scale * pc2_direction[1]),
              arrowprops=dict(arrowstyle='->', lw=1.5, color='black'))
ax1b.annotate('PC2', xy=(mean_vec[0] + scale * pc2_direction[0] + 0.15,
                          mean_vec[1] + scale * pc2_direction[1] + 0.15),
              fontsize=12, fontweight='bold')

ax1b.set_xlabel('GATA3', fontsize=13, fontstyle='italic')
ax1b.set_ylabel('XBP1', fontsize=13, fontstyle='italic')
ax1b.set_title('Figure 1b: PCA Directions on Scatter Plot', fontsize=14, fontweight='bold')
ax1b.grid(False)
ax1b.spines['top'].set_visible(False)
ax1b.spines['right'].set_visible(False)

fig1b.tight_layout()
fig1b.savefig('figure_1b.png', dpi=150, bbox_inches='tight')
print("\nFigure 1b saved as 'figure_1b.png'")


# ============================================================
# Step 5: Project onto PC1
# ============================================================

# Project centered 2D data onto PC1
projections_pc1 = data_centered @ pc1_direction

print(f"\nPC1 projection range: [{projections_pc1.min():.4f}, {projections_pc1.max():.4f}]")


# ============================================================
# Step 6: Figure 1c - 1D Projection onto PC1
# ============================================================

fig2, axes = plt.subplots(3, 1, figsize=(8, 4), sharex=True,
                           gridspec_kw={'hspace': 0.3})

# Row 1: All patients
ax_all = axes[0]
ax_all.scatter(projections_pc1[er_neg], [0]*er_neg.sum(), c='black',
               s=30, marker='s', zorder=2)
ax_all.scatter(projections_pc1[er_pos], [0]*er_pos.sum(), c='red',
               s=30, marker='s', zorder=3)
ax_all.set_ylabel('All', fontsize=12, fontweight='bold')
ax_all.set_yticks([])
ax_all.axhline(y=0, color='gray', linewidth=0.5, linestyle='-')
ax_all.spines['top'].set_visible(False)
ax_all.spines['right'].set_visible(False)
ax_all.spines['left'].set_visible(False)

# Row 2: ER- patients only
ax_neg = axes[1]
ax_neg.scatter(projections_pc1[er_neg], [0]*er_neg.sum(), c='black',
               s=30, marker='s', zorder=2)
ax_neg.set_ylabel('ER$^-$', fontsize=12, fontweight='bold')
ax_neg.set_yticks([])
ax_neg.axhline(y=0, color='gray', linewidth=0.5, linestyle='-')
ax_neg.spines['top'].set_visible(False)
ax_neg.spines['right'].set_visible(False)
ax_neg.spines['left'].set_visible(False)

# Row 3: ER+ patients only
ax_pos = axes[2]
ax_pos.scatter(projections_pc1[er_pos], [0]*er_pos.sum(), c='red',
               s=30, marker='s', zorder=3)
ax_pos.set_ylabel('ER$^+$', fontsize=12, fontweight='bold')
ax_pos.set_yticks([])
ax_pos.axhline(y=0, color='gray', linewidth=0.5, linestyle='-')
ax_pos.spines['top'].set_visible(False)
ax_pos.spines['right'].set_visible(False)
ax_pos.spines['left'].set_visible(False)
ax_pos.set_xlabel('Projection onto PC1', fontsize=13)

fig2.suptitle('Figure 1c: Projection onto PC1', fontsize=14, fontweight='bold', y=1.02)
fig2.tight_layout()
fig2.savefig('figure_1c.png', dpi=150, bbox_inches='tight')
print("Figure 1c saved as 'figure_1c.png'")

print("\n=== Analysis Complete! ===")
