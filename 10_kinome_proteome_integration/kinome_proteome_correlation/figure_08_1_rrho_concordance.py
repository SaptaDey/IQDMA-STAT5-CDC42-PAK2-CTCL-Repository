#!/usr/bin/env python3
"""
Figure 8.1: RRHO-style Concordance Heatmap
==========================================
Rank-Rank Hypergeometric Overlap visualization for kinome-proteomics concordance.

This is a simplified RRHO approach adapted for the 28-kinase dataset,
showing concordance patterns across different threshold combinations.

Author: Claude Code
Date: 2025-12-30
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import hypergeom, spearmanr, pearsonr
from pathlib import Path

# Paths
BASE_DIR = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration")
DATA_FILE = BASE_DIR / "analysis/02_concordance_stats/concordance_28kinases.tsv"
OUTPUT_DIR = BASE_DIR / "figures/section8_comprehensive"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Color schemes
CONCORDANCE_COLORS = {
    'Concordant_High': '#1a9850',  # Green
    'Concordant_Low': '#91bfdb',   # Light blue
    'Discordant': '#d73027'        # Red
}

PATHWAY_COLORS = {
    'PAK': '#E07A5F',
    'MAPK_ERK': '#3D85C6',
    'Cell_Cycle': '#F2CC8F',
    'RTK': '#81B29A',
    'PI3K_AKT_mTOR': '#9B59B6',
    'JAK_STAT': '#E74C3C',
    'Aurora': '#F39C12',
    'SRC_Family': '#1ABC9C',
    'Rho_GTPase': '#34495E'
}


def load_concordance_data():
    """Load the 28-kinase concordance dataset."""
    df = pd.read_csv(DATA_FILE, sep='\t')
    print(f"Loaded {len(df)} kinases from concordance data")
    return df


def compute_rrho_style_matrix(df, kinome_col='Kinome_Inhibition_Pct',
                               proteomics_col='Hedges_g', n_steps=10):
    """
    Compute RRHO-style concordance matrix.

    For each combination of kinome and proteomics thresholds,
    calculate overlap significance using hypergeometric test.
    """
    # Get non-null values
    mask = df[proteomics_col].notna()
    kinome_vals = df.loc[mask, kinome_col].values
    prot_vals = np.abs(df.loc[mask, proteomics_col].values)  # Use absolute effect size

    n = len(kinome_vals)

    # Define threshold ranges
    kinome_thresholds = np.linspace(kinome_vals.min(), kinome_vals.max(), n_steps)
    prot_thresholds = np.linspace(prot_vals.min(), prot_vals.max(), n_steps)

    # Compute overlap matrix
    overlap_matrix = np.zeros((n_steps, n_steps))
    pval_matrix = np.zeros((n_steps, n_steps))

    for i, k_thresh in enumerate(kinome_thresholds):
        for j, p_thresh in enumerate(prot_thresholds):
            # Sets above thresholds
            set1 = set(np.where(kinome_vals >= k_thresh)[0])
            set2 = set(np.where(prot_vals >= p_thresh)[0])

            overlap = len(set1 & set2)
            overlap_matrix[i, j] = overlap

            # Hypergeometric p-value
            if len(set1) > 0 and len(set2) > 0:
                pval = hypergeom.sf(overlap - 1, n, len(set1), len(set2))
                pval_matrix[i, j] = -np.log10(pval + 1e-300)
            else:
                pval_matrix[i, j] = 0

    return pval_matrix, kinome_thresholds, prot_thresholds


def create_rrho_heatmap(df):
    """Create RRHO-style concordance heatmap."""

    # Compute RRHO matrix
    pval_matrix, k_thresh, p_thresh = compute_rrho_style_matrix(df, n_steps=15)

    fig, axes = plt.subplots(1, 2, figsize=(16, 7))

    # Panel A: RRHO Heatmap
    ax1 = axes[0]

    # Create heatmap
    im = ax1.imshow(pval_matrix, cmap='RdYlBu_r', aspect='auto', origin='lower')

    # Add colorbar
    cbar = plt.colorbar(im, ax=ax1, label='-log10(p-value)')

    # Labels
    k_labels = [f'{x:.0f}%' for x in k_thresh[::3]]
    p_labels = [f'{x:.1f}' for x in p_thresh[::3]]

    ax1.set_xticks(np.arange(0, len(p_thresh), 3))
    ax1.set_xticklabels(p_labels, fontsize=9)
    ax1.set_yticks(np.arange(0, len(k_thresh), 3))
    ax1.set_yticklabels(k_labels, fontsize=9)

    ax1.set_xlabel('|Hedges\' g| Threshold', fontsize=12)
    ax1.set_ylabel('Kinome Inhibition % Threshold', fontsize=12)
    ax1.set_title('RRHO Concordance Map\n(Hypergeometric Overlap Significance)',
                  fontsize=13, fontweight='bold')

    # Add quadrant annotations
    ax1.axhline(len(k_thresh)//2, color='white', linestyle='--', linewidth=1, alpha=0.7)
    ax1.axvline(len(p_thresh)//2, color='white', linestyle='--', linewidth=1, alpha=0.7)

    # Panel B: Concordance Scatter with Categories
    ax2 = axes[1]

    # Filter to detected kinases with effect sizes
    mask = df['Hedges_g'].notna()
    plot_df = df[mask].copy()

    # Scatter by concordance category
    for cat, color in CONCORDANCE_COLORS.items():
        cat_df = plot_df[plot_df['Concordance_Category'] == cat]
        if len(cat_df) > 0:
            sizes = 100 + np.abs(cat_df['Hedges_g']) * 50
            ax2.scatter(cat_df['Kinome_Inhibition_Pct'],
                       np.abs(cat_df['Hedges_g']),
                       c=color, s=sizes, alpha=0.7,
                       label=f'{cat} (n={len(cat_df)})',
                       edgecolors='black', linewidths=0.5)

            # Add labels for key kinases
            for _, row in cat_df.iterrows():
                if row['Kinome_Inhibition_Pct'] > 40 or np.abs(row['Hedges_g']) > 2:
                    ax2.annotate(row['Kinase'],
                                (row['Kinome_Inhibition_Pct'], np.abs(row['Hedges_g'])),
                                fontsize=8, fontweight='bold',
                                xytext=(5, 5), textcoords='offset points')

    # Add threshold lines (matching RRHO quadrants)
    ax2.axhline(0.8, color='gray', linestyle='--', alpha=0.5, label='|g|=0.8 (Notable)')
    ax2.axhline(1.5, color='gray', linestyle=':', alpha=0.5, label='|g|=1.5 (Strong)')
    ax2.axvline(30, color='gray', linestyle='--', alpha=0.5)

    # Correlation statistics
    kinome = plot_df['Kinome_Inhibition_Pct'].values
    hedges = np.abs(plot_df['Hedges_g'].values)
    rho, pval = spearmanr(kinome, hedges)

    textstr = f'Spearman ρ = {rho:.3f}\np = {pval:.3e}\nn = {len(plot_df)}'
    ax2.text(0.95, 0.95, textstr, transform=ax2.transAxes, fontsize=10,
             verticalalignment='top', horizontalalignment='right',
             bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

    ax2.set_xlabel('Kinome Inhibition (%)', fontsize=12)
    ax2.set_ylabel('|Hedges\' g| (Effect Size)', fontsize=12)
    ax2.set_title('Concordance by Category\n(28-Kinase Union)',
                  fontsize=13, fontweight='bold')
    ax2.legend(loc='upper left', fontsize=9)
    ax2.set_xlim(-5, 80)
    ax2.set_ylim(-0.2, 6)

    plt.tight_layout()
    return fig


def create_concordance_matrix_heatmap(df):
    """Create kinase-by-kinase concordance matrix."""

    # Filter to detected kinases
    mask = df['Hedges_g'].notna()
    plot_df = df[mask].copy().sort_values('Kinome_Inhibition_Pct', ascending=False)

    fig, ax = plt.subplots(figsize=(14, 10))

    # Create data matrix for heatmap
    # Rows: kinases, Columns: metrics
    metrics = ['Kinome_Inhibition_Pct', 'Hedges_g', 'logFC']

    # Normalize metrics to 0-1 scale for visualization
    matrix_data = []
    kinases = []

    for _, row in plot_df.iterrows():
        kinases.append(row['Kinase'])
        row_data = [
            row['Kinome_Inhibition_Pct'] / 100,  # Normalize to 0-1
            -row['Hedges_g'] / 5 if pd.notna(row['Hedges_g']) else 0,  # Normalize and invert
            -row['logFC'] if pd.notna(row['logFC']) else 0  # Invert (negative = downregulated)
        ]
        matrix_data.append(row_data)

    matrix_df = pd.DataFrame(matrix_data,
                             index=kinases,
                             columns=['Kinome\nInhibition', 'Hedges\' g\n(inverted)', 'logFC\n(inverted)'])

    # Create heatmap
    sns.heatmap(matrix_df, cmap='RdBu_r', center=0,
                annot=False, linewidths=0.5,
                cbar_kws={'label': 'Normalized Score'},
                ax=ax)

    # Color kinase names by concordance category
    concordance_map = dict(zip(plot_df['Kinase'], plot_df['Concordance_Category']))

    for idx, label in enumerate(ax.get_yticklabels()):
        kinase = label.get_text()
        cat = concordance_map.get(kinase, 'Unknown')
        color = CONCORDANCE_COLORS.get(cat, 'black')
        label.set_color(color)
        label.set_fontweight('bold')

    ax.set_title('Kinome-Proteomics Concordance Matrix\n(28 Detected Kinases)',
                 fontsize=14, fontweight='bold')

    # Add legend for concordance colors
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=color, label=cat)
                       for cat, color in CONCORDANCE_COLORS.items()]
    ax.legend(handles=legend_elements, loc='upper left',
              bbox_to_anchor=(1.15, 1), title='Concordance')

    plt.tight_layout()
    return fig


def main():
    """Generate all Figure 8.1 visualizations."""
    print("=" * 60)
    print("Figure 8.1: RRHO Concordance Heatmap")
    print("=" * 60)

    # Load data
    df = load_concordance_data()

    # Create RRHO heatmap
    print("\nGenerating RRHO concordance heatmap...")
    fig1 = create_rrho_heatmap(df)
    output_path1 = OUTPUT_DIR / "fig_8_1a_rrho_concordance.png"
    fig1.savefig(output_path1, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path1}")
    plt.close(fig1)

    # Create concordance matrix
    print("\nGenerating concordance matrix heatmap...")
    fig2 = create_concordance_matrix_heatmap(df)
    output_path2 = OUTPUT_DIR / "fig_8_1b_concordance_matrix.png"
    fig2.savefig(output_path2, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path2}")
    plt.close(fig2)

    print("\n" + "=" * 60)
    print("Figure 8.1 generation complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()
