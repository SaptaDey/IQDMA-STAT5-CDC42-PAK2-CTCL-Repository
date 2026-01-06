#!/usr/bin/env python3
"""
Figure 8.2: Quadrant Enrichment Scatter Plot (4D Bubble)
========================================================
Multi-dimensional concordance visualization with:
- X-axis: Kinome inhibition %
- Y-axis: Hedges' g (proteomics effect size)
- Size: -log10(FDR) (significance)
- Color: Pathway membership
- Shape/Border: Clinical status

Author: Claude Code
Date: 2025-12-30
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from scipy.stats import spearmanr, pearsonr
from pathlib import Path

# Paths
BASE_DIR = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration")
DATA_FILE = BASE_DIR / "analysis/02_concordance_stats/concordance_28kinases.tsv"
OUTPUT_DIR = BASE_DIR / "figures/section8_comprehensive"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Color palettes - UNIFIED across all figures
PATHWAY_COLORS = {
    'JAK_STAT': '#E63946',      # Vibrant red
    'PAK': '#2A9D8F',           # Teal
    'MAPK_ERK': '#E9C46A',      # Gold/amber
    'RTK': '#457B9D',           # Steel blue
    'PI3K_AKT_mTOR': '#9B59B6', # Purple
    'Cell_Cycle': '#F4A261',    # Sandy orange
    'Aurora': '#F77F00',        # Bright orange
    'PKC': '#81B29A',           # Sage green
    'SRC_Family': '#264653',    # Dark slate
    'IKK_NFkB': '#D62828',      # Deep red
    'PIM': '#90BE6D',           # Light green
    'Rho_GTPase': '#577590',    # Blue gray
    'Autophagy': '#6D6875',     # Mauve
}

CLINICAL_MARKERS = {
    'FDA_CTCL': 's',      # Square
    'FDA_Other': 'D',     # Diamond
    'Clinical_Development': '^',  # Triangle
    'Preclinical_CTCL': '*',  # Star
    'Other': 'o',         # Circle
    'Not_Kinase': 'h'     # Hexagon
}

EFFECT_CATEGORY_COLORS = {
    'Definitive': '#8B0000',
    'Strong': '#D62728',
    'Notable': '#FF7F0E',
    'Small': '#1F77B4'
}


def load_data():
    """Load concordance data."""
    df = pd.read_csv(DATA_FILE, sep='\t')
    print(f"Loaded {len(df)} kinases")
    return df


def create_quadrant_scatter(df):
    """Create 4D quadrant enrichment scatter plot."""

    # Filter to kinases with effect sizes
    mask = df['Hedges_g'].notna()
    plot_df = df[mask].copy()

    fig, ax = plt.subplots(figsize=(14, 12))

    # Calculate sizes based on FDR
    plot_df['FDR_safe'] = plot_df['FDR'].fillna(1.0)
    sizes = -np.log10(plot_df['FDR_safe'] + 1e-10) * 80 + 80
    sizes = np.clip(sizes, 80, 600)

    # Plot each pathway
    for pathway in plot_df['Kinome_Pathway'].unique():
        pw_df = plot_df[plot_df['Kinome_Pathway'] == pathway]
        color = PATHWAY_COLORS.get(pathway, '#888888')

        for _, row in pw_df.iterrows():
            marker = CLINICAL_MARKERS.get(row['Clinical_Status'], 'o')
            size = sizes[plot_df['Kinase'] == row['Kinase']].values[0]

            # Edge color by effect category
            edge_color = EFFECT_CATEGORY_COLORS.get(row['Effect_Category'], 'black')

            ax.scatter(row['Kinome_Inhibition_Pct'], row['Hedges_g'],
                      c=color, s=size, marker=marker,
                      edgecolors=edge_color, linewidths=2.5, alpha=0.8,
                      zorder=10)

    # Add kinase labels - LARGE FONT for A4 printing
    for _, row in plot_df.iterrows():
        # Label significant or high-inhibition kinases
        if (row['FDR_safe'] < 0.1 or row['Kinome_Inhibition_Pct'] > 30 or
            np.abs(row['Hedges_g']) > 2):
            offset = (6, 6)
            fontweight = 'bold' if row['FDR_safe'] < 0.05 else 'normal'
            ax.annotate(row['Kinase'],
                       (row['Kinome_Inhibition_Pct'], row['Hedges_g']),
                       fontsize=16, fontweight=fontweight,
                       xytext=offset, textcoords='offset points',
                       alpha=0.9)

    # Quadrant lines and shading
    ax.axhline(0, color='black', linewidth=1.5, alpha=0.8)
    ax.axhline(-0.8, color='gray', linestyle='--', linewidth=1, alpha=0.5)
    ax.axhline(-1.5, color='gray', linestyle=':', linewidth=1, alpha=0.5)
    ax.axvline(30, color='gray', linestyle='--', linewidth=1, alpha=0.5)
    ax.axvline(50, color='gray', linestyle=':', linewidth=1, alpha=0.5)

    # Shade quadrants
    ax.axhspan(-6, 0, xmin=0.375, xmax=1, alpha=0.05, color='green',
               label='Concordant: High Inhib + Downreg')
    ax.axhspan(0, 2, xmin=0, xmax=0.375, alpha=0.05, color='blue',
               label='Concordant: Low Inhib + Stable/Up')
    ax.axhspan(-6, 0, xmin=0, xmax=0.375, alpha=0.05, color='orange',
               label='Discordant: Low Inhib + Downreg')

    # Quadrant labels - LARGE FONT for A4 printing
    ax.text(60, -3, 'CONCORDANT-HIGH\nHigh inhibition\n+ Downregulated',
            fontsize=14, ha='center', va='center', style='italic',
            bbox=dict(boxstyle='round', facecolor='lightgreen', alpha=0.3))

    ax.text(15, 0.8, 'CONCORDANT-LOW\nLow inhibition\n+ Stable/Upregulated',
            fontsize=14, ha='center', va='center', style='italic',
            bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.3))

    ax.text(15, -3, 'DISCORDANT\nLow inhibition but\nDownregulated',
            fontsize=14, ha='center', va='center', style='italic',
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.3))

    # Statistics
    kinome = plot_df['Kinome_Inhibition_Pct'].values
    hedges = plot_df['Hedges_g'].values
    rho, pval = spearmanr(kinome, hedges)
    r, pval_r = pearsonr(kinome, hedges)

    stats_text = (f'Spearman ρ = {rho:.3f} (p={pval:.3e})\n'
                  f'Pearson r = {r:.3f} (p={pval_r:.3e})\n'
                  f'n = {len(plot_df)} kinases')
    ax.text(0.02, 0.02, stats_text, transform=ax.transAxes, fontsize=14,
            verticalalignment='bottom', horizontalalignment='left',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

    # Concordance counts
    concordant_high = len(plot_df[plot_df['Concordance_Category'] == 'Concordant_High'])
    concordant_low = len(plot_df[plot_df['Concordance_Category'] == 'Concordant_Low'])
    discordant = len(plot_df[plot_df['Concordance_Category'] == 'Discordant'])

    count_text = (f'Concordant-High: {concordant_high}\n'
                  f'Concordant-Low: {concordant_low}\n'
                  f'Discordant: {discordant}')
    ax.text(0.98, 0.02, count_text, transform=ax.transAxes, fontsize=14,
            verticalalignment='bottom', horizontalalignment='right',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.9))

    # NO LEGENDS - exported separately as transparent PNGs

    ax.set_xlabel('Kinome Inhibition (%)', fontsize=18, fontweight='bold')
    ax.set_ylabel('Hedges\' g (Proteomics Effect Size)', fontsize=18, fontweight='bold')
    ax.set_title('Kinome-Proteomics Concordance: 4D Quadrant Plot',
                 fontsize=20, fontweight='bold')
    ax.tick_params(axis='both', labelsize=14)

    ax.set_xlim(-5, 80)
    ax.set_ylim(-6, 2)

    # Grid
    ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5)

    plt.tight_layout()
    return fig


def create_effect_category_view(df):
    """Create scatter colored by effect size category."""

    mask = df['Hedges_g'].notna()
    plot_df = df[mask].copy()

    fig, ax = plt.subplots(figsize=(12, 10))

    # Plot by effect category
    for category in ['Definitive', 'Strong', 'Notable', 'Small']:
        cat_df = plot_df[plot_df['Effect_Category'] == category]
        if len(cat_df) > 0:
            color = EFFECT_CATEGORY_COLORS[category]

            # Size by FDR
            sizes = -np.log10(cat_df['FDR'].fillna(1) + 1e-10) * 60 + 60
            sizes = np.clip(sizes, 60, 400)

            ax.scatter(cat_df['Kinome_Inhibition_Pct'], cat_df['Hedges_g'],
                      c=color, s=sizes, alpha=0.7, label=f'{category} (n={len(cat_df)})',
                      edgecolors='black', linewidths=1)

            # Labels
            for _, row in cat_df.iterrows():
                ax.annotate(row['Kinase'],
                           (row['Kinome_Inhibition_Pct'], row['Hedges_g']),
                           fontsize=8, xytext=(3, 3), textcoords='offset points')

    # Reference lines
    ax.axhline(0, color='black', linewidth=1)
    ax.axhline(-0.8, color='gray', linestyle='--', alpha=0.5, label='|g|=0.8 (Notable threshold)')
    ax.axhline(-1.5, color='gray', linestyle=':', alpha=0.5, label='|g|=1.5 (Strong threshold)')
    ax.axhline(-3.0, color='gray', linestyle='-.', alpha=0.5, label='|g|=3.0 (Definitive threshold)')
    ax.axvline(30, color='gray', linestyle='--', alpha=0.3)
    ax.axvline(50, color='gray', linestyle='--', alpha=0.3)

    ax.set_xlabel('Kinome Inhibition (%)', fontsize=12)
    ax.set_ylabel('Hedges\' g', fontsize=12)
    ax.set_title('Concordance by Effect Size Category\n(28-Kinase Union)',
                 fontsize=13, fontweight='bold')
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(True, alpha=0.2)

    ax.set_xlim(-5, 80)
    ax.set_ylim(-6, 2)

    plt.tight_layout()
    return fig


def main():
    """Generate Figure 8.2 visualizations."""
    print("=" * 60)
    print("Figure 8.2: Quadrant Enrichment Scatter (4D Bubble)")
    print("=" * 60)

    df = load_data()

    # Main quadrant scatter
    print("\nGenerating 4D quadrant scatter plot...")
    fig1 = create_quadrant_scatter(df)
    output_path1 = OUTPUT_DIR / "fig_8_2a_quadrant_scatter_4d.png"
    fig1.savefig(output_path1, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path1}")
    plt.close(fig1)

    # Effect category view
    print("\nGenerating effect category scatter...")
    fig2 = create_effect_category_view(df)
    output_path2 = OUTPUT_DIR / "fig_8_2b_effect_category_scatter.png"
    fig2.savefig(output_path2, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path2}")
    plt.close(fig2)

    print("\n" + "=" * 60)
    print("Figure 8.2 generation complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()
