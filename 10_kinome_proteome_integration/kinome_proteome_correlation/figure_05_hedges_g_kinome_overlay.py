#!/usr/bin/env python3
"""
Figure 05: Hedges' g Effect Size Plot with Kinome Overlay
PXD035699 IQDMA-SeAx Proteomics Project

Data Source: fig_9_6_effect_size_statistics.tsv (QRILC Hedges' g) + kinome_screen_data.tsv
Data Status: MUST USE QRILC-based Hedges' g data
Biological Question: Which kinases show significant effect sizes in proteomics response to IQDMA?

Visual Design (MANDATORY):
  - Y-axis: Hedges' g (Effect Size) with SymLog scale (linear near 0, logarithmic at extremes)
  - X-axis: -Log₁₀(FDR)
  - Background: All 6,123 proteins colored by effect size category
  - Overlay: 28 detected kinases highlighted (by pathway color)
  - Threshold lines: Horizontal dashed lines at |g| = 0.8 (Notable), 1.5 (Strong), 3.0 (Definitive)

Reference: Visualization_30112025/09_validation_comparison/fig_9_6_hedges_g_10uM.png
NOTE: This is NOT a standard volcano plot (logFC vs -log10FDR). It uses Hedges' g with SymLog scale.
"""

import os
import warnings
warnings.filterwarnings('ignore')

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.scale import SymmetricalLogScale
import matplotlib.patches as mpatches

# Configuration
BASE_DIR = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration"
PROTEOMICS_FILE = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/Visualization_30112025/09_validation_comparison/fig_9_6_effect_size_statistics.tsv"
KINOME_FILE = f"{BASE_DIR}/data/raw/kinome_screen_data.tsv"
KINASE_UNION_FILE = f"{BASE_DIR}/data/processed/kinome_28kinase_union.tsv"
OUTPUT_DIR = f"{BASE_DIR}/figures"
DPI = 300

# Pathway colors (consistent with other figures)
PATHWAY_COLORS = {
    'JAK_STAT': '#E41A1C',
    'PAK': '#377EB8',
    'MAPK_ERK': '#4DAF4A',
    'RTK': '#984EA3',
    'PI3K_AKT_mTOR': '#FF7F00',
    'Cell_Cycle': '#FFFF33',
    'Aurora': '#A65628',
    'PKC': '#F781BF',
    'IKK_NFkB': '#999999',
    'PIM': '#66C2A5',
    'SRC_Family': '#FC8D62',
    'Rho_GTPase': '#8DA0CB',
    'Autophagy': '#E78AC3'
}

# Effect size category colors
EFFECT_COLORS = {
    'Definitive': '#8B0000',  # Dark red (|g| >= 3.0)
    'Strong': '#D62728',       # Red (|g| >= 1.5)
    'Notable': '#FF7F0E',      # Orange (|g| >= 0.8)
    'Small': '#1F77B4',        # Blue (|g| < 0.8)
    'NS': '#CCCCCC'            # Gray (not significant)
}


def categorize_effect_size(hedges_g):
    """Categorize effect size based on Hedges' g magnitude ONLY (regardless of FDR)."""
    if pd.isna(hedges_g):
        return 'Small'

    abs_g = abs(hedges_g)

    if abs_g >= 3.0:
        return 'Definitive'
    elif abs_g >= 1.5:
        return 'Strong'
    elif abs_g >= 0.8:
        return 'Notable'
    else:
        return 'Small'


def create_hedges_g_kinome_overlay():
    """
    Figure 5: Hedges' g Effect Size Plot with Kinome Overlay
    Uses SymLog scale on Y-axis for Hedges' g values.
    """
    print("\nCreating Figure 5: Hedges' g with Kinome Overlay...")

    # Load proteomics data (QRILC Hedges' g)
    proteomics = pd.read_csv(PROTEOMICS_FILE, sep='\t')
    proteomics_10um = proteomics[proteomics['Dose'] == '10uM'].copy()
    print(f"  Loaded {len(proteomics_10um)} proteins at 10uM")

    # Load kinome data
    kinome = pd.read_csv(KINOME_FILE, sep='\t')
    print(f"  Loaded {len(kinome)} kinases from kinome screen")

    # Load 28-kinase union (detected kinases with Hedges' g)
    kinase_union = pd.read_csv(KINASE_UNION_FILE, sep='\t')
    detected_kinases = kinase_union[kinase_union['Detection_Source'] != 'Not_Detected'].copy()
    print(f"  Loaded {len(detected_kinases)} detected kinases")

    # Prepare proteomics data
    proteomics_10um['neg_log10_FDR'] = -np.log10(proteomics_10um['FDR'].clip(lower=1e-300))
    proteomics_10um['Effect_Category'] = proteomics_10um['Hedges_g'].apply(categorize_effect_size)

    # Create figure
    fig, ax = plt.subplots(figsize=(12, 10))

    # Plot ALL proteins by Hedges' g effect category (regardless of FDR)
    category_order = ['Small', 'Notable', 'Strong', 'Definitive']

    for category in category_order:
        cat_data = proteomics_10um[proteomics_10um['Effect_Category'] == category]
        if len(cat_data) > 0:
            alpha = 0.4 if category == 'Small' else 0.6
            size = 4 if category == 'Small' else 8  # Reduced bubble size
            ax.scatter(cat_data['neg_log10_FDR'], cat_data['Hedges_g'],
                      c=EFFECT_COLORS[category], s=size, alpha=alpha,
                      label=f'{category} (n={len(cat_data)})', zorder=1)

    # Overlay detected kinases with pathway coloring
    for idx, row in detected_kinases.iterrows():
        kinase = row['Kinase']
        hedges_g = row['Hedges_g']
        fdr = row['FDR']
        pathway = row['Kinome_Pathway']
        inhibition = row['Kinome_Inhibition_Pct']

        if pd.isna(hedges_g) or pd.isna(fdr):
            continue

        neg_log10_fdr = -np.log10(max(fdr, 1e-300))

        # Size by inhibition percent (reduced for better visibility)
        size = 60 + inhibition * 2

        ax.scatter(neg_log10_fdr, hedges_g,
                  c=PATHWAY_COLORS.get(pathway, '#333333'),
                  s=size, alpha=0.9,
                  edgecolors='black', linewidths=1.5,
                  zorder=5)

        # Label kinase
        ax.annotate(kinase,
                   xy=(neg_log10_fdr, hedges_g),
                   xytext=(5, 5), textcoords='offset points',
                   fontsize=8, fontweight='bold',
                   color='black')

    # Set SymLog scale for Y-axis (linear near 0, logarithmic at extremes)
    ax.set_yscale('symlog', linthresh=2)

    # Add threshold lines (orange color to match reference)
    thresholds = [
        (0.8, 'Notable (|g|≥0.8)', '#FF7F0E'),
        (1.5, 'Strong (|g|≥1.5)', '#D62728'),
        (3.0, 'Definitive (|g|≥3.0)', '#8B0000')
    ]

    for thresh, label, color in thresholds:
        ax.axhline(y=thresh, color=color, linestyle='--', alpha=0.7, linewidth=1.5)
        ax.axhline(y=-thresh, color=color, linestyle='--', alpha=0.7, linewidth=1.5)
        # Add label on right side
        ax.text(ax.get_xlim()[1] * 0.95, thresh * 1.1, label, fontsize=7,
               color=color, ha='right', va='bottom')

    # Add FDR threshold line
    ax.axvline(x=-np.log10(0.05), color='gray', linestyle='--', alpha=0.5,
               label='FDR = 0.05')

    # Formatting
    ax.set_xlabel('-Log₁₀(FDR)', fontsize=12, fontweight='bold')
    ax.set_ylabel("Hedges' g (Effect Size)", fontsize=12, fontweight='bold')
    ax.set_title("Effect Size Analysis: 10µM IQDMA vs Vehicle\nHedges' g with SymLog Scale + Kinome Overlay",
                fontsize=14, fontweight='bold')

    # Set axis limits
    ax.set_xlim(-0.5, max(proteomics_10um['neg_log10_FDR']) * 1.05)

    # Add text box with thresholds
    textstr = "Effect Size Thresholds:\n  Notable: |g| ≥ 0.8\n  Strong: |g| ≥ 1.5\n  Definitive: |g| ≥ 3.0\n\nY-axis: SymLog scale\n  Linear: |g| < 2\n  Log: |g| ≥ 2"
    props = dict(boxstyle='round', facecolor='white', alpha=0.9)
    ax.text(0.02, 0.98, textstr, transform=ax.transAxes, fontsize=8,
           verticalalignment='top', bbox=props)

    # Create legend for effect categories (no NS - all proteins colored by |g|)
    effect_patches = [mpatches.Patch(color=EFFECT_COLORS[cat], label=cat)
                     for cat in ['Definitive', 'Strong', 'Notable', 'Small']]

    # Create legend for pathways (top 6)
    pathway_patches = [mpatches.Patch(color=color, label=pathway.replace('_', ' '))
                      for pathway, color in list(PATHWAY_COLORS.items())[:6]]

    # Combined legend
    first_legend = ax.legend(handles=effect_patches, loc='upper right',
                            title='Effect Category', fontsize=8, framealpha=0.9)
    ax.add_artist(first_legend)
    ax.legend(handles=pathway_patches, loc='lower right',
             title='Kinase Pathway', fontsize=8, framealpha=0.9)

    ax.grid(True, alpha=0.3)
    plt.tight_layout()

    # Save
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    output_path = f"{OUTPUT_DIR}/figure_05_hedges_g_kinome_overlay.png"
    plt.savefig(output_path, dpi=DPI, bbox_inches='tight', facecolor='white')
    plt.close()

    print(f"  Saved: {output_path}")
    return output_path


def main():
    """Main function."""
    print("=" * 70)
    print("FIGURE 05: HEDGES' g EFFECT SIZE WITH KINOME OVERLAY")
    print("=" * 70)

    output_path = create_hedges_g_kinome_overlay()

    print("\n" + "=" * 70)
    print("FIGURE 05 COMPLETE")
    print(f"Output: {output_path}")
    print("=" * 70)

    return output_path


if __name__ == '__main__':
    main()
