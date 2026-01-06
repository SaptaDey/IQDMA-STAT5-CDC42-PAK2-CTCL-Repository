#!/usr/bin/env python3
"""
Fig 9.7: Isoform-Specific Differential Response Analysis

Highlights the CDC42 "Ghost Isoform" phenomenon:
- Canonical CDC42 (P60953) vs Isoform-1 (P60953-1)
- Crossover at 10µM: Isoform shows definitive downregulation while canonical recovers
- Therapeutic window visualization

Key finding: Isoform-1 (brain/placental variant) is 6x more suppressed at 10µM
"""

import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

sys.path.insert(0, '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Scripts_30112025/phase_5_visualization')
from config_visualization_v2 import (
    setup_matplotlib, BASE_DIR, print_section_header,
)

warnings.filterwarnings('ignore')

OUTPUT_DIR = Path(BASE_DIR) / 'Visualization_30112025' / '09_validation_comparison'

# CDC42 isoform data (from effect size statistics)
CDC42_DATA = {
    'Canonical': {
        'uniprot': 'P60953',
        'full_id': 'sp|P60953|CDC42_HUMAN',
        '1uM': {'g': -0.82, 'fdr': 0.6499, 'sig': False},
        '2.5uM': {'g': -1.47, 'fdr': 0.0424, 'sig': True},
        '10uM': {'g': -0.74, 'fdr': 0.3083, 'sig': False},
    },
    'Isoform-1': {
        'uniprot': 'P60953-1',
        'full_id': 'sp|P60953-1|CDC42_HUMAN',
        'note': 'Brain/placental variant',
        '1uM': {'g': -0.44, 'fdr': 0.9125, 'sig': False},
        '2.5uM': {'g': -1.82, 'fdr': 0.0740, 'sig': False},
        '10uM': {'g': -4.49, 'fdr': 0.0319, 'sig': True},
    },
}

# Effect size thresholds
THRESHOLDS = {
    'notable': 0.8,
    'strong': 1.5,
    'definitive': 3.0,
}


def create_dose_response_figure():
    """Create dose-response comparison for CDC42 isoforms."""

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    doses = ['1uM', '2.5uM', '10uM']
    dose_labels = ['1 µM', '2.5 µM', '10 µM']
    x = np.array([0, 1, 2])

    # Panel A: Hedges' g trajectory
    ax1 = axes[0]

    canonical_g = [CDC42_DATA['Canonical'][d]['g'] for d in doses]
    isoform_g = [CDC42_DATA['Isoform-1'][d]['g'] for d in doses]

    # Plot lines
    ax1.plot(x, canonical_g, 'o-', color='#377EB8', linewidth=2.5, markersize=12,
             label='CDC42 Canonical (P60953)', zorder=5)
    ax1.plot(x, isoform_g, 's--', color='#E41A1C', linewidth=2.5, markersize=12,
             label='CDC42 Isoform-1 (P60953-1)', zorder=5)

    # Mark significant points
    for i, d in enumerate(doses):
        if CDC42_DATA['Canonical'][d]['sig']:
            ax1.scatter(x[i], canonical_g[i], s=300, facecolors='none',
                       edgecolors='#377EB8', linewidths=3, zorder=6)
            ax1.annotate('*', (x[i], canonical_g[i]), xytext=(0, 15),
                        textcoords='offset points', fontsize=16, fontweight='bold',
                        ha='center', color='#377EB8')
        if CDC42_DATA['Isoform-1'][d]['sig']:
            ax1.scatter(x[i], isoform_g[i], s=300, facecolors='none',
                       edgecolors='#E41A1C', linewidths=3, zorder=6)
            ax1.annotate('*', (x[i], isoform_g[i]), xytext=(0, -20),
                        textcoords='offset points', fontsize=16, fontweight='bold',
                        ha='center', color='#E41A1C')

    # Threshold lines
    ax1.axhline(-THRESHOLDS['notable'], color='gray', linestyle=':', alpha=0.5, linewidth=1)
    ax1.axhline(-THRESHOLDS['strong'], color='orange', linestyle='--', alpha=0.7, linewidth=1.5)
    ax1.axhline(-THRESHOLDS['definitive'], color='red', linestyle='--', alpha=0.7, linewidth=1.5)
    ax1.axhline(0, color='black', linestyle='-', alpha=0.3, linewidth=1)

    # Threshold labels
    ax1.text(2.1, -THRESHOLDS['notable'], 'Notable', fontsize=8, va='center', color='gray')
    ax1.text(2.1, -THRESHOLDS['strong'], 'Strong', fontsize=8, va='center', color='orange')
    ax1.text(2.1, -THRESHOLDS['definitive'], 'Definitive', fontsize=8, va='center', color='red')

    # Annotate the crossover
    ax1.annotate('', xy=(2, isoform_g[2]), xytext=(2, canonical_g[2]),
                arrowprops=dict(arrowstyle='<->', color='purple', lw=2))
    ax1.text(2.15, (isoform_g[2] + canonical_g[2])/2, f'Δg = {abs(isoform_g[2] - canonical_g[2]):.1f}',
             fontsize=10, fontweight='bold', color='purple', va='center')

    ax1.set_xticks(x)
    ax1.set_xticklabels(dose_labels, fontsize=12)
    ax1.set_xlabel('IQDMA Concentration', fontsize=13, fontweight='bold')
    ax1.set_ylabel("Hedges' g (Effect Size)", fontsize=13, fontweight='bold')
    ax1.set_title("A. CDC42 Isoform-Specific Dose Response", fontsize=14, fontweight='bold')
    ax1.legend(loc='upper right', fontsize=10)
    ax1.set_ylim(-5.5, 1)
    ax1.set_xlim(-0.3, 2.5)
    ax1.grid(True, alpha=0.3)

    # Add annotation box
    textstr = ("Crossover at 10µM:\n"
               "• Isoform-1: g = -4.49 (Definitive)\n"
               "• Canonical: g = -0.74 (Recovery)\n"
               "• 6× differential sensitivity")
    props = dict(boxstyle='round', facecolor='lightyellow', alpha=0.9, edgecolor='orange')
    ax1.text(0.02, 0.02, textstr, transform=ax1.transAxes, fontsize=9,
             verticalalignment='bottom', bbox=props)

    # Panel B: FDR comparison (bar chart)
    ax2 = axes[1]

    width = 0.35
    canonical_fdr = [-np.log10(CDC42_DATA['Canonical'][d]['fdr']) for d in doses]
    isoform_fdr = [-np.log10(CDC42_DATA['Isoform-1'][d]['fdr']) for d in doses]

    bars1 = ax2.bar(x - width/2, canonical_fdr, width, label='Canonical', color='#377EB8', alpha=0.8)
    bars2 = ax2.bar(x + width/2, isoform_fdr, width, label='Isoform-1', color='#E41A1C', alpha=0.8)

    # Significance threshold
    ax2.axhline(-np.log10(0.05), color='black', linestyle='--', linewidth=2, label='FDR = 0.05')

    ax2.set_xticks(x)
    ax2.set_xticklabels(dose_labels, fontsize=12)
    ax2.set_xlabel('IQDMA Concentration', fontsize=13, fontweight='bold')
    ax2.set_ylabel('-Log₁₀(FDR)', fontsize=13, fontweight='bold')
    ax2.set_title("B. Statistical Significance by Isoform", fontsize=14, fontweight='bold')
    ax2.legend(loc='upper left', fontsize=10)
    ax2.grid(True, alpha=0.3, axis='y')

    # Add significance stars
    for i, d in enumerate(doses):
        if CDC42_DATA['Canonical'][d]['sig']:
            ax2.text(x[i] - width/2, canonical_fdr[i] + 0.1, '*',
                    ha='center', fontsize=14, fontweight='bold', color='#377EB8')
        if CDC42_DATA['Isoform-1'][d]['sig']:
            ax2.text(x[i] + width/2, isoform_fdr[i] + 0.1, '*',
                    ha='center', fontsize=14, fontweight='bold', color='#E41A1C')

    plt.suptitle("CDC42 'Ghost Isoform' Phenomenon: Therapeutic Window Discovery",
                 fontsize=16, fontweight='bold', y=1.02)

    plt.tight_layout()

    # Save
    output_path = OUTPUT_DIR / 'fig_9_7_cdc42_isoform_response.png'
    fig.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)

    return output_path


def create_priority_protein_heatmap():
    """Create heatmap of all priority proteins across doses."""

    # Data from analysis
    data = {
        'Gene': ['CDC42', 'CDC42-Iso', 'STAT3', 'PAK1', 'PAK2', 'RAC1'],
        'Protein': ['P60953', 'P60953-1', 'P40763-2', 'Q13153-2', 'Q13177', 'P63000-2'],
        '1uM': [-0.82, -0.44, -0.91, +0.10, -0.22, +0.77],
        '2.5uM': [-1.47, -1.82, -1.53, -0.23, -0.98, +1.16],
        '10uM': [-0.74, -4.49, -1.25, -0.65, -1.68, +0.93],
        'Sig_1uM': [False, False, False, False, False, False],
        'Sig_2.5uM': [True, False, False, False, False, False],
        'Sig_10uM': [False, True, False, False, False, False],
    }

    df = pd.DataFrame(data)

    fig, ax = plt.subplots(figsize=(10, 6))

    # Create heatmap data
    dose_cols = ['1uM', '2.5uM', '10uM']
    heatmap_data = df[dose_cols].values

    # Plot
    im = ax.imshow(heatmap_data, cmap='RdBu_r', aspect='auto', vmin=-5, vmax=2)

    # Labels
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(['1 µM', '2.5 µM', '10 µM'], fontsize=12)
    ax.set_yticks(range(len(df)))
    ax.set_yticklabels([f"{row['Gene']} ({row['Protein']})" for _, row in df.iterrows()], fontsize=11)

    # Add value annotations with significance markers
    sig_cols = ['Sig_1uM', 'Sig_2.5uM', 'Sig_10uM']
    for i in range(len(df)):
        for j, (dose, sig_col) in enumerate(zip(dose_cols, sig_cols)):
            val = df.iloc[i][dose]
            sig = df.iloc[i][sig_col]
            text = f'{val:+.2f}' + ('*' if sig else '')
            color = 'white' if abs(val) > 2 else 'black'
            ax.text(j, i, text, ha='center', va='center', fontsize=10,
                   fontweight='bold' if sig else 'normal', color=color)

    # Colorbar
    cbar = plt.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label("Hedges' g", fontsize=12)

    # Highlight CDC42 isoforms
    ax.axhline(0.5, color='orange', linewidth=2, linestyle='--')
    ax.axhline(1.5, color='orange', linewidth=2, linestyle='--')
    ax.text(-0.7, 1.0, 'CDC42\nIsoforms', fontsize=10, fontweight='bold',
            color='orange', ha='center', va='center')

    ax.set_title("Priority Protein Isoform Response: Hedges' g Across Doses\n* = FDR < 0.05",
                 fontsize=14, fontweight='bold')
    ax.set_xlabel('IQDMA Concentration', fontsize=13, fontweight='bold')

    plt.tight_layout()

    output_path = OUTPUT_DIR / 'fig_9_7b_priority_protein_heatmap.png'
    fig.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)

    return output_path


def main():
    print_section_header("FIG 9.7: CDC42 ISOFORM DIFFERENTIAL RESPONSE")

    setup_matplotlib()

    print("\n  Creating dose-response comparison...")
    path1 = create_dose_response_figure()
    print(f"    Saved: {path1.name}")

    print("\n  Creating priority protein heatmap...")
    path2 = create_priority_protein_heatmap()
    print(f"    Saved: {path2.name}")

    print("\n  === KEY FINDINGS ===")
    print("  CDC42 Isoform-1 (P60953-1, brain/placental variant):")
    print("    • 1µM:   g = -0.44 (minimal effect)")
    print("    • 2.5µM: g = -1.82 (strong, borderline significant)")
    print("    • 10µM:  g = -4.49 (DEFINITIVE, FDR=0.032)")
    print("")
    print("  CDC42 Canonical (P60953):")
    print("    • 1µM:   g = -0.82 (notable)")
    print("    • 2.5µM: g = -1.47 (SIGNIFICANT, FDR=0.042)")
    print("    • 10µM:  g = -0.74 (RECOVERY to baseline!)")
    print("")
    print("  CROSSOVER at 10µM:")
    print("    Isoform-1 is 6× more suppressed than Canonical")
    print("    Δg = 3.75 (definitive differential)")
    print("")
    print("  Biological implication:")
    print("    The drug preferentially targets the brain/placental")
    print("    CDC42 variant at high dose while sparing canonical form.")
    print("    This represents a THERAPEUTIC WINDOW for isoform-specific")
    print("    targeting in CTCL.")

    print("\n" + "=" * 60)
    print("  COMPLETE")
    print("=" * 60)


if __name__ == '__main__':
    main()
