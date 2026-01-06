#!/usr/bin/env python3
"""
Figure 8.5: KEA3 Multi-Library Heatmap
======================================
Clustered heatmap showing kinase predictions across different
KEA3 knowledge libraries.

Author: Claude Code
Date: 2025-12-30
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

# Paths
BASE_DIR = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration")
KEA3_FILE = BASE_DIR / "analysis/04_kea3_inference/kea3_kinome_comparison.tsv"
CONCORDANCE_FILE = BASE_DIR / "analysis/02_concordance_stats/concordance_28kinases.tsv"
OUTPUT_DIR = BASE_DIR / "figures/section8_comprehensive"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def load_data():
    """Load KEA3 and concordance data."""
    kea3_df = pd.read_csv(KEA3_FILE, sep='\t')
    concordance_df = pd.read_csv(CONCORDANCE_FILE, sep='\t')
    print(f"Loaded {len(kea3_df)} kinases from KEA3 data")
    return kea3_df, concordance_df


def parse_libraries(lib_str):
    """Parse library string into list."""
    if pd.isna(lib_str):
        return []
    return lib_str.split(';')


def create_library_matrix(kea3_df):
    """Create kinase x library presence matrix."""

    # Get all libraries
    all_libraries = set()
    for libs in kea3_df['KEA3_Libraries'].dropna():
        all_libraries.update(libs.split(';'))

    all_libraries = sorted(list(all_libraries))

    # Create binary matrix
    matrix_data = []
    kinases = []

    for _, row in kea3_df.iterrows():
        kinases.append(row['Kinase'])
        libs = parse_libraries(row['KEA3_Libraries'])
        row_data = [1 if lib in libs else 0 for lib in all_libraries]
        matrix_data.append(row_data)

    matrix_df = pd.DataFrame(matrix_data, index=kinases, columns=all_libraries)

    return matrix_df


def create_kea3_heatmap(kea3_df, concordance_df):
    """Create KEA3 multi-library clustered heatmap."""

    # Merge data
    merged = kea3_df.merge(
        concordance_df[['Kinase', 'Kinome_Inhibition_Pct', 'Kinome_Pathway']],
        on='Kinase', how='left'
    )

    # Filter to kinases in kinome screen
    merged = merged[merged['Kinome_Inhibition_Pct'].notna()].copy()

    # Sort by inhibition for visualization
    merged = merged.sort_values('Kinome_Inhibition_Pct', ascending=False)

    # Create library matrix
    library_matrix = create_library_matrix(merged)

    # Filter to kinases with any predictions
    library_matrix = library_matrix.loc[library_matrix.sum(axis=1) > 0]

    # Take top kinases
    top_kinases = merged.nlargest(25, 'Kinome_Inhibition_Pct')['Kinase'].tolist()
    library_matrix = library_matrix.loc[library_matrix.index.isin(top_kinases)]

    fig, ax = plt.subplots(figsize=(14, 12))

    # Create heatmap
    sns.heatmap(library_matrix, cmap='Blues', cbar_kws={'label': 'Detected in Library'},
                linewidths=0.5, linecolor='white', ax=ax, annot=False)

    # Rotate x labels
    plt.xticks(rotation=45, ha='right', fontsize=9)
    plt.yticks(fontsize=10)

    ax.set_xlabel('KEA3 Knowledge Library', fontsize=12, fontweight='bold')
    ax.set_ylabel('Kinase', fontsize=12, fontweight='bold')
    ax.set_title('KEA3 Kinase Detection Across Knowledge Libraries\n'
                 '(Top 25 by Kinome Inhibition)',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    return fig


def create_kea3_rank_heatmap(kea3_df, concordance_df):
    """Create heatmap showing KEA3 best rank vs kinome inhibition."""

    # Merge data
    merged = kea3_df.merge(
        concordance_df[['Kinase', 'Kinome_Inhibition_Pct', 'Hedges_g', 'Kinome_Pathway']],
        on='Kinase', how='left'
    )

    # Filter to kinases with both KEA3 and kinome data
    merged = merged[merged['Kinome_Inhibition_Pct'].notna() & merged['KEA3_Best_Rank'].notna()].copy()

    # Sort by kinome inhibition
    merged = merged.sort_values('Kinome_Inhibition_Pct', ascending=False).head(30)

    fig, axes = plt.subplots(1, 2, figsize=(14, 12))

    # Panel A: Kinome inhibition vs KEA3 rank
    ax1 = axes[0]

    y_pos = range(len(merged))

    # Horizontal bars for inhibition
    colors = ['#2ecc71' if c == 'CONCORDANT' else '#e74c3c'
              for c in merged['Concordance']]

    ax1.barh(y_pos, merged['Kinome_Inhibition_Pct'],
             color=colors, edgecolor='black', alpha=0.7)

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(merged['Kinase'])
    ax1.set_xlabel('Kinome Inhibition (%)', fontsize=11)
    ax1.set_title('Kinome Screen Inhibition\n(Green=Concordant with KEA3)',
                  fontsize=12, fontweight='bold')
    ax1.set_xlim(0, 80)

    # Panel B: KEA3 rank
    ax2 = axes[1]

    # Inverted bar (lower rank = better)
    max_rank = merged['KEA3_Best_Rank'].max()
    bar_values = max_rank - merged['KEA3_Best_Rank'] + 1

    ax2.barh(y_pos, bar_values, color='steelblue', edgecolor='black', alpha=0.7)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(merged['Kinase'])
    ax2.set_xlabel(f'KEA3 Rank Score (inverted, max={int(max_rank)})', fontsize=11)
    ax2.set_title('KEA3 Prediction Rank\n(Higher bar = better KEA3 rank)',
                  fontsize=12, fontweight='bold')

    # Add actual rank values
    for i, (idx, row) in enumerate(merged.iterrows()):
        ax2.text(bar_values.iloc[i] + 0.5, i, f"#{int(row['KEA3_Best_Rank'])}",
                va='center', fontsize=8)

    plt.tight_layout()
    return fig


def create_kea3_concordance_scatter(kea3_df, concordance_df):
    """Create scatter plot of KEA3 rank vs kinome inhibition."""

    merged = kea3_df.merge(
        concordance_df[['Kinase', 'Kinome_Inhibition_Pct', 'Hedges_g', 'Kinome_Pathway']],
        on='Kinase', how='left'
    )

    # Filter
    plot_df = merged[merged['Kinome_Inhibition_Pct'].notna() & merged['KEA3_Best_Rank'].notna()].copy()

    fig, ax = plt.subplots(figsize=(12, 10))

    # Color by concordance
    colors = {'CONCORDANT': '#2ecc71', 'Low_Inhibition': '#e74c3c', 'Discordant': '#95a5a6'}

    for conc, group in plot_df.groupby('Concordance'):
        color = colors.get(conc, '#333333')
        ax.scatter(group['KEA3_Best_Rank'], group['Kinome_Inhibition_Pct'],
                  c=color, s=100, alpha=0.7, label=f'{conc} (n={len(group)})',
                  edgecolors='black', linewidths=0.5)

        # Label points
        for _, row in group.iterrows():
            if row['Kinome_Inhibition_Pct'] > 30 or row['KEA3_Best_Rank'] < 10:
                ax.annotate(row['Kinase'],
                           (row['KEA3_Best_Rank'], row['Kinome_Inhibition_Pct']),
                           fontsize=8, xytext=(5, 5), textcoords='offset points')

    # Quadrant lines
    ax.axhline(30, color='gray', linestyle='--', alpha=0.5)
    ax.axvline(10, color='gray', linestyle='--', alpha=0.5)

    # Invert x-axis (lower rank = better)
    ax.invert_xaxis()

    ax.set_xlabel('KEA3 Best Rank (lower = higher confidence)', fontsize=12)
    ax.set_ylabel('Kinome Inhibition (%)', fontsize=12)
    ax.set_title('KEA3 Prediction vs Kinome Screen Concordance',
                 fontsize=14, fontweight='bold')
    ax.legend(loc='lower right', fontsize=10)
    ax.grid(True, alpha=0.3)

    # Add quadrant annotations
    ax.text(5, 60, 'TOP KEA3\n+ HIGH INHIB\n(Concordant)',
            ha='center', fontsize=10, style='italic',
            bbox=dict(boxstyle='round', facecolor='lightgreen', alpha=0.3))

    ax.text(15, 10, 'LOW KEA3\n+ LOW INHIB',
            ha='center', fontsize=10, style='italic',
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.3))

    plt.tight_layout()
    return fig


def main():
    """Generate Figure 8.5 visualizations."""
    print("=" * 60)
    print("Figure 8.5: KEA3 Multi-Library Heatmap")
    print("=" * 60)

    kea3_df, concordance_df = load_data()

    # Library heatmap
    print("\nGenerating KEA3 library heatmap...")
    fig1 = create_kea3_heatmap(kea3_df, concordance_df)
    output_path1 = OUTPUT_DIR / "fig_8_5a_kea3_library_heatmap.png"
    fig1.savefig(output_path1, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path1}")
    plt.close(fig1)

    # Rank heatmap
    print("\nGenerating KEA3 rank comparison...")
    fig2 = create_kea3_rank_heatmap(kea3_df, concordance_df)
    output_path2 = OUTPUT_DIR / "fig_8_5b_kea3_rank_comparison.png"
    fig2.savefig(output_path2, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path2}")
    plt.close(fig2)

    # Concordance scatter
    print("\nGenerating KEA3 concordance scatter...")
    fig3 = create_kea3_concordance_scatter(kea3_df, concordance_df)
    output_path3 = OUTPUT_DIR / "fig_8_5c_kea3_concordance.png"
    fig3.savefig(output_path3, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path3}")
    plt.close(fig3)

    print("\n" + "=" * 60)
    print("Figure 8.5 generation complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()
