#!/usr/bin/env python3
"""
Fig 7.21 v3: Spearman Correlation Matrix with P-values in Cells

- Spearman correlation (appropriate for this data type)
- Color shows correlation strength (r value)
- Cell annotation shows p-value
- Legend explains significance levels
"""

import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

sys.path.insert(0, '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Scripts_30112025/phase_5_visualization')
from config_visualization_v2 import (
    setup_matplotlib, BASE_DIR, print_section_header,
    find_proteins_in_index,
)

warnings.filterwarnings('ignore')

OUTPUT_DIR = Path(BASE_DIR) / 'Visualization_30112025' / '07_networks_correlation'

def load_intensity_matrix():
    """Load QRILC intensity matrix."""
    path = Path(BASE_DIR) / 'analyzed_dataset_30112025' / 'phase4_quantification_v22_qrilc' / 'tmt_protein_matrix_v2.35_qrilc_log2.tsv'
    df = pd.read_csv(path, sep='\t', index_col=0)
    intensity_cols = [c for c in df.columns if c.startswith('Intensity')]
    return df[intensity_cols]

def load_omnipath_pathways():
    """Load OmniPath pathway gene sets."""
    path = Path(BASE_DIR) / 'analyzed_dataset_30112025' / 'omnipath_pathway_genes.tsv'
    df = pd.read_csv(path, sep='\t')
    pathways = {}
    for pathway in df['Pathway'].unique():
        genes = df[df['Pathway'] == pathway]['Gene'].tolist()
        pathways[pathway] = genes
    return pathways

def calculate_spearman_correlation(pathway_df):
    """Calculate Spearman correlation with p-values."""
    pathways = pathway_df.columns.tolist()
    n = len(pathways)

    spearman_r = np.zeros((n, n))
    spearman_p = np.zeros((n, n))

    for i in range(n):
        for j in range(n):
            x = pathway_df.iloc[:, i].values
            y = pathway_df.iloc[:, j].values

            mask = ~(np.isnan(x) | np.isnan(y))
            x_clean = x[mask]
            y_clean = y[mask]

            if len(x_clean) >= 3:
                r_s, p_s = stats.spearmanr(x_clean, y_clean)
                spearman_r[i, j] = r_s
                spearman_p[i, j] = p_s
            else:
                spearman_r[i, j] = np.nan
                spearman_p[i, j] = 1.0

    return (pd.DataFrame(spearman_r, index=pathways, columns=pathways),
            pd.DataFrame(spearman_p, index=pathways, columns=pathways))

def format_pvalue(p):
    """Format p-value for display."""
    if p >= 0.05:
        return f'{p:.2f}'
    elif p >= 0.01:
        return f'{p:.3f}'
    elif p >= 0.001:
        return f'{p:.4f}'
    else:
        # Scientific notation for very small p-values
        return f'{p:.1e}'

def create_pvalue_annotation(spearman_p):
    """Create annotation matrix with formatted p-values."""
    annot = pd.DataFrame('', index=spearman_p.index, columns=spearman_p.columns)

    for i in spearman_p.index:
        for j in spearman_p.columns:
            if i == j:
                annot.loc[i, j] = ''  # Diagonal - no annotation
            else:
                p = spearman_p.loc[i, j]
                annot.loc[i, j] = format_pvalue(p)

    return annot

def create_statistics_table(pathways, spearman_r, spearman_p):
    """Create comprehensive statistics table with significance levels."""
    rows = []

    for i, p1 in enumerate(pathways):
        for j, p2 in enumerate(pathways):
            if i < j:
                p_val = spearman_p.iloc[i, j]

                # Determine significance level
                if p_val < 0.001:
                    sig_level = '***'
                elif p_val < 0.01:
                    sig_level = '**'
                elif p_val < 0.05:
                    sig_level = '*'
                else:
                    sig_level = 'ns'

                rows.append({
                    'Pathway_1': p1,
                    'Pathway_2': p2,
                    'Spearman_rho': round(spearman_r.iloc[i, j], 4),
                    'P_value': p_val,
                    'P_value_formatted': format_pvalue(p_val),
                    'Significance': sig_level,
                    'Significant_0.05': 'Yes' if p_val < 0.05 else 'No',
                    'Significant_0.01': 'Yes' if p_val < 0.01 else 'No',
                    'Significant_0.001': 'Yes' if p_val < 0.001 else 'No',
                })

    df = pd.DataFrame(rows)
    df = df.sort_values('P_value')
    return df

def main():
    print_section_header("FIG 7.21 v3: SPEARMAN CORRELATION WITH P-VALUES")

    setup_matplotlib()

    print("  Loading intensity matrix...")
    df_intensity = load_intensity_matrix()
    print(f"    Shape: {df_intensity.shape}")

    print("  Loading OmniPath pathways...")
    pathways = load_omnipath_pathways()

    # Calculate pathway means
    print("  Calculating pathway means...")
    pathway_means = {}

    for pathway_name, proteins in pathways.items():
        protein_map = find_proteins_in_index(df_intensity, proteins)
        available_idx = list(protein_map.values())
        if len(available_idx) >= 2:
            pathway_means[pathway_name] = df_intensity.loc[available_idx].mean(axis=0)

    pathway_df = pd.DataFrame(pathway_means)
    print(f"    Pathways with data: {len(pathway_df.columns)}")

    # Calculate Spearman correlations
    print("  Calculating Spearman correlations...")
    spearman_r, spearman_p = calculate_spearman_correlation(pathway_df)

    # Create p-value annotations
    annot = create_pvalue_annotation(spearman_p)

    # Count significance levels
    n_sig_001 = ((spearman_p < 0.001) & (spearman_p.index.values[:, None] != spearman_p.columns.values)).sum().sum() // 2
    n_sig_01 = ((spearman_p < 0.01) & (spearman_p >= 0.001) & (spearman_p.index.values[:, None] != spearman_p.columns.values)).sum().sum() // 2
    n_sig_05 = ((spearman_p < 0.05) & (spearman_p >= 0.01) & (spearman_p.index.values[:, None] != spearman_p.columns.values)).sum().sum() // 2

    print(f"    p < 0.001: {n_sig_001}")
    print(f"    p < 0.01:  {n_sig_01}")
    print(f"    p < 0.05:  {n_sig_05}")

    # Create figure
    print("  Creating figure...")
    fig, ax = plt.subplots(figsize=(14, 12))

    # Better diverging colormap
    cmap = sns.diverging_palette(220, 20, as_cmap=True)

    # Heatmap: color = correlation, annotation = p-value
    sns.heatmap(spearman_r, cmap=cmap, center=0,
                vmin=-1, vmax=1,
                annot=annot, fmt='',
                annot_kws={'size': 8},
                square=True, linewidths=0.5, ax=ax,
                cbar_kws={'label': 'Spearman ρ', 'shrink': 0.8})

    ax.set_title('Pathway-Level Correlation Matrix (Spearman)\nCell values = p-values',
                 fontsize=14, fontweight='bold')

    # Add significance legend as text
    legend_text = ('Significance levels:\n'
                   'p < 0.001 (***)\n'
                   'p < 0.01 (**)\n'
                   'p < 0.05 (*)\n'
                   'p ≥ 0.05 (ns)')

    ax.text(1.02, 0.5, legend_text, transform=ax.transAxes,
            fontsize=10, verticalalignment='center',
            bbox=dict(boxstyle='round', facecolor='white', edgecolor='gray', alpha=0.9))

    plt.xticks(rotation=45, ha='right', fontsize=10)
    plt.yticks(fontsize=10)

    plt.tight_layout()

    # Save figure
    output_fig = OUTPUT_DIR / 'fig_7_21_v3_spearman_pvalues.png'
    fig.savefig(output_fig, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  Saved figure: {output_fig}")

    # Create and save statistics table
    print("  Creating statistics table...")
    stats_df = create_statistics_table(
        pathway_df.columns.tolist(),
        spearman_r, spearman_p
    )

    output_table = OUTPUT_DIR / 'fig_7_21_v3_spearman_statistics.tsv'
    stats_df.to_csv(output_table, sep='\t', index=False)
    print(f"  Saved statistics: {output_table}")

    # Print summary
    print("\n  === STATISTICS SUMMARY ===")
    print(f"  Total pathway pairs: {len(stats_df)}")
    print(f"  Significant p<0.05:  {(stats_df['Significant_0.05'] == 'Yes').sum()}")
    print(f"  Significant p<0.01:  {(stats_df['Significant_0.01'] == 'Yes').sum()}")
    print(f"  Significant p<0.001: {(stats_df['Significant_0.001'] == 'Yes').sum()}")

    print("\n  Top 10 Correlations by Significance:")
    print("-" * 70)
    for _, row in stats_df.head(10).iterrows():
        print(f"  {row['Pathway_1']:20} <-> {row['Pathway_2']:20} "
              f"ρ={row['Spearman_rho']:+.3f}  p={row['P_value_formatted']:>8}  {row['Significance']}")

    print("\n" + "=" * 60)
    print("  COMPLETE")
    print("=" * 60)

if __name__ == '__main__':
    main()
