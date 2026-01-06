#!/usr/bin/env python3
"""
Fig 7.21 v2: Pathway Correlation Matrix with Significance Testing

- Better color scheme (no correlation numbers)
- Spearman and Pearson 2-tailed correlation tests
- Mark significant correlations with *
- Save statistics table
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

    # Select only intensity columns (numeric)
    intensity_cols = [c for c in df.columns if c.startswith('Intensity')]
    df = df[intensity_cols]

    return df

def load_omnipath_pathways():
    """Load OmniPath pathway gene sets."""
    path = Path(BASE_DIR) / 'analyzed_dataset_30112025' / 'omnipath_pathway_genes.tsv'
    df = pd.read_csv(path, sep='\t')
    pathways = {}
    for pathway in df['Pathway'].unique():
        genes = df[df['Pathway'] == pathway]['Gene'].tolist()
        pathways[pathway] = genes
    return pathways

def calculate_correlation_with_pvalues(pathway_df):
    """
    Calculate correlation matrices with p-values for both Pearson and Spearman.
    Returns: pearson_r, pearson_p, spearman_r, spearman_p
    """
    pathways = pathway_df.columns.tolist()
    n = len(pathways)

    pearson_r = np.zeros((n, n))
    pearson_p = np.zeros((n, n))
    spearman_r = np.zeros((n, n))
    spearman_p = np.zeros((n, n))

    for i in range(n):
        for j in range(n):
            x = pathway_df.iloc[:, i].values
            y = pathway_df.iloc[:, j].values

            # Remove NaN pairs
            mask = ~(np.isnan(x) | np.isnan(y))
            x_clean = x[mask]
            y_clean = y[mask]

            if len(x_clean) >= 3:
                # Pearson (2-tailed)
                r_p, p_p = stats.pearsonr(x_clean, y_clean)
                pearson_r[i, j] = r_p
                pearson_p[i, j] = p_p

                # Spearman (2-tailed)
                r_s, p_s = stats.spearmanr(x_clean, y_clean)
                spearman_r[i, j] = r_s
                spearman_p[i, j] = p_s
            else:
                pearson_r[i, j] = np.nan
                pearson_p[i, j] = 1.0
                spearman_r[i, j] = np.nan
                spearman_p[i, j] = 1.0

    return (pd.DataFrame(pearson_r, index=pathways, columns=pathways),
            pd.DataFrame(pearson_p, index=pathways, columns=pathways),
            pd.DataFrame(spearman_r, index=pathways, columns=pathways),
            pd.DataFrame(spearman_p, index=pathways, columns=pathways))

def create_significance_annotation(pearson_p, spearman_p, alpha=0.05):
    """
    Create annotation matrix with * for significant correlations.
    Significant = both Pearson AND Spearman p < alpha
    """
    annot = pd.DataFrame('', index=pearson_p.index, columns=pearson_p.columns)

    for i in pearson_p.index:
        for j in pearson_p.columns:
            if i != j:  # Skip diagonal
                p_pear = pearson_p.loc[i, j]
                p_spear = spearman_p.loc[i, j]

                # Mark with * if BOTH are significant
                if p_pear < alpha and p_spear < alpha:
                    annot.loc[i, j] = '*'

    return annot

def create_statistics_table(pathways, pearson_r, pearson_p, spearman_r, spearman_p):
    """Create comprehensive statistics table."""
    rows = []

    for i, p1 in enumerate(pathways):
        for j, p2 in enumerate(pathways):
            if i < j:  # Upper triangle only (avoid duplicates)
                rows.append({
                    'Pathway_1': p1,
                    'Pathway_2': p2,
                    'Pearson_r': pearson_r.iloc[i, j],
                    'Pearson_p': pearson_p.iloc[i, j],
                    'Pearson_sig': 'Yes' if pearson_p.iloc[i, j] < 0.05 else 'No',
                    'Spearman_r': spearman_r.iloc[i, j],
                    'Spearman_p': spearman_p.iloc[i, j],
                    'Spearman_sig': 'Yes' if spearman_p.iloc[i, j] < 0.05 else 'No',
                    'Both_sig': 'Yes' if (pearson_p.iloc[i, j] < 0.05 and spearman_p.iloc[i, j] < 0.05) else 'No'
                })

    df = pd.DataFrame(rows)
    df = df.sort_values('Pearson_p')
    return df

def main():
    print_section_header("FIG 7.21 v2: CORRELATION WITH SIGNIFICANCE")

    setup_matplotlib()

    print("  Loading intensity matrix...")
    df_intensity = load_intensity_matrix()
    print(f"    Shape: {df_intensity.shape}")

    print("  Loading OmniPath pathways...")
    pathways = load_omnipath_pathways()
    print(f"    Pathways: {len(pathways)}")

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

    # Calculate correlations with p-values
    print("  Calculating correlations with significance...")
    pearson_r, pearson_p, spearman_r, spearman_p = calculate_correlation_with_pvalues(pathway_df)

    # Create significance annotations
    annot = create_significance_annotation(pearson_p, spearman_p, alpha=0.05)

    # Count significant correlations
    n_sig = (annot == '*').sum().sum() // 2  # Divide by 2 for symmetric matrix
    print(f"    Significant correlations (both tests p<0.05): {n_sig}")

    # Create figure with better colormap
    print("  Creating figure...")
    fig, ax = plt.subplots(figsize=(12, 10))

    # Use a better diverging colormap
    cmap = sns.diverging_palette(220, 20, as_cmap=True)  # Blue to Red

    # Heatmap without correlation numbers, with * for significance
    sns.heatmap(pearson_r, cmap=cmap, center=0,
                vmin=-1, vmax=1,
                annot=annot, fmt='',  # Use significance annotation
                annot_kws={'size': 14, 'weight': 'bold'},
                square=True, linewidths=0.5, ax=ax,
                cbar_kws={'label': 'Pearson r', 'shrink': 0.8})

    ax.set_title('Pathway-Level Correlation Matrix\n(* = significant Pearson & Spearman, p<0.05)',
                 fontsize=14, fontweight='bold')

    # Rotate x labels
    plt.xticks(rotation=45, ha='right', fontsize=10)
    plt.yticks(fontsize=10)

    plt.tight_layout()

    # Save NEW figure (not overriding original)
    output_fig = OUTPUT_DIR / 'fig_7_21_v2_correlation_significance.png'
    fig.savefig(output_fig, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  Saved figure: {output_fig}")

    # Create and save statistics table
    print("  Creating statistics table...")
    stats_df = create_statistics_table(
        pathway_df.columns.tolist(),
        pearson_r, pearson_p, spearman_r, spearman_p
    )

    output_table = OUTPUT_DIR / 'fig_7_21_v2_correlation_statistics.tsv'
    stats_df.to_csv(output_table, sep='\t', index=False)
    print(f"  Saved statistics: {output_table}")

    # Print summary
    print("\n  === SUMMARY ===")
    print(f"  Total pathway pairs: {len(stats_df)}")
    print(f"  Significant (Pearson only): {(stats_df['Pearson_sig'] == 'Yes').sum()}")
    print(f"  Significant (Spearman only): {(stats_df['Spearman_sig'] == 'Yes').sum()}")
    print(f"  Significant (BOTH): {(stats_df['Both_sig'] == 'Yes').sum()}")

    # Show top significant correlations
    sig_both = stats_df[stats_df['Both_sig'] == 'Yes'].head(10)
    if len(sig_both) > 0:
        print("\n  Top Significant Correlations (both tests):")
        for _, row in sig_both.iterrows():
            print(f"    {row['Pathway_1']} <-> {row['Pathway_2']}: "
                  f"r={row['Pearson_r']:.3f} (Pear p={row['Pearson_p']:.4f}, "
                  f"Spear p={row['Spearman_p']:.4f})")

    print("\n" + "=" * 60)
    print("  COMPLETE")
    print("=" * 60)

if __name__ == '__main__':
    main()
