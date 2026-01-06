#!/usr/bin/env python3
"""
Comprehensive Effect Size Analysis: Cohen's d and Hedges' g

For all 3 dose comparisons (1µM, 2.5µM, 10µM vs Vehicle)

Key features:
- Cohen's d: Standard effect size
- Hedges' g: Bias-corrected for small samples (n<10)
- SymLog Y-axis: Linear around zero, log beyond threshold
- Proteomics-appropriate thresholds (0.8, 1.5, 3.0)
- Log2-transformed data (mandatory for MS intensity)

Hedges' correction: g = d × J, where J = 1 - (3 / (4(n1+n2) - 9))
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
    setup_matplotlib, BASE_DIR, print_section_header, print_subsection,
)

warnings.filterwarnings('ignore')

OUTPUT_DIR = Path(BASE_DIR) / 'Visualization_30112025' / '09_validation_comparison'

# Proteomics-appropriate thresholds (more stringent than psychology)
EFFECT_SIZE_THRESHOLDS = {
    'notable': 0.8,      # Notable effect
    'strong': 1.5,       # Strong separation
    'definitive': 3.0,   # "Black and white" difference
}

# Colors
COLORS = {
    'definitive': '#8B0000',    # Dark red - definitive (d≥3.0)
    'strong': '#E41A1C',        # Red - strong (d≥1.5)
    'notable': '#FF7F00',       # Orange - notable (d≥0.8)
    'small': '#377EB8',         # Blue - small effect
    'ns': '#CCCCCC',            # Gray - not significant
    'priority': '#FFD700',      # Gold for priority proteins
}

# Priority proteins
PRIORITY_PROTEINS = ['STAT3', 'STAT5A', 'STAT5B', 'PAK1', 'PAK2', 'PAK4', 'CDC42', 'RAC1']

# Dose comparisons
DOSE_COMPARISONS = {
    '1uM': {
        'name': '1µM vs Vehicle',
        'treatment_pattern': '1uM',
        'deqms_file': 'deqms_IQDMA_1uM_vs_Vehicle.tsv',
    },
    '2.5uM': {
        'name': '2.5µM vs Vehicle',
        'treatment_pattern': '2.5uM',
        'deqms_file': 'deqms_IQDMA_2_5uM_vs_Vehicle.tsv',
    },
    '10uM': {
        'name': '10µM vs Vehicle',
        'treatment_pattern': '10uM',
        'deqms_file': 'deqms_IQDMA_10uM_vs_Vehicle.tsv',
    },
}


def load_qrilc_matrix():
    """Load QRILC log2-transformed intensity matrix."""
    path = Path(BASE_DIR) / 'analyzed_dataset_30112025' / 'phase4_quantification_v22_qrilc' / 'tmt_protein_matrix_v2.35_qrilc_log2.tsv'
    df = pd.read_csv(path, sep='\t', index_col=0)
    return df


def load_deqms(filename):
    """Load DEqMS results."""
    path = Path(BASE_DIR) / 'analyzed_dataset_30112025' / 'phase5_statistical_analysis_v5' / filename
    if path.exists():
        return pd.read_csv(path, sep='\t')
    return None


def calculate_cohens_d(group1, group2):
    """
    Calculate Cohen's d effect size.

    d = (mean1 - mean2) / pooled_std
    """
    n1, n2 = len(group1), len(group2)

    if n1 < 2 or n2 < 2:
        return np.nan

    var1, var2 = np.var(group1, ddof=1), np.var(group2, ddof=1)

    # Pooled standard deviation
    pooled_std = np.sqrt(((n1 - 1) * var1 + (n2 - 1) * var2) / (n1 + n2 - 2))

    if pooled_std == 0 or np.isnan(pooled_std):
        return np.nan

    return (np.mean(group1) - np.mean(group2)) / pooled_std


def hedges_correction_factor(n1, n2):
    """
    Calculate Hedges' correction factor J.

    J = 1 - (3 / (4(n1 + n2) - 9))

    This corrects for positive bias in Cohen's d with small samples.
    """
    df = n1 + n2 - 2
    if df <= 0:
        return 1.0
    return 1 - (3 / (4 * df + 1))


def calculate_hedges_g(group1, group2):
    """
    Calculate Hedges' g (bias-corrected effect size).

    g = d × J
    """
    d = calculate_cohens_d(group1, group2)
    if np.isnan(d):
        return np.nan

    n1, n2 = len(group1), len(group2)
    J = hedges_correction_factor(n1, n2)

    return d * J


def get_intensity_columns(df_qrilc, treatment_pattern):
    """Get vehicle and treatment intensity columns."""
    all_cols = df_qrilc.columns.tolist()

    vehicle_cols = [c for c in all_cols if 'Vehicle' in str(c) and 'Intensity' in str(c)]
    treatment_cols = [c for c in all_cols if treatment_pattern in str(c) and 'Intensity' in str(c)]

    return vehicle_cols, treatment_cols


def calculate_effect_sizes_for_dose(df_qrilc, df_deqms, dose_key):
    """Calculate Cohen's d and Hedges' g for all proteins at a given dose."""

    dose_info = DOSE_COMPARISONS[dose_key]
    vehicle_cols, treatment_cols = get_intensity_columns(df_qrilc, dose_info['treatment_pattern'])

    if len(vehicle_cols) == 0 or len(treatment_cols) == 0:
        print(f"    Warning: No columns found for {dose_key}")
        return None

    # Index DEqMS by Protein
    if df_deqms is not None and 'Protein' in df_deqms.columns:
        df_deqms_idx = df_deqms.set_index('Protein')
        protein_to_gene = dict(zip(df_deqms['Protein'], df_deqms['Gene'])) if 'Gene' in df_deqms.columns else {}
    else:
        df_deqms_idx = None
        protein_to_gene = {}

    # Calculate effect sizes
    results = []

    if df_deqms_idx is not None:
        common = df_deqms_idx.index.intersection(df_qrilc.index)
    else:
        common = df_qrilc.index

    for protein in common:
        vehicle_vals = df_qrilc.loc[protein, vehicle_cols].values.astype(float)
        treatment_vals = df_qrilc.loc[protein, treatment_cols].values.astype(float)

        # Remove NaN
        vehicle_vals = vehicle_vals[~np.isnan(vehicle_vals)]
        treatment_vals = treatment_vals[~np.isnan(treatment_vals)]

        if len(vehicle_vals) >= 2 and len(treatment_vals) >= 2:
            d = calculate_cohens_d(treatment_vals, vehicle_vals)
            g = calculate_hedges_g(treatment_vals, vehicle_vals)

            if not np.isnan(d):
                # Get statistics from DEqMS
                if df_deqms_idx is not None and protein in df_deqms_idx.index:
                    fdr_col = 'sca.adj.pval' if 'sca.adj.pval' in df_deqms_idx.columns else 'adj.P.Val'
                    fdr = df_deqms_idx.loc[protein, fdr_col]
                    logfc = df_deqms_idx.loc[protein, 'logFC']
                else:
                    fdr = 1.0
                    logfc = np.mean(treatment_vals) - np.mean(vehicle_vals)

                gene = protein_to_gene.get(protein, protein)

                results.append({
                    'Protein': protein,
                    'Gene': gene,
                    'Cohens_d': d,
                    'Hedges_g': g,
                    'Correction_factor': hedges_correction_factor(len(vehicle_vals), len(treatment_vals)),
                    'logFC': logfc,
                    'FDR': fdr,
                    'n_vehicle': len(vehicle_vals),
                    'n_treatment': len(treatment_vals),
                    'Significant': fdr < 0.05,
                })

    return pd.DataFrame(results)


def create_effect_size_figure(df_results, dose_key, metric='cohens_d', output_suffix=''):
    """
    Create effect size vs significance figure with SymLog Y-axis.

    Parameters:
    -----------
    df_results : DataFrame with effect size data
    dose_key : '1uM', '2.5uM', or '10uM'
    metric : 'cohens_d' or 'hedges_g'
    """

    dose_info = DOSE_COMPARISONS[dose_key]

    # Select the metric column
    if metric == 'cohens_d':
        effect_col = 'Cohens_d'
        metric_name = "Cohen's d"
        metric_symbol = "d"
    else:
        effect_col = 'Hedges_g'
        metric_name = "Hedges' g"
        metric_symbol = "g"

    fig, ax = plt.subplots(figsize=(12, 10))

    # Data
    effect_sizes = df_results[effect_col].values
    fdr_values = df_results['FDR'].values
    neglog_fdr = -np.log10(fdr_values + 1e-300)
    significant = df_results['Significant'].values
    genes = df_results['Gene'].values

    # Significance threshold
    sig_thresh = -np.log10(0.05)

    # Color by effect size magnitude and significance
    colors = []
    abs_effect = np.abs(effect_sizes)

    for e, sig in zip(abs_effect, significant):
        if sig and e >= EFFECT_SIZE_THRESHOLDS['definitive']:
            colors.append(COLORS['definitive'])
        elif sig and e >= EFFECT_SIZE_THRESHOLDS['strong']:
            colors.append(COLORS['strong'])
        elif sig and e >= EFFECT_SIZE_THRESHOLDS['notable']:
            colors.append(COLORS['notable'])
        elif sig:
            colors.append(COLORS['small'])
        else:
            colors.append(COLORS['ns'])

    # Main scatter - use SIGNED effect sizes
    ax.scatter(neglog_fdr, effect_sizes, c=colors, alpha=0.5, s=30, edgecolors='none')

    # Highlight priority proteins (label only most significant isoform per gene)
    labeled_genes = set()
    # First pass: find best isoform per gene (highest -log10(FDR))
    gene_best_idx = {}
    for i, gene in enumerate(genes):
        if gene in PRIORITY_PROTEINS:
            if gene not in gene_best_idx or neglog_fdr[i] > neglog_fdr[gene_best_idx[gene]]:
                gene_best_idx[gene] = i

    # Second pass: plot all priority proteins, label only best
    for i, gene in enumerate(genes):
        if gene in PRIORITY_PROTEINS:
            ax.scatter(neglog_fdr[i], effect_sizes[i], c=COLORS['priority'],
                      s=150, edgecolors='black', linewidths=2, zorder=5)
            # Only label the most significant isoform
            if i == gene_best_idx[gene]:
                ax.annotate(gene, (neglog_fdr[i], effect_sizes[i]),
                           xytext=(5, 5), textcoords='offset points',
                           fontsize=9, fontweight='bold')

    # SymLog Y-axis (linear around 0, log beyond ±2)
    ax.set_yscale('symlog', linthresh=2, linscale=0.5)

    # Threshold lines (positive and negative for signed values)
    for name, thresh in EFFECT_SIZE_THRESHOLDS.items():
        color = COLORS[name] if name in COLORS else 'gray'
        # Positive threshold
        ax.axhline(thresh, color=color, linestyle='--', alpha=0.7, linewidth=1.5)
        # Negative threshold
        ax.axhline(-thresh, color=color, linestyle='--', alpha=0.7, linewidth=1.5)

    # Zero line
    ax.axhline(0, color='black', linestyle='-', alpha=0.3, linewidth=1)

    # Significance threshold
    ax.axvline(sig_thresh, color='gray', linestyle='--', alpha=0.7, linewidth=2)

    # Labels
    ax.set_xlabel('-Log₁₀(FDR)', fontsize=14, fontweight='bold')
    ax.set_ylabel(f"{metric_name} (Effect Size)", fontsize=14, fontweight='bold')
    ax.set_title(f"Effect Size Analysis: {dose_info['name']}\n{metric_name} with SymLog Scale",
                 fontsize=16, fontweight='bold')

    # Quadrant annotations
    ax.text(0.85, 0.95, f'Upregulated\n({metric_symbol} > 0)', transform=ax.transAxes,
            fontsize=10, ha='center', va='top', color=COLORS['strong'])
    ax.text(0.85, 0.05, f'Downregulated\n({metric_symbol} < 0)', transform=ax.transAxes,
            fontsize=10, ha='center', va='bottom', color=COLORS['strong'])

    # Legend
    legend_elements = [
        Patch(facecolor=COLORS['definitive'], label=f'Sig + Definitive (|{metric_symbol}|≥3.0)'),
        Patch(facecolor=COLORS['strong'], label=f'Sig + Strong (|{metric_symbol}|≥1.5)'),
        Patch(facecolor=COLORS['notable'], label=f'Sig + Notable (|{metric_symbol}|≥0.8)'),
        Patch(facecolor=COLORS['small'], label=f'Sig + Small (|{metric_symbol}|<0.8)'),
        Patch(facecolor=COLORS['ns'], label='Not Significant'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor=COLORS['priority'],
               markersize=12, markeredgecolor='black', label='Priority Protein'),
    ]
    ax.legend(handles=legend_elements, loc='center right', fontsize=9, framealpha=0.9)

    # Threshold interpretation note
    note = (f"Proteomics thresholds:\n"
            f"  Notable:    |{metric_symbol}| = 0.8\n"
            f"  Strong:     |{metric_symbol}| = 1.5\n"
            f"  Definitive: |{metric_symbol}| = 3.0\n\n"
            f"Y-axis: SymLog scale\n"
            f"  Linear: |{metric_symbol}| < 2\n"
            f"  Log: |{metric_symbol}| ≥ 2")
    ax.text(0.02, 0.98, note, transform=ax.transAxes,
            fontsize=8, verticalalignment='top', fontfamily='monospace',
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.9))

    plt.tight_layout()

    # Save
    filename = f'fig_9_6_{metric}_{dose_key}{output_suffix}.png'
    output_path = OUTPUT_DIR / filename
    fig.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)

    return output_path


def main():
    print_section_header("COMPREHENSIVE EFFECT SIZE ANALYSIS")
    print("  Cohen's d and Hedges' g for all dose comparisons")
    print("=" * 60)

    setup_matplotlib()

    # Load QRILC matrix
    print("\n  Loading QRILC matrix (log2-transformed)...")
    df_qrilc = load_qrilc_matrix()
    print(f"    Proteins: {len(df_qrilc)}")

    # Storage for all results
    all_results = {}
    generated_figures = []

    # Process each dose
    for dose_key, dose_info in DOSE_COMPARISONS.items():
        print_subsection(f"Processing {dose_info['name']}")

        # Load DEqMS
        df_deqms = load_deqms(dose_info['deqms_file'])
        if df_deqms is not None:
            print(f"    DEqMS results: {len(df_deqms)} proteins")
        else:
            print(f"    Warning: DEqMS file not found")

        # Get intensity columns
        vehicle_cols, treatment_cols = get_intensity_columns(df_qrilc, dose_info['treatment_pattern'])
        print(f"    Vehicle samples: {len(vehicle_cols)}")
        print(f"    Treatment samples: {len(treatment_cols)}")

        # Calculate Hedges' correction factor
        if len(vehicle_cols) > 0 and len(treatment_cols) > 0:
            J = hedges_correction_factor(len(vehicle_cols), len(treatment_cols))
            print(f"    Hedges' J correction: {J:.4f} ({(1-J)*100:.1f}% reduction)")

        # Calculate effect sizes
        df_results = calculate_effect_sizes_for_dose(df_qrilc, df_deqms, dose_key)

        if df_results is None or len(df_results) == 0:
            print(f"    No results for {dose_key}")
            continue

        all_results[dose_key] = df_results

        # Statistics
        print(f"\n    Results: {len(df_results)} proteins")
        print(f"    Cohen's d range: {df_results['Cohens_d'].min():.2f} to {df_results['Cohens_d'].max():.2f}")
        print(f"    Hedges' g range: {df_results['Hedges_g'].min():.2f} to {df_results['Hedges_g'].max():.2f}")
        print(f"    Median |Cohen's d|: {np.median(np.abs(df_results['Cohens_d'])):.2f}")
        print(f"    Median |Hedges' g|: {np.median(np.abs(df_results['Hedges_g'])):.2f}")

        # Count by threshold
        sig = df_results['Significant']
        for thresh_name, thresh_val in EFFECT_SIZE_THRESHOLDS.items():
            d_count = ((np.abs(df_results['Cohens_d']) >= thresh_val) & sig).sum()
            g_count = ((np.abs(df_results['Hedges_g']) >= thresh_val) & sig).sum()
            print(f"    Sig + {thresh_name} (|d|≥{thresh_val}): Cohen's={d_count}, Hedges'={g_count}")

        # Generate Cohen's d figure
        print(f"\n    Generating Cohen's d figure...")
        fig_path = create_effect_size_figure(df_results, dose_key, metric='cohens_d')
        print(f"      Saved: {fig_path.name}")
        generated_figures.append(fig_path)

        # Generate Hedges' g figure
        print(f"    Generating Hedges' g figure...")
        fig_path = create_effect_size_figure(df_results, dose_key, metric='hedges_g')
        print(f"      Saved: {fig_path.name}")
        generated_figures.append(fig_path)

    # Save comprehensive statistics table
    print_subsection("Creating Statistics Table")

    stats_rows = []
    for dose_key, df_results in all_results.items():
        df_results['Dose'] = dose_key
        stats_rows.append(df_results)

    if stats_rows:
        df_all_stats = pd.concat(stats_rows, ignore_index=True)

        # Reorder columns
        col_order = ['Dose', 'Gene', 'Protein', 'Cohens_d', 'Hedges_g', 'Correction_factor',
                     'logFC', 'FDR', 'Significant', 'n_vehicle', 'n_treatment']
        df_all_stats = df_all_stats[[c for c in col_order if c in df_all_stats.columns]]

        # Save
        stats_path = OUTPUT_DIR / 'fig_9_6_effect_size_statistics.tsv'
        df_all_stats.to_csv(stats_path, sep='\t', index=False)
        print(f"  Saved: {stats_path.name}")
        print(f"  Total rows: {len(df_all_stats)}")

    # Summary
    print_section_header("SUMMARY")
    print(f"\n  Figures generated: {len(generated_figures)}")
    for fig in generated_figures:
        print(f"    - {fig.name}")

    print(f"\n  Key findings:")
    for dose_key, df_results in all_results.items():
        sig_count = df_results['Significant'].sum()
        strong_d = ((np.abs(df_results['Cohens_d']) >= 1.5) & df_results['Significant']).sum()
        strong_g = ((np.abs(df_results['Hedges_g']) >= 1.5) & df_results['Significant']).sum()
        print(f"    {dose_key}: {sig_count} significant, {strong_d} strong (d), {strong_g} strong (g)")

    print("\n" + "=" * 60)
    print("  COMPLETE")
    print("=" * 60)


if __name__ == '__main__':
    main()
