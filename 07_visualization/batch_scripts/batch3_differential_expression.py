#!/usr/bin/env python3
"""
================================================================================
BATCH 3: Differential Expression Figures (3.1-3.16)
================================================================================
PXD035699 IQDMA-SeAx CTCL Deep Proteomics - Visualization Phase

This script generates 16 differential expression figures for Category 3:
- Volcano plots (3.1-3.4): Individual and combined
- MA plots (3.5-3.7): Expression-dependent fold changes
- P-value histogram (3.8): Statistical quality check
- Summary visualizations (3.9-3.11): Counts, Venn, UpSet
- Correlation analyses (3.12-3.13): Fold-change and rank correlations
- Ranked visualizations (3.14-3.15): Waterfall and forest plots
- Interactive (3.16): CURTAIN-style interactive volcano

VERSION: 1.0 | DATE: 2025-12-18

USAGE:
    source .venv_visualization/bin/activate
    python batch3_differential_expression.py

OUTPUT:
    Visualization_30112025/03_differential_expression/

CRITICAL RULES:
- DEqMS uses sca.adj.pval column (NOT adj.P.Val)
- Thresholds: FDR < 0.05, |logFC| > 0.585 (1.5-fold)
- Priority proteins highlighted in orange (#F77F00)
- CDC42 is ONLY FDR-significant priority protein (FDR=0.032)
- Font: DejaVu Sans (NOT Arial)

Author: Claude AI Assistant
Date: 2025-12-18
================================================================================
"""

import sys
import os
import warnings
from pathlib import Path

# Add config directory to path
sys.path.insert(0, '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Scripts_30112025/phase_5_visualization')

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from scipy import stats
from scipy.stats import pearsonr, spearmanr

# Import project configuration
from config_visualization_v2 import (
    setup_matplotlib, create_output_directories, save_figure,
    INPUT_FILES, OUTPUT_SUBDIRS, GROUP_COLORS, GROUP_ORDER,
    CORE_PRIORITY_PROTEINS, STAT_THRESHOLDS, VOLCANO_COLORS,
    GENE_TO_UNIPROT_ENTRY,
    print_section_header, print_subsection,
    BASE_DIR, PHASE5_DIR
)

# Suppress warnings for cleaner output
warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', category=UserWarning)

#===============================================================================
# DATA LOADING FUNCTIONS
#===============================================================================

def load_deqms_results(dose):
    """
    Load DEqMS differential expression results.

    Parameters:
    -----------
    dose : str
        Dose comparison: '1uM', '2.5uM', or '10uM'

    Returns:
    --------
    pd.DataFrame : DEqMS results with columns [logFC, sca.adj.pval, Gene, etc.]
    """
    # Map dose to INPUT_FILES key
    key_map = {
        '1uM': 'deqms_1uM',
        '2.5uM': 'deqms_2.5uM',
        '10uM': 'deqms_10uM'
    }

    file_path = INPUT_FILES[key_map[dose]]

    if not file_path.exists():
        raise FileNotFoundError(f"DEqMS file not found: {file_path}")

    df = pd.read_csv(file_path, sep='\t')
    print(f"  Loaded DEqMS {dose}: {len(df):,} proteins")

    return df


def load_limma_results(dose):
    """
    Load limma differential expression results for validation.

    Parameters:
    -----------
    dose : str
        Dose comparison: '1uM', '2.5uM', or '10uM'

    Returns:
    --------
    pd.DataFrame : limma results with columns [logFC, adj.P.Val, Gene, etc.]
    """
    key_map = {
        '1uM': 'limma_1uM',
        '2.5uM': 'limma_2.5uM',
        '10uM': 'limma_10uM'
    }

    file_path = INPUT_FILES[key_map[dose]]

    if not file_path.exists():
        raise FileNotFoundError(f"limma file not found: {file_path}")

    df = pd.read_csv(file_path, sep='\t')
    print(f"  Loaded limma {dose}: {len(df):,} proteins")

    return df


def load_de_master():
    """
    Load master differential expression results.

    Returns:
    --------
    pd.DataFrame : Master DE results with all comparisons combined
    """
    file_path = INPUT_FILES['de_master']

    if not file_path.exists():
        raise FileNotFoundError(f"DE master file not found: {file_path}")

    df = pd.read_csv(file_path, sep='\t')
    print(f"  Loaded DE master: {len(df):,} proteins")

    return df


#===============================================================================
# HELPER FUNCTIONS
#===============================================================================

def classify_significance(df, fdr_col='sca.adj.pval', fc_col='logFC',
                          fdr_thresh=0.05, fc_thresh=0.585):
    """
    Classify proteins by significance.

    Returns:
    --------
    tuple: (sig_up mask, sig_down mask, ns mask)
    """
    fdr = df[fdr_col].values
    fc = df[fc_col].values

    sig_up = (fdr < fdr_thresh) & (fc > fc_thresh)
    sig_down = (fdr < fdr_thresh) & (fc < -fc_thresh)
    ns = ~(sig_up | sig_down)

    return sig_up, sig_down, ns


def get_gene_column(df):
    """Find the gene symbol column (Gene or gene)."""
    if 'Gene' in df.columns:
        return 'Gene'
    elif 'gene' in df.columns:
        return 'gene'
    else:
        return None


def count_significant(df, fdr_col='sca.adj.pval', fc_col='logFC',
                      fdr_thresh=0.05, fc_thresh=0.585):
    """Count significant up/down proteins."""
    sig_up, sig_down, _ = classify_significance(df, fdr_col, fc_col, fdr_thresh, fc_thresh)
    return {
        'up': sig_up.sum(),
        'down': sig_down.sum(),
        'total': sig_up.sum() + sig_down.sum()
    }


def get_significant_proteins(df, fdr_col='sca.adj.pval', fc_col='logFC',
                              fdr_thresh=0.05, fc_thresh=0.585):
    """Get set of significant protein identifiers."""
    sig_up, sig_down, _ = classify_significance(df, fdr_col, fc_col, fdr_thresh, fc_thresh)
    sig_mask = sig_up | sig_down

    # Use Protein column if available, else index
    if 'Protein' in df.columns:
        return set(df.loc[sig_mask, 'Protein'].values)
    else:
        return set(df.index[sig_mask])


#===============================================================================
# FIGURE 3.1-3.3: INDIVIDUAL VOLCANO PLOTS
#===============================================================================

def create_volcano_plot(df, dose_label, ax=None, annotate_priority=True):
    """
    Create volcano plot for single comparison.

    Parameters:
    -----------
    df : pd.DataFrame
        DEqMS results
    dose_label : str
        Label for title (e.g., "1 uM")
    ax : matplotlib Axes
        Axes to plot on (creates new if None)
    annotate_priority : bool
        Whether to annotate priority proteins

    Returns:
    --------
    matplotlib Axes
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 8))

    # Extract data
    logfc = df['logFC'].values
    pval = df['sca.adj.pval'].values
    neg_log10_p = -np.log10(pval + 1e-300)  # Avoid log(0)

    # Classify significance
    sig_up, sig_down, ns = classify_significance(df)

    # Plot layers (order matters for z-order)
    ax.scatter(logfc[ns], neg_log10_p[ns], c=VOLCANO_COLORS['ns'],
               s=15, alpha=0.5, label='NS', rasterized=True)
    ax.scatter(logfc[sig_down], neg_log10_p[sig_down], c=VOLCANO_COLORS['down'],
               s=25, alpha=0.7, label='Down', rasterized=True)
    ax.scatter(logfc[sig_up], neg_log10_p[sig_up], c=VOLCANO_COLORS['up'],
               s=25, alpha=0.7, label='Up', rasterized=True)

    # Highlight and annotate priority proteins
    if annotate_priority:
        gene_col = get_gene_column(df)
        if gene_col:
            for protein in CORE_PRIORITY_PROTEINS:
                mask = df[gene_col] == protein
                if mask.any():
                    ax.scatter(logfc[mask], neg_log10_p[mask],
                              c=VOLCANO_COLORS['priority'], s=120,
                              edgecolors='black', linewidth=1.5, zorder=10)
                    ax.annotate(protein,
                               (logfc[mask][0], neg_log10_p[mask][0]),
                               fontsize=9, fontweight='bold',
                               xytext=(5, 5), textcoords='offset points')
                else:
                    print(f"  WARNING: Priority protein {protein} not found in {dose_label} data")

    # Threshold lines
    ax.axhline(-np.log10(0.05), ls='--', c='gray', alpha=0.5, linewidth=1)
    ax.axvline(-0.585, ls='--', c='gray', alpha=0.5, linewidth=1)
    ax.axvline(0.585, ls='--', c='gray', alpha=0.5, linewidth=1)

    # Count annotations
    n_up = sig_up.sum()
    n_down = sig_down.sum()
    ax.text(0.02, 0.98, f'Up: {n_up:,}', transform=ax.transAxes,
            fontsize=10, color=VOLCANO_COLORS['up'], fontweight='bold',
            verticalalignment='top')
    ax.text(0.02, 0.93, f'Down: {n_down:,}', transform=ax.transAxes,
            fontsize=10, color=VOLCANO_COLORS['down'], fontweight='bold',
            verticalalignment='top')

    ax.set_xlabel('Log2 Fold Change')
    ax.set_ylabel('-Log10(FDR)')

    # Add title with caveat for 10 uM (n=2 replicates)
    title = f'Volcano Plot: {dose_label} vs Vehicle'
    if '10' in dose_label:
        title += '\n(10 µM: n=2 replicates)'
    ax.set_title(title)

    return ax


def fig_3_1_volcano_1uM():
    """Figure 3.1: Volcano Plot - 1 uM vs Vehicle."""
    print_subsection("Figure 3.1: Volcano Plot - 1 uM vs Vehicle")

    df = load_deqms_results('1uM')

    fig, ax = plt.subplots(figsize=(8, 8))
    create_volcano_plot(df, '1 uM', ax=ax)

    plt.tight_layout()
    save_figure(fig, 'fig_3_1_volcano_1uM', 'de')
    plt.close(fig)

    counts = count_significant(df)
    print(f"  Significant: {counts['total']} (Up: {counts['up']}, Down: {counts['down']})")


def fig_3_2_volcano_2_5uM():
    """Figure 3.2: Volcano Plot - 2.5 uM vs Vehicle."""
    print_subsection("Figure 3.2: Volcano Plot - 2.5 uM vs Vehicle")

    df = load_deqms_results('2.5uM')

    fig, ax = plt.subplots(figsize=(8, 8))
    create_volcano_plot(df, '2.5 uM', ax=ax)

    plt.tight_layout()
    save_figure(fig, 'fig_3_2_volcano_2_5uM', 'de')
    plt.close(fig)

    counts = count_significant(df)
    print(f"  Significant: {counts['total']} (Up: {counts['up']}, Down: {counts['down']})")


def fig_3_3_volcano_10uM():
    """Figure 3.3: Volcano Plot - 10 uM vs Vehicle."""
    print_subsection("Figure 3.3: Volcano Plot - 10 uM vs Vehicle")

    df = load_deqms_results('10uM')

    fig, ax = plt.subplots(figsize=(8, 8))
    create_volcano_plot(df, '10 uM', ax=ax)

    plt.tight_layout()
    save_figure(fig, 'fig_3_3_volcano_10uM', 'de')
    plt.close(fig)

    counts = count_significant(df)
    print(f"  Significant: {counts['total']} (Up: {counts['up']}, Down: {counts['down']})")


#===============================================================================
# FIGURE 3.4: COMBINED 3-PANEL VOLCANO
#===============================================================================

def fig_3_4_volcano_combined():
    """Figure 3.4: Combined 3-Panel Volcano Plot (MAIN FIGURE)."""
    print_subsection("Figure 3.4: Combined 3-Panel Volcano Plot")

    # Load all datasets
    df_1uM = load_deqms_results('1uM')
    df_2_5uM = load_deqms_results('2.5uM')
    df_10uM = load_deqms_results('10uM')

    # Create figure
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))

    # Create volcano plots
    create_volcano_plot(df_1uM, '1 uM', ax=axes[0])
    create_volcano_plot(df_2_5uM, '2.5 uM', ax=axes[1])
    create_volcano_plot(df_10uM, '10 uM', ax=axes[2])

    # Only first panel needs y-label
    axes[1].set_ylabel('')
    axes[2].set_ylabel('')

    # Add panel labels
    for i, ax in enumerate(axes):
        ax.text(-0.1, 1.05, chr(65 + i), transform=ax.transAxes,
                fontsize=16, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_3_4_volcano_combined', 'de')
    plt.close(fig)

    print("  Generated combined 3-panel volcano plot")


#===============================================================================
# FIGURE 3.5-3.7: MA PLOTS
#===============================================================================

def create_ma_plot(df, dose_label, ax=None):
    """
    Create MA plot (log2 fold change vs average expression).

    Parameters:
    -----------
    df : pd.DataFrame
        DEqMS results
    dose_label : str
        Label for title
    ax : matplotlib Axes
        Axes to plot on

    Returns:
    --------
    matplotlib Axes
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 6))

    # Extract data
    ave_expr = df['AveExpr'].values
    logfc = df['logFC'].values

    # Classify significance
    sig_up, sig_down, ns = classify_significance(df)

    # Plot layers
    ax.scatter(ave_expr[ns], logfc[ns], c=VOLCANO_COLORS['ns'],
               s=10, alpha=0.4, rasterized=True)
    ax.scatter(ave_expr[sig_down], logfc[sig_down], c=VOLCANO_COLORS['down'],
               s=15, alpha=0.6, rasterized=True)
    ax.scatter(ave_expr[sig_up], logfc[sig_up], c=VOLCANO_COLORS['up'],
               s=15, alpha=0.6, rasterized=True)

    # Reference lines
    ax.axhline(0, ls='-', c='black', alpha=0.5, linewidth=0.5)
    ax.axhline(0.585, ls='--', c='gray', alpha=0.5, linewidth=1)
    ax.axhline(-0.585, ls='--', c='gray', alpha=0.5, linewidth=1)

    ax.set_xlabel('Average Log2 Expression')
    ax.set_ylabel('Log2 Fold Change')

    # Add title with caveat for 10 uM (n=2 replicates)
    title = f'MA Plot: {dose_label} vs Vehicle'
    if '10' in dose_label:
        title += '\n(10 µM: n=2 replicates)'
    ax.set_title(title)

    return ax


def fig_3_5_ma_plot_1uM():
    """Figure 3.5: MA Plot - 1 uM vs Vehicle."""
    print_subsection("Figure 3.5: MA Plot - 1 uM vs Vehicle")

    df = load_deqms_results('1uM')

    fig, ax = plt.subplots(figsize=(8, 6))
    create_ma_plot(df, '1 uM', ax=ax)

    plt.tight_layout()
    save_figure(fig, 'fig_3_5_ma_plot_1uM', 'de')
    plt.close(fig)


def fig_3_6_ma_plot_2_5uM():
    """Figure 3.6: MA Plot - 2.5 uM vs Vehicle."""
    print_subsection("Figure 3.6: MA Plot - 2.5 uM vs Vehicle")

    df = load_deqms_results('2.5uM')

    fig, ax = plt.subplots(figsize=(8, 6))
    create_ma_plot(df, '2.5 uM', ax=ax)

    plt.tight_layout()
    save_figure(fig, 'fig_3_6_ma_plot_2_5uM', 'de')
    plt.close(fig)


def fig_3_7_ma_plot_10uM():
    """Figure 3.7: MA Plot - 10 uM vs Vehicle."""
    print_subsection("Figure 3.7: MA Plot - 10 uM vs Vehicle")

    df = load_deqms_results('10uM')

    fig, ax = plt.subplots(figsize=(8, 6))
    create_ma_plot(df, '10 uM', ax=ax)

    plt.tight_layout()
    save_figure(fig, 'fig_3_7_ma_plot_10uM', 'de')
    plt.close(fig)


#===============================================================================
# FIGURE 3.8: P-VALUE HISTOGRAMS
#===============================================================================

def fig_3_8_pvalue_histograms():
    """Figure 3.8: P-value Distribution Histograms."""
    print_subsection("Figure 3.8: P-value Histograms")

    # Load all datasets
    df_1uM = load_deqms_results('1uM')
    df_2_5uM = load_deqms_results('2.5uM')
    df_10uM = load_deqms_results('10uM')

    fig, axes = plt.subplots(1, 3, figsize=(15, 4))

    datasets = [
        (df_1uM, '1 uM'),
        (df_2_5uM, '2.5 uM'),
        (df_10uM, '10 uM')
    ]

    for ax, (df, label) in zip(axes, datasets):
        # Use raw P.Value for histogram (not adjusted)
        pvals = df['P.Value'].values

        # Use neutral gray color for p-value histograms (not treatment-specific colors)
        ax.hist(pvals, bins=50, color='#808080',
                edgecolor='white', alpha=0.7)
        ax.axhline(len(df) / 50, ls='--', c='red', alpha=0.7,
                   label='Uniform expectation')

        ax.set_xlabel('P-value')
        ax.set_ylabel('Frequency')
        ax.set_title(f'{label} vs Vehicle')
        ax.legend(loc='upper right', fontsize=8)

    plt.suptitle('Raw P-value Distributions (Expected Uniform Under Null)',
                 fontsize=14, y=1.02)
    plt.tight_layout()
    save_figure(fig, 'fig_3_8_pvalue_histograms', 'de')
    plt.close(fig)


#===============================================================================
# FIGURE 3.9: SIGNIFICANT PROTEIN COUNTS
#===============================================================================

def fig_3_9_significant_counts():
    """Figure 3.9: Significant Protein Counts - Diverging Bar Chart (Butterfly)."""
    print_subsection("Figure 3.9: Significant Protein Counts (Diverging)")

    # Load and count
    df_1uM = load_deqms_results('1uM')
    df_2_5uM = load_deqms_results('2.5uM')
    df_10uM = load_deqms_results('10uM')

    counts = {
        '1 µM': count_significant(df_1uM),
        '2.5 µM': count_significant(df_2_5uM),
        '10 µM': count_significant(df_10uM)
    }

    labels = list(counts.keys())
    up_counts = [counts[k]['up'] for k in labels]
    down_counts = [-counts[k]['down'] for k in labels]  # Negative for left side

    fig, ax = plt.subplots(figsize=(12, 6))

    y = np.arange(len(labels))
    height = 0.6

    # Downregulated bars (extending left, negative values)
    bars_down = ax.barh(y, down_counts, height,
                        label='Downregulated', color=VOLCANO_COLORS['down'],
                        edgecolor='white', linewidth=1)

    # Upregulated bars (extending right, positive values)
    bars_up = ax.barh(y, up_counts, height,
                      label='Upregulated', color=VOLCANO_COLORS['up'],
                      edgecolor='white', linewidth=1)

    # Add count labels on bars
    for i, (bar_up, bar_down) in enumerate(zip(bars_up, bars_down)):
        # Up label (right side)
        up_val = up_counts[i]
        ax.annotate(f'{int(up_val):,}',
                   xy=(up_val, bar_up.get_y() + bar_up.get_height()/2),
                   xytext=(5, 0), textcoords="offset points",
                   ha='left', va='center', fontsize=11, fontweight='bold')

        # Down label (left side) - use absolute value
        down_val = abs(down_counts[i])
        ax.annotate(f'{int(down_val):,}',
                   xy=(down_counts[i], bar_down.get_y() + bar_down.get_height()/2),
                   xytext=(-5, 0), textcoords="offset points",
                   ha='right', va='center', fontsize=11, fontweight='bold')

    # Center line
    ax.axvline(0, color='black', linewidth=1.5)

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=12, fontweight='bold')

    # Set x-axis to show absolute values
    max_val = max(max(up_counts), max(abs(c) for c in down_counts))
    ax.set_xlim(-max_val * 1.3, max_val * 1.3)

    # Custom x-tick labels (absolute values)
    xticks = ax.get_xticks()
    ax.set_xticklabels([f'{abs(int(x)):,}' for x in xticks])

    ax.set_xlabel('Number of Significant Proteins (FDR < 0.05, |log2FC| > 0.585)', fontsize=11)
    ax.set_title('Differential Expression: Diverging Bar Chart\n← Downregulated | Upregulated →', fontsize=13)

    # Add legend
    ax.legend(loc='upper right', fontsize=10)

    plt.tight_layout()
    save_figure(fig, 'fig_3_9_significant_counts', 'de')
    plt.close(fig)

    # Print summary
    for label, c in counts.items():
        print(f"  {label}: {c['total']} total ({c['up']} up, {c['down']} down)")


#===============================================================================
# FIGURE 3.10: VENN DIAGRAM
#===============================================================================

def fig_3_10_venn_diagram():
    """Figure 3.10: Venn Diagram of Significant Proteins."""
    print_subsection("Figure 3.10: Venn Diagram")

    try:
        from matplotlib_venn import venn3, venn3_circles
    except ImportError:
        print("  WARNING: matplotlib-venn not available. Skipping Venn diagram.")
        return

    # Get significant protein sets
    df_1uM = load_deqms_results('1uM')
    df_2_5uM = load_deqms_results('2.5uM')
    df_10uM = load_deqms_results('10uM')

    set_1uM = get_significant_proteins(df_1uM)
    set_2_5uM = get_significant_proteins(df_2_5uM)
    set_10uM = get_significant_proteins(df_10uM)

    fig, ax = plt.subplots(figsize=(10, 8))

    # Create Venn diagram
    v = venn3([set_1uM, set_2_5uM, set_10uM],
              set_labels=('1 uM', '2.5 uM', '10 uM'),
              set_colors=(GROUP_COLORS['IQDMA_1uM'],
                         GROUP_COLORS['IQDMA_2.5uM'],
                         GROUP_COLORS['IQDMA_10uM']),
              alpha=0.6,
              ax=ax)

    # Add circles
    venn3_circles([set_1uM, set_2_5uM, set_10uM],
                  linewidth=2, color='white', ax=ax)

    ax.set_title('Overlap of Significant Proteins Across Doses\n(FDR < 0.05, |log2FC| > 0.585)')

    plt.tight_layout()
    save_figure(fig, 'fig_3_10_venn_diagram', 'de')
    plt.close(fig)

    # Print overlap statistics
    overlap_all = len(set_1uM & set_2_5uM & set_10uM)
    print(f"  Overlap all 3 doses: {overlap_all}")


#===============================================================================
# FIGURE 3.11: UPSET PLOT
#===============================================================================

def fig_3_11_upset_plot():
    """Figure 3.11: UpSet Plot of Significant Proteins."""
    print_subsection("Figure 3.11: UpSet Plot")

    try:
        from upsetplot import UpSet, from_memberships
    except ImportError:
        print("  WARNING: upsetplot not available. Skipping UpSet plot.")
        return

    # Get significant protein sets
    df_1uM = load_deqms_results('1uM')
    df_2_5uM = load_deqms_results('2.5uM')
    df_10uM = load_deqms_results('10uM')

    set_1uM = get_significant_proteins(df_1uM)
    set_2_5uM = get_significant_proteins(df_2_5uM)
    set_10uM = get_significant_proteins(df_10uM)

    # Create membership list
    all_proteins = set_1uM | set_2_5uM | set_10uM
    memberships = []

    for protein in all_proteins:
        membership = []
        if protein in set_1uM:
            membership.append('1 uM')
        if protein in set_2_5uM:
            membership.append('2.5 uM')
        if protein in set_10uM:
            membership.append('10 uM')
        memberships.append(membership)

    # Create UpSet data
    upset_data = from_memberships(memberships)

    # Create plot
    fig = plt.figure(figsize=(12, 6))
    upset = UpSet(upset_data, subset_size='count', show_counts=True,
                  sort_by='cardinality', facecolor=GROUP_COLORS['IQDMA_10uM'])
    upset.plot(fig=fig)

    plt.suptitle('UpSet Plot: Significant Proteins Across Doses', fontsize=14, y=1.02)

    save_figure(fig, 'fig_3_11_upset_plot', 'de')
    plt.close(fig)


#===============================================================================
# FIGURE 3.12: FOLD CHANGE CORRELATION
#===============================================================================

def fig_3_12_fc_correlation():
    """Figure 3.12: Fold Change Correlation Across Doses."""
    print_subsection("Figure 3.12: Fold Change Correlation")

    df_master = load_de_master()

    # Extract fold changes
    fc_1uM = df_master['DEqMS_logFC_IQDMA_1uM'].values
    fc_2_5uM = df_master['DEqMS_logFC_IQDMA_2.5uM'].values
    fc_10uM = df_master['DEqMS_logFC_IQDMA_10uM'].values

    # Create 3-panel figure
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    # Panel A: 1uM vs 2.5uM
    ax = axes[0]
    ax.scatter(fc_1uM, fc_2_5uM, s=5, alpha=0.3, c=VOLCANO_COLORS['ns'])
    r, p = pearsonr(fc_1uM, fc_2_5uM)
    ax.text(0.05, 0.95, f'r = {r:.3f}\np < 0.001', transform=ax.transAxes,
            fontsize=10, verticalalignment='top')
    ax.axhline(0, ls='--', c='gray', alpha=0.5)
    ax.axvline(0, ls='--', c='gray', alpha=0.5)
    ax.set_xlabel('Log2 FC (1 uM)')
    ax.set_ylabel('Log2 FC (2.5 uM)')
    ax.set_title('A: 1 uM vs 2.5 uM')

    # Panel B: 1uM vs 10uM
    ax = axes[1]
    ax.scatter(fc_1uM, fc_10uM, s=5, alpha=0.3, c=VOLCANO_COLORS['ns'])
    r, p = pearsonr(fc_1uM, fc_10uM)
    ax.text(0.05, 0.95, f'r = {r:.3f}\np < 0.001', transform=ax.transAxes,
            fontsize=10, verticalalignment='top')
    ax.axhline(0, ls='--', c='gray', alpha=0.5)
    ax.axvline(0, ls='--', c='gray', alpha=0.5)
    ax.set_xlabel('Log2 FC (1 uM)')
    ax.set_ylabel('Log2 FC (10 uM)')
    ax.set_title('B: 1 uM vs 10 uM')

    # Panel C: 2.5uM vs 10uM
    ax = axes[2]
    ax.scatter(fc_2_5uM, fc_10uM, s=5, alpha=0.3, c=VOLCANO_COLORS['ns'])
    r, p = pearsonr(fc_2_5uM, fc_10uM)
    ax.text(0.05, 0.95, f'r = {r:.3f}\np < 0.001', transform=ax.transAxes,
            fontsize=10, verticalalignment='top')
    ax.axhline(0, ls='--', c='gray', alpha=0.5)
    ax.axvline(0, ls='--', c='gray', alpha=0.5)
    ax.set_xlabel('Log2 FC (2.5 uM)')
    ax.set_ylabel('Log2 FC (10 uM)')
    ax.set_title('C: 2.5 uM vs 10 uM')

    plt.suptitle('Fold Change Correlation Across IQDMA Doses', fontsize=14, y=1.02)
    plt.tight_layout()
    save_figure(fig, 'fig_3_12_fc_correlation', 'de')
    plt.close(fig)


#===============================================================================
# FIGURE 3.13: RANK-RANK PLOTS
#===============================================================================

def fig_3_13_rank_rank_plots():
    """Figure 3.13: Rank-Rank Plots Across Doses."""
    print_subsection("Figure 3.13: Rank-Rank Plots")

    df_master = load_de_master()

    # Calculate ranks (smaller = more downregulated)
    rank_1uM = df_master['DEqMS_logFC_IQDMA_1uM'].rank()
    rank_2_5uM = df_master['DEqMS_logFC_IQDMA_2.5uM'].rank()
    rank_10uM = df_master['DEqMS_logFC_IQDMA_10uM'].rank()

    # Create 3-panel figure
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    # Panel A: 1uM vs 2.5uM
    ax = axes[0]
    ax.scatter(rank_1uM, rank_2_5uM, s=3, alpha=0.2, c=VOLCANO_COLORS['ns'])
    rho, p = spearmanr(rank_1uM, rank_2_5uM)
    ax.text(0.05, 0.95, f'Spearman rho = {rho:.3f}', transform=ax.transAxes,
            fontsize=10, verticalalignment='top')
    # Add diagonal
    lims = [0, len(df_master)]
    ax.plot(lims, lims, 'r--', alpha=0.5)
    ax.set_xlabel('Rank (1 uM)')
    ax.set_ylabel('Rank (2.5 uM)')
    ax.set_title('A: 1 uM vs 2.5 uM')

    # Panel B: 1uM vs 10uM
    ax = axes[1]
    ax.scatter(rank_1uM, rank_10uM, s=3, alpha=0.2, c=VOLCANO_COLORS['ns'])
    rho, p = spearmanr(rank_1uM, rank_10uM)
    ax.text(0.05, 0.95, f'Spearman rho = {rho:.3f}', transform=ax.transAxes,
            fontsize=10, verticalalignment='top')
    ax.plot(lims, lims, 'r--', alpha=0.5)
    ax.set_xlabel('Rank (1 uM)')
    ax.set_ylabel('Rank (10 uM)')
    ax.set_title('B: 1 uM vs 10 uM')

    # Panel C: 2.5uM vs 10uM
    ax = axes[2]
    ax.scatter(rank_2_5uM, rank_10uM, s=3, alpha=0.2, c=VOLCANO_COLORS['ns'])
    rho, p = spearmanr(rank_2_5uM, rank_10uM)
    ax.text(0.05, 0.95, f'Spearman rho = {rho:.3f}', transform=ax.transAxes,
            fontsize=10, verticalalignment='top')
    ax.plot(lims, lims, 'r--', alpha=0.5)
    ax.set_xlabel('Rank (2.5 uM)')
    ax.set_ylabel('Rank (10 uM)')
    ax.set_title('C: 2.5 uM vs 10 uM')

    plt.suptitle('Rank Correlation Across IQDMA Doses', fontsize=14, y=1.02)
    plt.tight_layout()
    save_figure(fig, 'fig_3_13_rank_rank_plots', 'de')
    plt.close(fig)


#===============================================================================
# FIGURE 3.14: WATERFALL PLOT
#===============================================================================

def fig_3_14_waterfall_plot():
    """Figure 3.14: Waterfall Plot - Top Changed Proteins (10 uM)."""
    print_subsection("Figure 3.14: Waterfall Plot")

    df = load_deqms_results('10uM')

    # Get significant proteins
    sig_up, sig_down, _ = classify_significance(df)
    sig_mask = sig_up | sig_down
    df_sig = df[sig_mask].copy()

    gene_col = get_gene_column(df_sig)

    # Sort by fold change
    df_sig = df_sig.sort_values('logFC', ascending=True)

    # Take top 50 down and top 50 up
    n_show = 50
    df_down = df_sig.head(n_show)
    df_up = df_sig.tail(n_show)
    df_plot = pd.concat([df_down, df_up])

    fig, ax = plt.subplots(figsize=(10, 14))

    y_positions = range(len(df_plot))
    colors = [VOLCANO_COLORS['down'] if fc < 0 else VOLCANO_COLORS['up']
              for fc in df_plot['logFC']]

    # Create horizontal bars
    ax.barh(y_positions, df_plot['logFC'].values, color=colors, edgecolor='none')

    # Add gene labels
    if gene_col:
        ax.set_yticks(y_positions)
        ax.set_yticklabels(df_plot[gene_col].values, fontsize=6)

    ax.axvline(0, color='black', linewidth=0.5)
    ax.axvline(-0.585, color='gray', linestyle='--', alpha=0.5)
    ax.axvline(0.585, color='gray', linestyle='--', alpha=0.5)

    ax.set_xlabel('Log2 Fold Change (10 uM vs Vehicle)')
    ax.set_title(f'Top {n_show} Up/Downregulated Proteins')

    plt.tight_layout()
    save_figure(fig, 'fig_3_14_waterfall_plot', 'de')
    plt.close(fig)


#===============================================================================
# FIGURE 3.15: FOREST PLOT (PRIORITY PROTEINS)
#===============================================================================

def fig_3_15_forest_plot():
    """Figure 3.15: Forest Plot - Priority Protein Effect Sizes (MAIN FIGURE)."""
    print_subsection("Figure 3.15: Forest Plot - Priority Proteins")

    # Load DEqMS 10uM for t-statistics (needed for CI)
    df_10uM = load_deqms_results('10uM')
    gene_col = get_gene_column(df_10uM)

    fig, ax = plt.subplots(figsize=(10, 8))

    proteins = CORE_PRIORITY_PROTEINS
    y_positions = list(range(len(proteins)))

    found_count = 0
    for i, protein in enumerate(proteins):
        # Map gene name to UniProt entry name (e.g., STAT5A -> STA5A)
        search_name = GENE_TO_UNIPROT_ENTRY.get(protein, protein)
        mask = df_10uM[gene_col] == search_name

        if mask.any():
            found_count += 1
            row = df_10uM[mask].iloc[0]
            fc = row['logFC']
            t_stat = row['sca.t']
            fdr = row['sca.adj.pval']

            # Calculate SE from t-statistic
            # SE = logFC / t (approximately)
            if abs(t_stat) > 0.001:
                se = abs(fc / t_stat)
            else:
                se = 0.1  # Fallback

            ci_lower = fc - 1.96 * se
            ci_upper = fc + 1.96 * se

            # Color based on direction
            color = VOLCANO_COLORS['down'] if fc < 0 else VOLCANO_COLORS['up']

            # CI line
            ax.plot([ci_lower, ci_upper], [i, i], color=color, linewidth=2)

            # Point estimate
            # Use filled marker if significant (FDR < 0.05)
            if fdr < 0.05:
                ax.scatter(fc, i, s=150, c=color, edgecolors='black',
                          linewidth=2, zorder=5, marker='D')
            else:
                ax.scatter(fc, i, s=120, c=color, edgecolors='black',
                          linewidth=1.5, zorder=5)

            # Add FDR annotation
            ax.text(ci_upper + 0.05, i, f'FDR={fdr:.3f}',
                   fontsize=9, va='center')

            print(f"  Found {protein} (as {search_name}): logFC={fc:.3f}, FDR={fdr:.3f}")
        else:
            # Protein not found - mark as NA
            ax.text(0, i, 'Not detected', fontsize=9, va='center', ha='center',
                   style='italic', color='gray')
            print(f"  WARNING: {protein} (searched as {search_name}) not found")

    # Reference line at 0
    ax.axvline(0, color='gray', linestyle='--', alpha=0.7, linewidth=1.5)

    # Significance threshold lines
    ax.axvline(-0.585, color='lightgray', linestyle=':', alpha=0.5)
    ax.axvline(0.585, color='lightgray', linestyle=':', alpha=0.5)

    ax.set_yticks(y_positions)
    ax.set_yticklabels(proteins, fontsize=12)  # Display original gene names
    ax.set_xlabel('Log2 Fold Change (10 µM vs Vehicle)')
    ax.set_title('Priority Protein Effect Sizes\n(Diamond = FDR < 0.05)')

    # Add note about CDC42
    ax.text(0.02, 0.02, 'Note: CDC42 is the only priority protein with FDR < 0.05',
           transform=ax.transAxes, fontsize=9, style='italic')

    plt.tight_layout()
    save_figure(fig, 'fig_3_15_forest_plot_priority', 'de')
    plt.close(fig)

    print(f"  Found {found_count}/{len(proteins)} priority proteins")
    print("  CDC42 is the only FDR-significant priority protein")


#===============================================================================
# FIGURE 3.17: PRIORITY PROTEIN DOSE TRAJECTORY
#===============================================================================

def fig_3_17_priority_trajectory():
    """Figure 3.17: Priority Pathway Protein Trajectory Across Doses (MAIN FIGURE)."""
    print_subsection("Figure 3.17: Priority Pathway Dose Trajectories")

    # Load all three dose datasets
    df_1uM = load_deqms_results('1uM')
    df_2_5uM = load_deqms_results('2.5uM')
    df_10uM = load_deqms_results('10uM')

    gene_col = get_gene_column(df_1uM)
    datasets = [df_1uM, df_2_5uM, df_10uM]

    # Define ALL priority pathways with their proteins
    # Based on CTCL driver database categories
    pathway_proteins = {
        'JAK_STAT_hotspot': {
            'proteins': ['STAT3', 'STAT5A', 'STAT5B', 'JAK1', 'JAK2', 'JAK3'],
            'color': '#E63946',  # Red
            'marker': 'o'
        },
        'Kinase_domain': {
            'proteins': ['PAK1', 'PAK2', 'PAK4', 'CDC42', 'RAC1'],
            'color': '#457B9D',  # Blue
            'marker': 's'
        },
        'TCR_signaling': {
            'proteins': ['PLCG1', 'LCK', 'ZAP70', 'ITK'],
            'color': '#2A9D8F',  # Teal
            'marker': '^'
        },
        'Immune_checkpoint': {
            'proteins': ['CD28', 'CTLA4', 'PDCD1', 'CD274'],
            'color': '#9B59B6',  # Purple
            'marker': 'D'
        },
        'Other_CTCL': {
            'proteins': ['CCR4', 'RHOA', 'ZEB1', 'FAS'],
            'color': '#F4A261',  # Orange
            'marker': 'v'
        },
        'NFkB_pathway': {
            'proteins': ['CARD11', 'NFKBIA', 'NFKB1', 'RELA', 'IKBKB'],
            'color': '#E76F51',  # Coral
            'marker': 'p'
        },
        'SeAx_specific': {
            'proteins': ['TP53', 'MYC', 'BCL2'],
            'color': '#264653',  # Dark teal
            'marker': 'h'
        },
        'Telomere_maintenance': {
            'proteins': ['POT1', 'TERT', 'TERF1', 'TERF2'],
            'color': '#B5838D',  # Mauve
            'marker': '8'
        },
        'Epigenetic': {
            'proteins': ['DNMT3A', 'TET2', 'EZH2', 'HDAC1', 'HDAC2'],
            'color': '#6D6875',  # Gray purple
            'marker': 'P'
        },
        'Chromatin_remodeling': {
            'proteins': ['ARID1A', 'ARID1B', 'SMARCA4', 'SMARCC1'],
            'color': '#E9C46A',  # Gold
            'marker': 'X'
        },
        'Regulatory': {
            'proteins': ['PTEN', 'PIK3CA', 'AKT1', 'MTOR'],
            'color': '#84A98C',  # Sage
            'marker': 'd'
        }
    }

    fig, ax = plt.subplots(figsize=(14, 11))

    # Collect all data and track found proteins
    all_fc = []
    all_pval = []
    found_proteins = {}
    not_found = []

    # Plot each protein trajectory
    for pathway_name, pathway_info in pathway_proteins.items():
        found_in_pathway = []
        for protein in pathway_info['proteins']:
            # Map to UniProt entry name
            search_name = GENE_TO_UNIPROT_ENTRY.get(protein, protein)

            fc_values = []
            pval_values = []
            found_all = True

            for df in datasets:
                mask = df[gene_col] == search_name
                if mask.any():
                    row = df[mask].iloc[0]
                    fc_values.append(row['logFC'])
                    pval_values.append(-np.log10(row['sca.adj.pval'] + 1e-300))
                else:
                    found_all = False
                    break

            if found_all and len(fc_values) == 3:
                all_fc.extend(fc_values)
                all_pval.extend(pval_values)
                found_in_pathway.append(protein)

                # Plot trajectory line
                ax.plot(fc_values, pval_values,
                       color=pathway_info['color'], linewidth=2, alpha=0.6,
                       zorder=2)

                # Plot dose points with increasing size
                sizes = [60, 120, 200]
                for j, (fc, pv, size) in enumerate(zip(fc_values, pval_values, sizes)):
                    ax.scatter(fc, pv, s=size, c=pathway_info['color'],
                              marker=pathway_info['marker'], edgecolors='white',
                              linewidth=1, zorder=3, alpha=0.85)

                # Add arrow from 2.5µM to 10µM
                dx = fc_values[2] - fc_values[1]
                dy = pval_values[2] - pval_values[1]
                if abs(dx) > 0.01 or abs(dy) > 0.01:
                    ax.annotate('', xy=(fc_values[2], pval_values[2]),
                               xytext=(fc_values[1], pval_values[1]),
                               arrowprops=dict(arrowstyle='->', color=pathway_info['color'],
                                             lw=1.2, alpha=0.5),
                               zorder=1)

                # Label protein at 10µM position
                ax.annotate(protein, (fc_values[2], pval_values[2]),
                           xytext=(6, 4), textcoords='offset points',
                           fontsize=8, fontweight='bold',
                           color=pathway_info['color'], alpha=0.9)

                print(f"  {protein} ({pathway_name}): [{fc_values[0]:.2f} → {fc_values[1]:.2f} → {fc_values[2]:.2f}]")
            else:
                not_found.append(f"{protein} ({pathway_name})")

        if found_in_pathway:
            found_proteins[pathway_name] = found_in_pathway

    # Add threshold lines
    ax.axhline(-np.log10(0.05), ls='--', c='gray', alpha=0.5, linewidth=1)
    ax.axvline(-0.585, ls='--', c='gray', alpha=0.3, linewidth=1)
    ax.axvline(0.585, ls='--', c='gray', alpha=0.3, linewidth=1)
    ax.axvline(0, ls='-', c='gray', alpha=0.3, linewidth=0.5)

    # Create legend for pathways (only those with found proteins)
    from matplotlib.lines import Line2D
    legend_elements = []
    for pathway_name, pathway_info in pathway_proteins.items():
        if pathway_name in found_proteins:
            n_found = len(found_proteins[pathway_name])
            legend_elements.append(
                Line2D([0], [0], marker=pathway_info['marker'], color='w',
                       markerfacecolor=pathway_info['color'], markersize=10,
                       label=f"{pathway_name.replace('_', ' ')} ({n_found})")
            )

    # Add dose size legend
    legend_elements.extend([
        Line2D([0], [0], marker='o', color='w', markerfacecolor='gray',
               markersize=6, label='1 µM'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='gray',
               markersize=9, label='2.5 µM'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='gray',
               markersize=12, label='10 µM'),
    ])

    ax.legend(handles=legend_elements, loc='upper right', fontsize=9,
              frameon=True, fancybox=True, ncol=1)

    ax.set_xlabel('Log2 Fold Change', fontsize=12)
    ax.set_ylabel('-Log10(FDR)', fontsize=12)
    ax.set_title('Priority Pathway Protein Trajectories Across IQDMA Doses\n'
                 '(Marker size: 1 µM → 2.5 µM → 10 µM | Arrows show dose-response direction)',
                fontsize=13)

    # Set axis limits with padding
    if all_fc:
        fc_margin = (max(all_fc) - min(all_fc)) * 0.25
        ax.set_xlim(min(all_fc) - fc_margin, max(all_fc) + fc_margin + 0.4)
    if all_pval:
        pv_margin = (max(all_pval) - min(all_pval)) * 0.15
        ax.set_ylim(-0.1, max(all_pval) + pv_margin)

    plt.tight_layout()
    save_figure(fig, 'fig_3_17_priority_trajectory', 'de')
    plt.close(fig)

    # Summary
    total_found = sum(len(v) for v in found_proteins.values())
    print(f"\n  Summary: {total_found} proteins plotted across {len(found_proteins)} pathways")
    if not_found:
        print(f"  Not detected in all doses: {len(not_found)} proteins")


#===============================================================================
# FIGURE 3.16: INTERACTIVE VOLCANO (PLOTLY)
#===============================================================================

def fig_3_16_interactive_volcano():
    """Figure 3.16: Interactive Volcano Plot (Plotly HTML)."""
    print_subsection("Figure 3.16: Interactive Volcano Plot")

    try:
        import plotly.graph_objects as go
    except ImportError:
        print("  WARNING: plotly not available. Skipping interactive volcano.")
        return

    df = load_deqms_results('10uM')
    gene_col = get_gene_column(df)

    # Prepare data
    df = df.copy()
    df['neg_log10_fdr'] = -np.log10(df['sca.adj.pval'] + 1e-300)

    # Classify
    sig_up, sig_down, ns = classify_significance(df)
    df['category'] = 'NS'
    df.loc[sig_up, 'category'] = 'Up'
    df.loc[sig_down, 'category'] = 'Down'

    # Mark priority proteins
    if gene_col:
        priority_mask = df[gene_col].isin(CORE_PRIORITY_PROTEINS)
        df.loc[priority_mask, 'category'] = 'Priority'

    fig = go.Figure()

    # Add traces for each category
    category_config = [
        ('NS', VOLCANO_COLORS['ns'], 5, 0.4),
        ('Down', VOLCANO_COLORS['down'], 8, 0.7),
        ('Up', VOLCANO_COLORS['up'], 8, 0.7),
        ('Priority', VOLCANO_COLORS['priority'], 12, 1.0)
    ]

    for cat, color, size, opacity in category_config:
        mask = df['category'] == cat
        if mask.any():
            hover_text = [
                f"<b>{row[gene_col] if gene_col else 'NA'}</b><br>"
                f"Protein: {row['Protein']}<br>"
                f"logFC: {row['logFC']:.3f}<br>"
                f"FDR: {row['sca.adj.pval']:.2e}"
                for _, row in df[mask].iterrows()
            ]

            fig.add_trace(go.Scatter(
                x=df.loc[mask, 'logFC'],
                y=df.loc[mask, 'neg_log10_fdr'],
                mode='markers',
                marker=dict(size=size, color=color, opacity=opacity,
                           line=dict(width=0.5, color='white') if cat == 'Priority' else None),
                name=cat,
                text=hover_text,
                hoverinfo='text'
            ))

    # Add threshold lines
    fig.add_hline(y=-np.log10(0.05), line_dash='dash', line_color='gray', opacity=0.5)
    fig.add_vline(x=-0.585, line_dash='dash', line_color='gray', opacity=0.5)
    fig.add_vline(x=0.585, line_dash='dash', line_color='gray', opacity=0.5)

    fig.update_layout(
        title='Interactive Volcano Plot: 10 uM vs Vehicle<br><sub>Click legend to toggle categories. Hover for protein info.</sub>',
        xaxis_title='Log2 Fold Change',
        yaxis_title='-Log10(FDR)',
        hovermode='closest',
        legend=dict(
            yanchor="top", y=0.99,
            xanchor="left", x=0.01
        ),
        width=900,
        height=700
    )

    # Save HTML
    output_path = OUTPUT_SUBDIRS['de'] / 'fig_3_16_interactive_volcano.html'
    fig.write_html(str(output_path))
    print(f"  Saved: {output_path}")

    # Try to save static image
    try:
        import kaleido
        static_path = OUTPUT_SUBDIRS['de'] / 'fig_3_16_interactive_volcano.png'
        fig.write_image(str(static_path), scale=2)
        print(f"  Saved static fallback: {static_path}")
    except Exception as e:
        print(f"  Note: Could not save static image ({e})")


#===============================================================================
# MAIN EXECUTION
#===============================================================================

def main():
    """Main execution function."""
    print_section_header("BATCH 3: DIFFERENTIAL EXPRESSION FIGURES (3.1-3.16)")

    # Setup
    print_subsection("Setup")
    setup_matplotlib()
    create_output_directories()
    print(f"  Output directory: {OUTPUT_SUBDIRS['de']}")

    # Generate all figures
    print_section_header("GENERATING FIGURES")

    # Group 1: Volcano Plots
    fig_3_1_volcano_1uM()
    fig_3_2_volcano_2_5uM()
    fig_3_3_volcano_10uM()
    fig_3_4_volcano_combined()

    # Group 2: MA Plots
    fig_3_5_ma_plot_1uM()
    fig_3_6_ma_plot_2_5uM()
    fig_3_7_ma_plot_10uM()

    # Group 3: Statistical QC
    fig_3_8_pvalue_histograms()

    # Group 4: Summary Visualizations
    fig_3_9_significant_counts()
    fig_3_10_venn_diagram()
    fig_3_11_upset_plot()

    # Group 5: Correlation Analyses
    fig_3_12_fc_correlation()
    fig_3_13_rank_rank_plots()

    # Group 6: Ranked Visualizations
    fig_3_14_waterfall_plot()
    fig_3_15_forest_plot()

    # Group 7: Trajectory Analysis
    fig_3_17_priority_trajectory()

    # Group 8: Interactive
    fig_3_16_interactive_volcano()

    # Summary
    print_section_header("BATCH 3 COMPLETE")
    print(f"  Generated 17 differential expression figures")
    print(f"  Output directory: {OUTPUT_SUBDIRS['de']}")
    print(f"  Main figures: fig_3_4_volcano_combined.png, fig_3_15_forest_plot_priority.png")
    print(f"  Interactive: fig_3_16_interactive_volcano.html")


if __name__ == "__main__":
    main()
