#!/usr/bin/env python3
"""
================================================================================
BATCH 11 v2: COMPREHENSIVE INFLAMMATION PROTEIN ANALYSIS
================================================================================
Category 11 figures with COMPREHENSIVE inflammation protein discovery.
PXD035699 IQDMA-SeAx CTCL Deep Proteomics Phase 8.

VERSION: 2.0 | DATE: 2025-12-21

FIGURES:
  11.1 - Inflammation-Related Protein Heatmap (All 80 detected proteins)
  11.2 - Pro-inflammatory Proteins Lollipop Plot (21 significant)
  11.3 - Anti-inflammatory Proteins Lollipop Plot
  11.4 - Inflammation Pathway Summary (NEW)

DATA SOURCES:
  - DEqMS 10uM results: Pattern-based search for inflammation proteins
  - QRILC matrix (6,123 proteins): Expression heatmap
  - Literature + OmniPath: Functional classification

COMPREHENSIVE SEARCH STRATEGY:
  - Pattern matching for IL*, IFN*, TNF*, CCL*, CXCL*, JAK*, STAT*, SOCS*,
    PIAS*, NFKB*, TLR*, NLRP*, S100*, HSP*, MMP*, DUSP*, PTPN*, CD* etc.
  - 80 inflammation proteins detected (vs 6 in original v1)
  - 21 significantly changing (FDR < 0.05)

================================================================================
"""

import sys
import os
import warnings
import re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import seaborn as sns
from scipy.cluster.hierarchy import linkage, leaves_list

sys.path.insert(0, '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Scripts_30112025/phase_5_visualization')
from config_visualization_v2 import (
    setup_matplotlib, create_output_directories, save_figure,
    INPUT_FILES, OUTPUT_SUBDIRS, GROUP_COLORS, GROUP_ORDER,
    print_section_header, print_subsection, FIGURE_SIZES,
    BASE_DIR, PHASE5_DIR, PHASE4_QRILC_DIR,
    HEATMAP_DIVERGING, CIRCOS_PATHWAY_COLORS,
    GENE_TO_UNIPROT_ENTRY, get_entry_name,
    find_proteins_in_index, INTENSITY_COLUMNS,
)

warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', category=UserWarning)

# ============================================================================
# SECTION 1: COMPREHENSIVE INFLAMMATION PROTEIN PATTERNS
# ============================================================================

# Pattern-based search strategy for inflammation proteins
INFLAMMATION_PATTERNS = {
    # Interleukins and receptors
    'Interleukins': r'^IL\d+|^IL\d+R',
    # Interferons and IRFs
    'Interferons': r'^IFN|^IRF',
    # TNF superfamily
    'TNF_family': r'^TNF|^TRAF|^TNFRSF|^TNFSF|^TRADD',
    # Chemokines (all families)
    'Chemokines': r'^CCL\d|^CXCL\d|^CX3CL|^XCL\d|^CCR\d|^CXCR\d',
    # JAK/STAT pathway (including SOCS, PIAS, CISH)
    'JAK_STAT': r'^JAK\d|^STAT\d|^SOCS\d|^PIAS\d|^CISH',
    # NF-kB pathway
    'NFkB': r'^NFKB|^REL[AB]?$|^IKBK|^CHUK|^NFKBI',
    # Inflammasome components
    'Inflammasome': r'^NLRP|^NLRC|^CASP1|^PYCARD|^AIM2|^GSDMD',
    # Alarmins/DAMPs
    'Alarmins': r'^S100[A-Z]|^HMGB\d',
    # Complement
    'Complement': r'^C[1-9]Q?[A-C]?$|^CF[BDHI]|^C1Q',
    # Pattern recognition receptors
    'PRRs': r'^TLR\d|^NOD\d|^RIG|^MDA5|^DDX58|^STING|^TMEM173',
    # Eicosanoids
    'Eicosanoids': r'^PTGS\d|^ALOX\d|^PLA2G',
    # MMPs
    'MMPs': r'^MMP\d',
    # Phosphatases (negative regulators)
    'Phosphatases': r'^PTPN\d|^PTPRC|^DUSP\d|^PPP\d',
    # MAPK pathway
    'MAPK': r'^MAPK\d|^MAP2K\d|^MAP3K\d',
    # Heat shock proteins
    'HSPs': r'^HSP[A-Z0-9]|^DNAJ|^HSPA\d|^HSPB\d',
    # CD markers (immune cell surface)
    'CD_markers': r'^CD\d+[A-Z]?$|^CD\d+$',
    # Other key regulators
    'Other_regulators': r'^TNFAIP\d|^TREM\d|^MYD88|^TIRAP|^IRAK\d',
}

# Functional classification for detected proteins
INFLAMMATION_CLASSIFICATION = {
    # Pro-inflammatory
    'Pro-inflammatory': {
        'cytokines': ['IL1A', 'IL1B', 'IL6', 'IL12A', 'IL12B', 'IL17A', 'IL18', 'IL23A', 'TNF', 'IFNG'],
        'chemokines': ['CCL2', 'CCL3', 'CCL4', 'CCL5', 'CXCL1', 'CXCL8', 'CXCL10'],
        'transcription_factors': ['STAT1', 'STAT3', 'STAT4', 'NFKB1', 'NFKB2', 'RELA', 'RELB', 'REL', 'IRF4', 'IRF5', 'IRF8'],
        'kinases': ['JAK1', 'JAK2', 'JAK3', 'TYK2', 'IRAK1', 'IRAK4'],
        'inflammasome': ['NLRP1', 'NLRP3', 'CASP1', 'GSDMD', 'PYCARD'],
        'alarmins': ['S100A8', 'S100A9', 'HMGB1', 'HMGB2', 'HMGB3'],
        'receptors': ['TLR2', 'TLR4', 'TNFRSF1A', 'IL1R1', 'MYD88'],
    },
    # Anti-inflammatory
    'Anti-inflammatory': {
        'socs_family': ['SOCS1', 'SOCS2', 'SOCS3', 'SOCS4', 'SOCS5', 'SOCS6', 'SOCS7', 'CISH'],
        'pias_family': ['PIAS1', 'PIAS2', 'PIAS3', 'PIAS4'],
        'phosphatases': ['PTPN1', 'PTPN2', 'PTPN6', 'PTPN11', 'PTPRC', 'DUSP1', 'DUSP6'],
        'nfkb_inhibitors': ['NFKBIA', 'NFKBIB', 'TNFAIP3'],
        'cytokines': ['IL10', 'IL4', 'IL13', 'TGFB1', 'IL1RN'],
        'regulatory': ['IRF3', 'TRAF3', 'NLRC3'],
    },
    # Signaling/Context-dependent
    'Signaling': {
        'mapk': ['MAPK1', 'MAPK3', 'MAPK8', 'MAPK14', 'MAP2K1', 'MAP2K2'],
        'hsps': ['HSPA1A', 'HSPA8', 'HSP90AA1', 'HSPB1'],
        'adaptors': ['MYD88', 'TIRAP', 'TRADD', 'TRAF1', 'TRAF5'],
    }
}

# Category colors for visualization
CATEGORY_COLORS = {
    'Interleukins': '#E41A1C',
    'Interferons': '#377EB8',
    'TNF_family': '#4DAF4A',
    'Chemokines': '#984EA3',
    'JAK_STAT': '#FF7F00',
    'NFkB': '#A65628',
    'Inflammasome': '#F781BF',
    'Alarmins': '#999999',
    'Complement': '#66C2A5',
    'PRRs': '#FC8D62',
    'Eicosanoids': '#8DA0CB',
    'MMPs': '#E78AC3',
    'Phosphatases': '#A6D854',
    'MAPK': '#FFD92F',
    'HSPs': '#E5C494',
    'CD_markers': '#B3B3B3',
    'Other_regulators': '#1B9E77',
}


# ============================================================================
# SECTION 2: DATA LOADING
# ============================================================================

def load_deqms_results(dose='10uM'):
    """Load DEqMS results."""
    key = f'deqms_{dose}'
    filepath = INPUT_FILES.get(key)
    if filepath is None or not Path(filepath).exists():
        print(f"  WARNING: DEqMS {dose} file not found")
        return None
    df = pd.read_csv(filepath, sep='\t')
    print(f"  Loaded DEqMS {dose}: {len(df)} proteins")
    return df


def load_qrilc_matrix():
    """Load QRILC matrix."""
    filepath = INPUT_FILES.get('matrix_qrilc_log2')
    if filepath is None or not Path(filepath).exists():
        print(f"  WARNING: QRILC matrix not found")
        return None
    df = pd.read_csv(filepath, sep='\t', index_col=0)
    print(f"  Loaded QRILC matrix: {df.shape[0]} proteins x {df.shape[1]} columns")
    return df


def search_inflammation_proteins(df_de):
    """
    Comprehensive pattern-based search for inflammation proteins.
    Returns DataFrame with all matches and their categories.
    """
    if df_de is None:
        return pd.DataFrame()

    all_matches = []

    for category, pattern in INFLAMMATION_PATTERNS.items():
        matches = df_de[df_de['Gene'].str.match(pattern, case=False, na=False)].copy()
        matches['Category'] = category
        all_matches.append(matches)

    if not all_matches:
        return pd.DataFrame()

    inflammation_df = pd.concat(all_matches, ignore_index=True)
    inflammation_df = inflammation_df.drop_duplicates(subset=['Gene'])

    return inflammation_df


def classify_inflammation_type(gene):
    """Classify a gene as pro-inflammatory, anti-inflammatory, or signaling."""
    for inf_type, subcats in INFLAMMATION_CLASSIFICATION.items():
        for subcat, genes in subcats.items():
            if gene in genes:
                return inf_type
    return 'Other'


# ============================================================================
# SECTION 3: FIGURE FUNCTIONS
# ============================================================================

def fig_11_1_comprehensive_heatmap(inflammation_df, df_matrix):
    """
    Figure 11.1: Comprehensive Inflammation Protein Heatmap
    Shows ALL detected inflammation proteins grouped by category.
    """
    print_subsection("Figure 11.1: Comprehensive Inflammation Heatmap")

    if inflammation_df is None or len(inflammation_df) == 0:
        print("  SKIP: No inflammation proteins to plot")
        return None

    if df_matrix is None:
        print("  SKIP: Matrix data not available")
        return None

    # Get genes that are in the matrix
    genes = inflammation_df['Gene'].tolist()
    categories = inflammation_df.set_index('Gene')['Category'].to_dict()

    # Find proteins in matrix
    protein_map = find_proteins_in_index(df_matrix, genes)
    found_genes = list(protein_map.keys())

    print(f"  Found {len(found_genes)} of {len(genes)} inflammation proteins in matrix")

    if len(found_genes) < 5:
        print("  WARNING: Too few proteins for meaningful heatmap")
        return None

    # Extract data
    idx_values = [protein_map[g] for g in found_genes]
    data_subset = df_matrix.loc[idx_values].copy()
    data_subset.index = found_genes

    # Calculate group means
    group_means = {}
    for group in GROUP_ORDER:
        if group in INTENSITY_COLUMNS:
            group_cols = [col for col in INTENSITY_COLUMNS[group] if col in data_subset.columns]
            if group_cols:
                group_means[group] = data_subset[group_cols].mean(axis=1)

    if not group_means:
        print("  WARNING: Could not calculate group means")
        return None

    mean_df = pd.DataFrame(group_means)

    # Z-score normalize
    z_df = mean_df.sub(mean_df.mean(axis=1), axis=0).div(mean_df.std(axis=1), axis=0)
    z_df = z_df.dropna()

    # Sort by category
    gene_cats = [categories.get(g, 'Other') for g in z_df.index]
    sort_order = sorted(range(len(gene_cats)), key=lambda i: (gene_cats[i], z_df.index[i]))
    z_df = z_df.iloc[sort_order]
    gene_cats = [gene_cats[i] for i in sort_order]

    # Create figure with category annotation
    fig = plt.figure(figsize=(14, max(10, len(z_df) * 0.25)))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.08, 1, 0.04], wspace=0.02)

    # Category strip
    ax_cat = fig.add_subplot(gs[0])
    for i, cat in enumerate(gene_cats):
        color = CATEGORY_COLORS.get(cat, '#808080')
        ax_cat.add_patch(plt.Rectangle((0, i), 1, 1, facecolor=color, edgecolor='white', linewidth=0.5))

    ax_cat.set_xlim(0, 1)
    ax_cat.set_ylim(0, len(gene_cats))
    ax_cat.set_xticks([])
    ax_cat.set_yticks([])
    ax_cat.invert_yaxis()

    # Main heatmap
    ax_heat = fig.add_subplot(gs[1])
    im = ax_heat.imshow(z_df.values, aspect='auto', cmap='RdBu_r', vmin=-2, vmax=2)

    ax_heat.set_xticks(range(len(GROUP_ORDER)))
    ax_heat.set_xticklabels(['Vehicle', '1 uM', '2.5 uM', '10 uM'], rotation=45, ha='right')
    ax_heat.set_yticks(range(len(z_df)))
    ax_heat.set_yticklabels(z_df.index, fontsize=7)
    ax_heat.set_xlabel('IQDMA Concentration', fontsize=12)

    # Colorbar
    ax_cbar = fig.add_subplot(gs[2])
    cbar = plt.colorbar(im, cax=ax_cbar)
    cbar.set_label('Z-score', fontsize=10)

    # Title
    fig.suptitle(f'Inflammation-Related Protein Expression\n({len(z_df)} proteins detected in SeAx CTCL)',
                 fontsize=14, fontweight='bold', y=0.98)

    # Legend for categories
    unique_cats = list(dict.fromkeys(gene_cats))
    legend_elements = [mpatches.Patch(facecolor=CATEGORY_COLORS.get(c, '#808080'), label=c)
                       for c in unique_cats]
    ax_heat.legend(handles=legend_elements, loc='upper left', bbox_to_anchor=(1.15, 1.0),
                   framealpha=0.9, fontsize=7)

    plt.tight_layout()
    save_figure(fig, 'fig_11_1_inflammation_heatmap_comprehensive', output_subdir='medicinal_chemistry')
    plt.close(fig)

    print(f"  Generated heatmap with {len(z_df)} proteins across {len(unique_cats)} categories")
    return fig


def fig_11_2_significant_lollipop(inflammation_df):
    """
    Figure 11.2: Significant Inflammation Proteins Lollipop
    Shows all significantly changing inflammation proteins (FDR < 0.05).
    """
    print_subsection("Figure 11.2: Significant Inflammation Lollipop")

    if inflammation_df is None or len(inflammation_df) == 0:
        print("  SKIP: No inflammation proteins")
        return None

    # Filter significant
    sig_df = inflammation_df[inflammation_df['sca.adj.pval'] < 0.05].copy()
    sig_df = sig_df.sort_values('logFC')

    if len(sig_df) == 0:
        print("  WARNING: No significant inflammation proteins")
        return None

    print(f"  Significant inflammation proteins: {len(sig_df)}")

    # Create figure
    fig, ax = plt.subplots(figsize=(12, max(8, len(sig_df) * 0.5)))

    y_pos = np.arange(len(sig_df))

    for i, (_, row) in enumerate(sig_df.iterrows()):
        # Stem
        ax.plot([0, row['logFC']], [i, i], color='gray', linewidth=1.5, zorder=1)

        # Dot colored by category
        color = CATEGORY_COLORS.get(row['Category'], '#808080')
        fdr_size = min(250, max(80, -np.log10(row['sca.adj.pval'] + 1e-10) * 30))

        ax.scatter(row['logFC'], i, s=fdr_size, c=color,
                   edgecolors='black', linewidth=0.8, zorder=2)

        # Significance stars
        if row['sca.adj.pval'] < 0.001:
            ax.text(row['logFC'], i, ' ***', va='center', fontsize=9, fontweight='bold')
        elif row['sca.adj.pval'] < 0.01:
            ax.text(row['logFC'], i, ' **', va='center', fontsize=9, fontweight='bold')
        elif row['sca.adj.pval'] < 0.05:
            ax.text(row['logFC'], i, ' *', va='center', fontsize=9)

    # Reference lines
    ax.axvline(x=0, color='black', linewidth=1)
    ax.axvline(x=0.585, color='gray', linewidth=0.8, linestyle='--', alpha=0.5)
    ax.axvline(x=-0.585, color='gray', linewidth=0.8, linestyle='--', alpha=0.5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(sig_df['Gene'], fontsize=10)
    ax.set_xlabel('Log2 Fold Change (10 uM vs Vehicle)', fontsize=12)
    ax.set_title(f'Significant Inflammation Proteins (n={len(sig_df)}, FDR<0.05)\nIQDMA Treatment in SeAx CTCL',
                 fontsize=14, fontweight='bold')

    # Category on right
    ax2 = ax.twinx()
    ax2.set_ylim(ax.get_ylim())
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(sig_df['Category'], fontsize=8, style='italic')

    # Legend
    unique_cats = sig_df['Category'].unique()
    legend_elements = [mpatches.Patch(facecolor=CATEGORY_COLORS.get(c, '#808080'), label=c)
                       for c in unique_cats]
    ax.legend(handles=legend_elements, loc='lower right', fontsize=8, framealpha=0.9)

    ax.text(0.02, 0.02, '*FDR<0.05, **FDR<0.01, ***FDR<0.001\nDot size = -log10(FDR)',
            transform=ax.transAxes, fontsize=8, style='italic', va='bottom')

    plt.tight_layout()
    save_figure(fig, 'fig_11_2_inflammation_significant_lollipop', output_subdir='medicinal_chemistry')
    plt.close(fig)

    return fig


def fig_11_3_category_summary(inflammation_df):
    """
    Figure 11.3: Inflammation Category Summary Bar Chart
    Shows mean logFC per category with error bars.
    """
    print_subsection("Figure 11.3: Category Summary")

    if inflammation_df is None or len(inflammation_df) == 0:
        print("  SKIP: No inflammation proteins")
        return None

    # Calculate mean and SEM per category
    category_stats = inflammation_df.groupby('Category').agg({
        'logFC': ['mean', 'std', 'count'],
        'sca.adj.pval': lambda x: (x < 0.05).sum()
    }).reset_index()

    category_stats.columns = ['Category', 'mean_logFC', 'std_logFC', 'n_proteins', 'n_significant']
    category_stats['sem_logFC'] = category_stats['std_logFC'] / np.sqrt(category_stats['n_proteins'])
    category_stats = category_stats.sort_values('mean_logFC')

    # Create figure
    fig, ax = plt.subplots(figsize=(12, 8))

    y_pos = np.arange(len(category_stats))
    colors = [CATEGORY_COLORS.get(c, '#808080') for c in category_stats['Category']]

    # Bars with error bars
    bars = ax.barh(y_pos, category_stats['mean_logFC'], xerr=category_stats['sem_logFC'],
                   color=colors, edgecolor='black', linewidth=0.5, capsize=3)

    # Reference line
    ax.axvline(x=0, color='black', linewidth=1)

    # Labels with count
    labels = [f"{row['Category']} (n={row['n_proteins']}, sig={row['n_significant']})"
              for _, row in category_stats.iterrows()]
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=10)

    ax.set_xlabel('Mean Log2 Fold Change (10 uM vs Vehicle)', fontsize=12)
    ax.set_title('Inflammation Protein Categories: IQDMA Response\nMean logFC per Category with SEM',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_11_3_inflammation_category_summary', output_subdir='medicinal_chemistry')
    plt.close(fig)

    return fig


def fig_11_4_pro_vs_anti(inflammation_df):
    """
    Figure 11.4: Pro-inflammatory vs Anti-inflammatory Comparison
    """
    print_subsection("Figure 11.4: Pro vs Anti-inflammatory")

    if inflammation_df is None or len(inflammation_df) == 0:
        return None

    # Classify each protein
    inflammation_df['Inflammation_Type'] = inflammation_df['Gene'].apply(classify_inflammation_type)

    pro_df = inflammation_df[inflammation_df['Inflammation_Type'] == 'Pro-inflammatory']
    anti_df = inflammation_df[inflammation_df['Inflammation_Type'] == 'Anti-inflammatory']

    print(f"  Pro-inflammatory: {len(pro_df)}, Anti-inflammatory: {len(anti_df)}")

    if len(pro_df) < 2 and len(anti_df) < 2:
        print("  WARNING: Insufficient proteins for comparison")
        return None

    # Create side-by-side lollipop
    fig, axes = plt.subplots(1, 2, figsize=(14, max(8, max(len(pro_df), len(anti_df)) * 0.4)))

    # Pro-inflammatory panel
    ax1 = axes[0]
    if len(pro_df) > 0:
        pro_df = pro_df.sort_values('logFC')
        y_pos = np.arange(len(pro_df))
        for i, (_, row) in enumerate(pro_df.iterrows()):
            ax1.plot([0, row['logFC']], [i, i], color='gray', linewidth=1.5)
            color = '#D62828' if row['logFC'] < 0 else '#2D9C2C'
            marker = '*' if row['sca.adj.pval'] < 0.05 else 'o'
            size = 150 if row['sca.adj.pval'] < 0.05 else 80
            ax1.scatter(row['logFC'], i, s=size, c=color, marker='o', edgecolors='black')
            if row['sca.adj.pval'] < 0.05:
                ax1.text(row['logFC'], i, ' *', va='center', fontsize=10, fontweight='bold')

        ax1.axvline(x=0, color='black', linewidth=1)
        ax1.set_yticks(y_pos)
        ax1.set_yticklabels(pro_df['Gene'], fontsize=9)
        ax1.set_xlabel('Log2 Fold Change', fontsize=11)
        ax1.set_title(f'Pro-inflammatory (n={len(pro_df)})', fontsize=12, fontweight='bold', color='#D62828')

    # Anti-inflammatory panel
    ax2 = axes[1]
    if len(anti_df) > 0:
        anti_df = anti_df.sort_values('logFC')
        y_pos = np.arange(len(anti_df))
        for i, (_, row) in enumerate(anti_df.iterrows()):
            ax2.plot([0, row['logFC']], [i, i], color='gray', linewidth=1.5)
            color = '#D62828' if row['logFC'] < 0 else '#2D9C2C'
            size = 150 if row['sca.adj.pval'] < 0.05 else 80
            ax2.scatter(row['logFC'], i, s=size, c=color, edgecolors='black')
            if row['sca.adj.pval'] < 0.05:
                ax2.text(row['logFC'], i, ' *', va='center', fontsize=10, fontweight='bold')

        ax2.axvline(x=0, color='black', linewidth=1)
        ax2.set_yticks(y_pos)
        ax2.set_yticklabels(anti_df['Gene'], fontsize=9)
        ax2.set_xlabel('Log2 Fold Change', fontsize=11)
        ax2.set_title(f'Anti-inflammatory (n={len(anti_df)})', fontsize=12, fontweight='bold', color='#3D85C6')
    else:
        ax2.text(0.5, 0.5, 'No anti-inflammatory\nproteins detected', ha='center', va='center',
                 transform=ax2.transAxes, fontsize=12)
        ax2.set_title('Anti-inflammatory', fontsize=12, fontweight='bold', color='#3D85C6')

    fig.suptitle('Pro vs Anti-inflammatory Protein Response to IQDMA\n(*FDR<0.05, Red=Down, Green=Up)',
                 fontsize=14, fontweight='bold', y=1.02)

    plt.tight_layout()
    save_figure(fig, 'fig_11_4_pro_vs_anti_inflammatory', output_subdir='medicinal_chemistry')
    plt.close(fig)

    return fig


def generate_documentation(inflammation_df, output_dir):
    """Generate comprehensive documentation of inflammation proteins."""
    print_subsection("Generating Documentation")

    doc_path = output_dir / 'INFLAMMATION_PROTEINS_DOCUMENTATION.md'

    # Statistics
    n_total = len(inflammation_df)
    n_sig = len(inflammation_df[inflammation_df['sca.adj.pval'] < 0.05])
    n_up = len(inflammation_df[(inflammation_df['sca.adj.pval'] < 0.05) & (inflammation_df['logFC'] > 0)])
    n_down = len(inflammation_df[(inflammation_df['sca.adj.pval'] < 0.05) & (inflammation_df['logFC'] < 0)])

    doc = f"""# Comprehensive Inflammation Protein Analysis
## PXD035699 IQDMA-SeAx CTCL Proteomics
**Generated:** 2025-12-21

---

## Summary Statistics

| Metric | Value |
|--------|-------|
| Total inflammation proteins detected | {n_total} |
| Significantly changing (FDR<0.05) | {n_sig} |
| Significantly upregulated | {n_up} |
| Significantly downregulated | {n_down} |

---

## Search Strategy

Pattern-based search for inflammation-related proteins using regex patterns:

| Category | Pattern | Proteins Found |
|----------|---------|----------------|
"""

    for cat, pattern in INFLAMMATION_PATTERNS.items():
        count = len(inflammation_df[inflammation_df['Category'] == cat])
        if count > 0:
            doc += f"| {cat} | `{pattern}` | {count} |\n"

    doc += """
---

## Significant Proteins (FDR < 0.05)

| Gene | logFC | FDR | Category | Direction |
|------|-------|-----|----------|-----------|
"""

    sig_df = inflammation_df[inflammation_df['sca.adj.pval'] < 0.05].sort_values('logFC')
    for _, row in sig_df.iterrows():
        direction = 'DOWN' if row['logFC'] < 0 else 'UP'
        doc += f"| {row['Gene']} | {row['logFC']:.3f} | {row['sca.adj.pval']:.2e} | {row['Category']} | {direction} |\n"

    doc += """
---

## All Detected Proteins by Category

"""

    for cat in inflammation_df['Category'].unique():
        cat_df = inflammation_df[inflammation_df['Category'] == cat].sort_values('logFC')
        genes = cat_df['Gene'].tolist()
        doc += f"### {cat} ({len(genes)} proteins)\n\n"
        doc += f"{', '.join(genes)}\n\n"

    doc += """
---

## Database Sources

1. **DEqMS results** - `/analyzed_dataset_30112025/phase5_statistical_analysis_v5/deqms_IQDMA_10uM_vs_Vehicle.tsv`
2. **OmniPath** - Pathway annotations from omnipath_pathway_genes.tsv
3. **Literature** - Curated inflammation protein classifications

---

## Biological Interpretation

Key findings from IQDMA treatment:

1. **JAK/STAT pathway suppression**: CISH (-3.84 logFC), STAT1 (-1.71), PIAS1 (-0.69)
2. **NF-kB pathway reduction**: NFKB2 (-1.28), RELB (-0.52)
3. **Inflammasome dampening**: GSDMD (-0.40)
4. **Immune cell marker loss**: CD11B, CD123, CD44 all significantly reduced
5. **Select upregulation**: IL32 (+0.68), HMGB3 (+1.01)

"""

    with open(doc_path, 'w') as f:
        f.write(doc)

    print(f"  Documentation saved: {doc_path}")
    return doc_path


# ============================================================================
# SECTION 4: MAIN EXECUTION
# ============================================================================

def main():
    """Main execution function."""
    print_section_header("BATCH 11 v2: COMPREHENSIVE INFLAMMATION ANALYSIS")

    # Setup
    setup_matplotlib()
    create_output_directories()

    output_dir = OUTPUT_SUBDIRS.get('medicinal_chemistry')
    if output_dir:
        output_dir.mkdir(parents=True, exist_ok=True)

    # Load data
    print("\n  Loading datasets...")
    df_de = load_deqms_results('10uM')
    df_matrix = load_qrilc_matrix()

    if df_de is None:
        print("  ERROR: Could not load DEqMS results")
        return

    # Comprehensive inflammation protein search
    print("\n  Searching for inflammation proteins...")
    inflammation_df = search_inflammation_proteins(df_de)

    print(f"\n  TOTAL INFLAMMATION PROTEINS DETECTED: {len(inflammation_df)}")
    print(f"  Categories found: {inflammation_df['Category'].nunique()}")
    print(f"  Significant (FDR<0.05): {len(inflammation_df[inflammation_df['sca.adj.pval'] < 0.05])}")

    # Save comprehensive list
    inflammation_df.to_csv(
        output_dir / 'inflammation_proteins_comprehensive_v2.tsv',
        sep='\t', index=False
    )

    # Generate figures
    figures_generated = 0

    print("\n  Generating figures...")

    if fig_11_1_comprehensive_heatmap(inflammation_df, df_matrix):
        figures_generated += 1

    if fig_11_2_significant_lollipop(inflammation_df):
        figures_generated += 1

    if fig_11_3_category_summary(inflammation_df):
        figures_generated += 1

    if fig_11_4_pro_vs_anti(inflammation_df):
        figures_generated += 1

    # Generate documentation
    generate_documentation(inflammation_df, output_dir)

    # Summary
    print_section_header("BATCH 11 v2 COMPLETE")
    print(f"  Inflammation proteins detected: {len(inflammation_df)}")
    print(f"  Figures generated: {figures_generated}/4")
    print(f"  Output directory: {output_dir}")

    return figures_generated


if __name__ == "__main__":
    main()
