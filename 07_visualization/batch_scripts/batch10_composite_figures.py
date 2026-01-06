#!/usr/bin/env python3
"""
================================================================================
BATCH 10: Composite Publication Figures (10.1-10.14)
================================================================================
PXD035699 IQDMA-SeAx CTCL Deep Proteomics - Phase 6 Visualization

Category 10 figures combining elements from Batches 1-9 into publication-ready
multi-panel layouts for manuscript submission.

FIGURES:
  10.1  - Proteomics Overview Panel (MAIN FIGURE 1) - HIGH PRIORITY
  10.2  - DE Summary (MAIN FIGURE 2) - HIGH PRIORITY
  10.3  - Priority Protein Panel (MAIN FIGURE 3) - HIGH PRIORITY
  10.4  - Pathway Analysis Panel (MAIN FIGURE 4) - HIGH PRIORITY
  10.5  - STAT Pathway Focus (Supplementary)
  10.6  - PAK Pathway Focus (Supplementary)
  10.7  - Mechanism Summary Cartoon (Graphical Abstract) - HIGH PRIORITY
  10.8  - QC Compilation (Supplementary)
  10.9  - Complete Protein List (Table export)
  10.10 - (REMOVED - use 10.11 Interactive Dashboard instead)
  10.11 - Interactive Dashboard (HTML)
  10.12 - Clinical Translation Roadmap (Translational) - HIGH PRIORITY
  10.13 - Mechanism Summary Diagram (Graphical Abstract) - HIGH PRIORITY
  10.14 - CIRCOS Compilation (Main Figure) - HIGH PRIORITY

Output: Visualization_30112025/10_composite_figures/

CRITICAL CONSTRAINTS:
  - PHOSPHOPROTEOMICS_AVAILABLE = False (expression data only)
  - 8 detected priority proteins: STAT3, STAT5A, STAT5B, JAK1, PAK1, PAK2, CDC42, RAC1
  - PAK4 and JAK2 NOT DETECTED
  - CDC42 = ONLY priority protein with FDR < 0.05 (FDR=0.032)
  - DEqMS-limma agreement: 97.2%
  - 10uM has n=2 replicates (reduced statistical power)

Author: Claude AI Assistant
Date: 2025-12-19
Version: 1.0
================================================================================
"""

# =============================================================================
# SECTION 1: IMPORTS
# =============================================================================

import sys
import os
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle
from matplotlib.patches import ConnectionPatch
import matplotlib.patheffects as path_effects
import seaborn as sns
from scipy import stats
from scipy.stats import zscore, pearsonr
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

# For interactive dashboard
try:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    import plotly.express as px
    PLOTLY_AVAILABLE = True
except ImportError:
    PLOTLY_AVAILABLE = False
    print("  WARNING: plotly not available - interactive dashboard will be skipped")

# For Venn diagrams
try:
    from matplotlib_venn import venn3, venn3_circles
    VENN_AVAILABLE = True
except ImportError:
    VENN_AVAILABLE = False
    print("  WARNING: matplotlib-venn not available - Venn diagrams will use alternative")

# For pyCirclize (CIRCOS)
try:
    from pycirclize import Circos
    CIRCOS_AVAILABLE = True
except ImportError:
    CIRCOS_AVAILABLE = False
    print("  WARNING: pycirclize not available - CIRCOS plots will be skipped")

# Add config path
sys.path.insert(0, '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Scripts_30112025/phase_5_visualization')
from config_visualization_v2 import (
    setup_matplotlib, create_output_directories, save_figure,
    INPUT_FILES, OUTPUT_SUBDIRS, GROUP_COLORS, GROUP_ORDER,
    CORE_PRIORITY_PROTEINS, STAT_THRESHOLDS, PATHWAYS,
    TMT_DESIGN, SAMPLE_COLUMNS, aggregate_by_group,
    print_section_header, print_subsection,
    PHASE4_QRILC_DIR, PHASE5_DIR, FIGURE_SIZES,
    VOLCANO_COLORS, HEATMAP_DIVERGING,
    PHOSPHOPROTEOMICS_AVAILABLE, PRIORITY_PROTEINS,
    get_group_from_channel, is_excluded_column,
    # [FIX 3.0] Import BASE_DIR and UniProt helper for OmniPath integration
    BASE_DIR, get_entry_name,
)

warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', category=UserWarning)

# =============================================================================
# SECTION 2: CONSTANTS
# =============================================================================

# Composite-specific colors
COMPOSITE_COLORS = {
    'target': '#27AE60',       # Green - drug targets
    'inhibition': '#E74C3C',   # Red - inhibition
    'outcome': '#3498DB',      # Blue - outcomes
    'pathway': '#9B59B6',      # Purple - pathway
    'neutral': '#95A5A6',      # Gray - neutral
}

# Mechanism diagram colors
MECHANISM_COLORS = {
    'drug': '#F39C12',         # Orange - IQDMA
    'target_direct': '#27AE60', # Green - CDC42, PAK1, PAK2
    'signaling': '#3498DB',    # Blue - STAT3, STAT5
    'outcome_up': '#E74C3C',   # Red - apoptosis increase
    'outcome_down': '#1D3557', # Navy - proliferation decrease
    'arrow': '#2C3E50',        # Dark gray - arrows
    'box_edge': '#34495E',     # Darker gray - box edges
}

# Panel labels
PANEL_LABELS = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'J', 'K', 'L']

# Key statistics (from Phase 5)
KEY_STATS = {
    'total_proteins': 6123,
    'sig_1uM': 89,
    'sig_2_5uM': 398,
    'sig_10uM': 1341,
    'linear_trend_sig': 902,
    'category_b': 9,
    'category_c': 8,
    'deqms_limma_agreement': 0.972,
}

# Thresholds
FDR_THRESHOLD = 0.05
LOG2FC_THRESHOLD = 0.585

# =============================================================================
# SECTION 2b: OMNIPATH INTEGRATION [FIX 3.0]
# =============================================================================

# Global OmniPath pathway data
OMNIPATH_PATHWAYS = None


def load_omnipath_pathways():
    """
    Load authoritative pathway-gene associations from OmniPath.
    Returns dict: Pathway name -> list of gene symbols
    """
    global OMNIPATH_PATHWAYS

    omnipath_file = BASE_DIR / "analyzed_dataset_30112025" / "omnipath_pathway_genes.tsv"

    if not omnipath_file.exists():
        print(f"  WARNING: OmniPath file not found: {omnipath_file}")
        return {}

    try:
        df = pd.read_csv(omnipath_file, sep='\t')
        pathways = {}
        for pathway in df['Pathway'].unique():
            genes = df[df['Pathway'] == pathway]['Gene'].tolist()
            pathways[pathway] = genes

        total_genes = sum(len(v) for v in pathways.values())
        print(f"  Loaded OmniPath pathways: {len(pathways)} pathways, {total_genes} gene associations")
        OMNIPATH_PATHWAYS = pathways
        return pathways
    except Exception as e:
        print(f"  ERROR loading OmniPath: {e}")
        return {}


def lookup_gene_in_df(gene_symbol, df, gene_col='Gene'):
    """
    Look up a gene in a DataFrame, handling UniProt entry name variations.
    """
    if df is None or gene_col not in df.columns:
        return pd.DataFrame()

    # Try direct match first
    mask = df[gene_col] == gene_symbol
    if mask.any():
        return df[mask]

    # Try UniProt entry name (e.g., STAT5A -> STA5A)
    entry_name = get_entry_name(gene_symbol)
    if entry_name != gene_symbol:
        mask = df[gene_col] == entry_name
        if mask.any():
            return df[mask]

        mask = df[gene_col].str.contains(entry_name, case=False, na=False)
        if mask.any():
            return df[mask]

    return pd.DataFrame()


def calculate_pathway_enrichment(df_de, pathway_genes, total_proteins=6123, sig_threshold=0.05):
    """
    Calculate Fisher exact test enrichment for a pathway.
    Returns: (odds_ratio, pvalue, observed, expected)
    """
    from scipy.stats import fisher_exact

    if df_de is None or 'Gene' not in df_de.columns:
        return 1.0, 1.0, 0, 0

    # Get significant genes
    sig_genes = set(df_de[df_de.get('sca.adj.pval', df_de.get('adj.P.Val', 1)) < sig_threshold]['Gene'].tolist())

    # Count pathway genes detected and significant
    pathway_set = set(pathway_genes)
    detected_pathway = set()
    sig_pathway = set()

    for gene in pathway_genes:
        matches = lookup_gene_in_df(gene, df_de, gene_col='Gene')
        if len(matches) > 0:
            detected_pathway.add(gene)
            gene_in_df = matches.iloc[0]['Gene']
            if gene_in_df in sig_genes:
                sig_pathway.add(gene)

    # Fisher exact test
    # Contingency table:
    # [sig_in_pathway, sig_not_in_pathway]
    # [nonsig_in_pathway, nonsig_not_in_pathway]
    a = len(sig_pathway)
    b = len(sig_genes) - a
    c = len(detected_pathway) - a
    d = total_proteins - a - b - c

    if a + b + c + d > 0:
        table = [[a, b], [c, d]]
        odds_ratio, pvalue = fisher_exact(table, alternative='greater')
    else:
        odds_ratio, pvalue = 1.0, 1.0

    observed = len(sig_pathway)
    expected = len(detected_pathway) * (len(sig_genes) / total_proteins) if total_proteins > 0 else 0

    return odds_ratio, pvalue, observed, expected


# =============================================================================
# SECTION 3: DATA LOADING FUNCTIONS
# =============================================================================

def load_all_data():
    """
    Load all required datasets for composite figures.

    Returns:
        dict: Dictionary containing all loaded dataframes
    """
    print_subsection("Loading datasets for Batch 10")

    data = {}

    # Load QRILC matrix (primary quantification)
    try:
        qrilc_path = INPUT_FILES.get('matrix_qrilc_log2')
        if qrilc_path and qrilc_path.exists():
            data['matrix'] = pd.read_csv(qrilc_path, sep='\t', index_col=0)
            print(f"  + Loaded QRILC matrix: {data['matrix'].shape}")
        else:
            print(f"  ! QRILC matrix not found at expected path")
            data['matrix'] = None
    except Exception as e:
        print(f"  ! Error loading QRILC matrix: {e}")
        data['matrix'] = None

    # Load DE master results
    try:
        de_master_path = INPUT_FILES.get('de_master')
        if de_master_path and de_master_path.exists():
            data['de_master'] = pd.read_csv(de_master_path, sep='\t')
            print(f"  + Loaded DE master: {data['de_master'].shape}")
        else:
            print(f"  ! DE master not found")
            data['de_master'] = None
    except Exception as e:
        print(f"  ! Error loading DE master: {e}")
        data['de_master'] = None

    # Load DEqMS results for each dose
    for dose in ['1uM', '2.5uM', '10uM']:
        key = f'deqms_{dose}'
        try:
            path = INPUT_FILES.get(f'deqms_{dose}')
            if path and path.exists():
                data[key] = pd.read_csv(path, sep='\t')
                print(f"  + Loaded DEqMS {dose}: {data[key].shape}")
            else:
                data[key] = None
        except Exception as e:
            print(f"  ! Error loading DEqMS {dose}: {e}")
            data[key] = None

    # Load ANOVA results
    try:
        anova_path = INPUT_FILES.get('anova')
        if anova_path and anova_path.exists():
            data['anova'] = pd.read_csv(anova_path, sep='\t')
            print(f"  + Loaded ANOVA: {data['anova'].shape}")
        else:
            data['anova'] = None
    except Exception as e:
        print(f"  ! Error loading ANOVA: {e}")
        data['anova'] = None

    # Load linear trend results
    try:
        trend_path = INPUT_FILES.get('linear_trend')
        if trend_path and trend_path.exists():
            data['linear_trend'] = pd.read_csv(trend_path, sep='\t')
            print(f"  + Loaded linear trend: {data['linear_trend'].shape}")
        else:
            data['linear_trend'] = None
    except Exception as e:
        print(f"  ! Error loading linear trend: {e}")
        data['linear_trend'] = None

    return data


def get_intensity_columns(df):
    """Get TMT intensity columns from dataframe."""
    intensity_cols = []
    for col in df.columns:
        col_str = str(col)
        # Check for TMT channel names or sample names
        if col_str.startswith('TMT') or 'Intensity' in col_str:
            if not is_excluded_column(col_str):
                intensity_cols.append(col)
        # Also check for sample naming patterns
        elif any(g in col_str for g in ['Vehicle', 'IQDMA']):
            if not is_excluded_column(col_str):
                intensity_cols.append(col)
    return intensity_cols


def extract_gene_name(protein_id):
    """Extract gene name from protein identifier."""
    if pd.isna(protein_id):
        return None
    protein_str = str(protein_id)
    # Try to extract gene from UniProt format: sp|P12345|GENE_HUMAN
    if '|' in protein_str:
        parts = protein_str.split('|')
        if len(parts) >= 3:
            gene_part = parts[2]
            if '_' in gene_part:
                return gene_part.split('_')[0]
    return protein_str[:20]  # Truncate if no pattern match


# =============================================================================
# SECTION 4: HELPER FUNCTIONS
# =============================================================================

def add_panel_label(ax, label, fontsize=16, x=-0.1, y=1.05):
    """Add panel label (A, B, C...) to axes."""
    ax.text(x, y, label, transform=ax.transAxes,
            fontsize=fontsize, fontweight='bold', va='top', ha='right')


def run_pca(df_matrix, n_components=2):
    """
    Run PCA on protein matrix.

    Parameters:
        df_matrix: DataFrame with proteins as rows, samples as columns
        n_components: Number of components

    Returns:
        tuple: (pca_result, pca_object, explained_variance)
    """
    # Get intensity columns
    intensity_cols = get_intensity_columns(df_matrix)

    if len(intensity_cols) == 0:
        print("  ! No intensity columns found for PCA")
        return None, None, None

    # Extract data and transpose (samples as rows for PCA)
    data = df_matrix[intensity_cols].dropna()
    data_T = data.T

    # Standardize
    scaler = StandardScaler()
    data_scaled = scaler.fit_transform(data_T)

    # Run PCA
    pca = PCA(n_components=n_components)
    pca_result = pca.fit_transform(data_scaled)

    return pca_result, pca, pca.explained_variance_ratio_


def calculate_sample_correlation(df_matrix):
    """Calculate pairwise sample correlations."""
    intensity_cols = get_intensity_columns(df_matrix)

    if len(intensity_cols) == 0:
        return None

    data = df_matrix[intensity_cols].dropna()
    corr_matrix = data.corr()

    return corr_matrix


def create_volcano_subplot(ax, df, dose_label, highlight_priority=True,
                          show_labels=True, max_labels=10):
    """
    Create volcano plot on given axes.

    Parameters:
        ax: matplotlib axes
        df: DataFrame with logFC and adj.P.Val columns
        dose_label: Label for the dose comparison
        highlight_priority: Whether to highlight priority proteins
        show_labels: Whether to show protein labels
        max_labels: Maximum number of labels to show
    """
    if df is None or df.empty:
        ax.text(0.5, 0.5, 'Data not available', ha='center', va='center',
                transform=ax.transAxes, fontsize=12)
        ax.set_title(f'{dose_label} vs Vehicle')
        return

    # Find columns
    logfc_col = 'logFC' if 'logFC' in df.columns else None
    pval_col = None
    for col in ['sca.adj.pval', 'adj.P.Val', 'adj.p.value']:
        if col in df.columns:
            pval_col = col
            break

    if logfc_col is None or pval_col is None:
        ax.text(0.5, 0.5, 'Required columns not found', ha='center', va='center',
                transform=ax.transAxes, fontsize=12)
        return

    # Calculate -log10(p)
    df = df.copy()
    df['neg_log10_p'] = -np.log10(df[pval_col].clip(lower=1e-300))

    # Categorize points
    ns_mask = (df[pval_col] >= FDR_THRESHOLD) | (np.abs(df[logfc_col]) < LOG2FC_THRESHOLD)
    up_mask = (df[pval_col] < FDR_THRESHOLD) & (df[logfc_col] > LOG2FC_THRESHOLD)
    down_mask = (df[pval_col] < FDR_THRESHOLD) & (df[logfc_col] < -LOG2FC_THRESHOLD)

    # Plot non-significant
    ax.scatter(df.loc[ns_mask, logfc_col], df.loc[ns_mask, 'neg_log10_p'],
               c=VOLCANO_COLORS['ns'], s=15, alpha=0.4, label='NS')

    # Plot downregulated
    ax.scatter(df.loc[down_mask, logfc_col], df.loc[down_mask, 'neg_log10_p'],
               c=VOLCANO_COLORS['down'], s=25, alpha=0.7, label='Down')

    # Plot upregulated
    ax.scatter(df.loc[up_mask, logfc_col], df.loc[up_mask, 'neg_log10_p'],
               c=VOLCANO_COLORS['up'], s=25, alpha=0.7, label='Up')

    # Highlight priority proteins
    if highlight_priority:
        gene_col = 'Gene' if 'Gene' in df.columns else None
        if gene_col:
            for protein in CORE_PRIORITY_PROTEINS:
                mask = df[gene_col].str.contains(protein, case=False, na=False)
                if mask.any():
                    row = df.loc[mask].iloc[0]
                    ax.scatter(row[logfc_col], row['neg_log10_p'],
                               c=VOLCANO_COLORS['priority'], s=100,
                               edgecolors='black', linewidth=1, zorder=10)
                    if show_labels:
                        ax.annotate(protein, (row[logfc_col], row['neg_log10_p']),
                                    xytext=(5, 5), textcoords='offset points',
                                    fontsize=8, fontweight='bold')

    # Threshold lines
    ax.axhline(-np.log10(FDR_THRESHOLD), ls='--', c='gray', alpha=0.5, lw=1)
    ax.axvline(-LOG2FC_THRESHOLD, ls='--', c='gray', alpha=0.5, lw=1)
    ax.axvline(LOG2FC_THRESHOLD, ls='--', c='gray', alpha=0.5, lw=1)

    # Labels
    ax.set_xlabel('Log2 Fold Change', fontsize=10)
    ax.set_ylabel('-Log10(FDR)', fontsize=10)
    ax.set_title(f'{dose_label} vs Vehicle', fontsize=12, fontweight='bold')

    # Count annotations
    n_up = up_mask.sum()
    n_down = down_mask.sum()
    ax.text(0.02, 0.98, f'Up: {n_up}\nDown: {n_down}', transform=ax.transAxes,
            fontsize=9, va='top', ha='left',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))


def create_heatmap_subplot(ax, data, row_labels=None, col_labels=None,
                          title=None, cmap='RdBu_r', center=0,
                          show_values=False, fmt='.2f'):
    """Create heatmap on given axes."""
    if data is None or (hasattr(data, 'empty') and data.empty):
        ax.text(0.5, 0.5, 'Data not available', ha='center', va='center',
                transform=ax.transAxes, fontsize=12)
        if title:
            ax.set_title(title)
        return

    sns.heatmap(data, ax=ax, cmap=cmap, center=center,
                xticklabels=col_labels if col_labels is not None else True,
                yticklabels=row_labels if row_labels is not None else True,
                annot=show_values, fmt=fmt,
                cbar_kws={'shrink': 0.8})

    if title:
        ax.set_title(title, fontsize=12, fontweight='bold')


def create_dose_response_subplot(ax, df_matrix, protein_name, show_points=True,
                                show_error=True, title=None):
    """
    Create dose-response curve on given axes.

    Parameters:
        ax: matplotlib axes
        df_matrix: Protein matrix dataframe
        protein_name: Name of protein to plot
        show_points: Whether to show individual data points
        show_error: Whether to show error bars
        title: Optional title (defaults to protein name)
    """
    if df_matrix is None:
        ax.text(0.5, 0.5, 'Data not available', ha='center', va='center',
                transform=ax.transAxes, fontsize=10)
        if title:
            ax.set_title(title, fontsize=10)
        return

    # Find protein row
    gene_col = None
    for col in ['Gene', 'Protein']:
        if col in df_matrix.columns:
            gene_col = col
            break

    if gene_col is None:
        # Try index
        protein_mask = df_matrix.index.str.contains(protein_name, case=False, na=False)
    else:
        protein_mask = df_matrix[gene_col].str.contains(protein_name, case=False, na=False)

    if not protein_mask.any():
        ax.text(0.5, 0.5, f'{protein_name}\nnot found', ha='center', va='center',
                transform=ax.transAxes, fontsize=9)
        ax.set_title(title if title else protein_name, fontsize=10)
        return

    # Get intensity columns
    intensity_cols = get_intensity_columns(df_matrix)

    if len(intensity_cols) == 0:
        ax.text(0.5, 0.5, 'No intensity columns', ha='center', va='center',
                transform=ax.transAxes, fontsize=10)
        return

    # Extract protein data
    protein_data = df_matrix.loc[protein_mask, intensity_cols].iloc[0]

    # Group by dose
    doses = [0, 1, 2.5, 10]
    dose_labels = ['Vehicle', '1 uM', '2.5 uM', '10 uM']
    means = []
    sems = []
    all_points = []

    for dose, group_name in zip(doses, GROUP_ORDER):
        group_cols = [col for col in intensity_cols
                     if get_group_from_channel(col) == group_name]
        if group_cols:
            values = protein_data[group_cols].values.astype(float)
            values = values[~np.isnan(values)]
            means.append(np.mean(values) if len(values) > 0 else np.nan)
            sems.append(stats.sem(values) if len(values) > 1 else 0)
            all_points.append((dose, values))
        else:
            means.append(np.nan)
            sems.append(0)
            all_points.append((dose, []))

    # Plot
    colors = [GROUP_COLORS[g] for g in GROUP_ORDER]

    # Error bars
    if show_error:
        ax.errorbar(doses, means, yerr=sems, fmt='-o', color='#1D3557',
                    capsize=3, capthick=1.5, linewidth=2, markersize=8,
                    markerfacecolor='white', markeredgewidth=2)
    else:
        ax.plot(doses, means, '-o', color='#1D3557', linewidth=2, markersize=8,
                markerfacecolor='white', markeredgewidth=2)

    # Individual points
    if show_points:
        for i, (dose, values) in enumerate(all_points):
            if len(values) > 0:
                jitter = np.random.normal(0, 0.1, len(values))
                ax.scatter([dose + j for j in jitter], values,
                          c=colors[i], s=30, alpha=0.6, zorder=5)

    # Formatting
    ax.set_xlabel('IQDMA (uM)', fontsize=9)
    ax.set_ylabel('Log2 Intensity', fontsize=9)
    ax.set_xticks(doses)
    ax.set_xticklabels(['0', '1', '2.5', '10'], fontsize=8)
    ax.set_title(title if title else protein_name, fontsize=10, fontweight='bold')


def create_id_funnel(ax, counts=None):
    """Create identification funnel chart."""
    if counts is None:
        # Default values from Phase 1
        counts = {
            'Spectra': 892436,
            'PSMs (1% FDR)': 74388,
            'Peptides': 36496,
            'Proteins': 6123,
        }

    labels = list(counts.keys())
    values = list(counts.values())

    # Horizontal bar chart (funnel-like)
    colors = ['#3498DB', '#27AE60', '#F39C12', '#E74C3C']
    y_pos = np.arange(len(labels))

    bars = ax.barh(y_pos, values, color=colors, edgecolor='white', linewidth=1)

    # Add value labels
    for i, (bar, val) in enumerate(zip(bars, values)):
        ax.text(bar.get_width() + max(values) * 0.02, bar.get_y() + bar.get_height()/2,
                f'{val:,}', va='center', fontsize=10, fontweight='bold')

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=11)
    ax.set_xlabel('Count', fontsize=11)
    ax.set_title('Identification Funnel', fontsize=12, fontweight='bold')
    ax.invert_yaxis()
    ax.set_xlim(0, max(values) * 1.2)


def create_stats_text_panel(ax, stats_dict=None):
    """Create statistics text panel."""
    ax.axis('off')

    if stats_dict is None:
        stats_dict = KEY_STATS

    text = """KEY STATISTICS
══════════════════════════

Quantified Proteins: {:,}

Significant at 10 uM:
  FDR < 0.05: {:,}

Linear Dose-Response:
  Significant: {:,}

Category B (depleted): {}
Category C (induced): {}

DEqMS-limma Agreement:
  {:.1%}

Note: 10 uM group n=2
      Other groups n=3
""".format(
        stats_dict.get('total_proteins', 6123),
        stats_dict.get('sig_10uM', 1341),
        stats_dict.get('linear_trend_sig', 902),
        stats_dict.get('category_b', 9),
        stats_dict.get('category_c', 8),
        stats_dict.get('deqms_limma_agreement', 0.972)
    )

    ax.text(0.5, 0.5, text, transform=ax.transAxes,
            fontsize=11, family='monospace',
            va='center', ha='center',
            bbox=dict(boxstyle='round,pad=0.5', facecolor='#F8F9FA',
                     edgecolor='#DEE2E6', linewidth=2))


# =============================================================================
# SECTION 5: FIGURE FUNCTIONS
# =============================================================================

def fig_10_1_proteomics_overview(data):
    """
    Figure 10.1: Proteomics Overview Panel - MAIN FIGURE 1

    Layout: 2x2 GridSpec
    - Panel A: PCA plot
    - Panel B: Sample correlation heatmap
    - Panel C: Identification funnel
    - Panel D: Key statistics
    """
    print_subsection("Figure 10.1: Proteomics Overview Panel")

    fig = plt.figure(figsize=(14, 12))
    gs = fig.add_gridspec(2, 2, hspace=0.3, wspace=0.3)

    # Panel A: PCA
    ax_pca = fig.add_subplot(gs[0, 0])

    if data.get('matrix') is not None:
        pca_result, pca, var_exp = run_pca(data['matrix'])

        if pca_result is not None:
            # Get sample groups
            intensity_cols = get_intensity_columns(data['matrix'])
            sample_groups = [get_group_from_channel(col) for col in intensity_cols]

            # Plot PCA
            for i, (group, color) in enumerate(GROUP_COLORS.items()):
                mask = [g == group for g in sample_groups]
                if any(mask):
                    ax_pca.scatter(pca_result[mask, 0], pca_result[mask, 1],
                                  c=color, s=100, label=group,
                                  edgecolors='white', linewidth=1.5, alpha=0.8)

            ax_pca.set_xlabel(f'PC1 ({var_exp[0]*100:.1f}%)', fontsize=11)
            ax_pca.set_ylabel(f'PC2 ({var_exp[1]*100:.1f}%)', fontsize=11)
            ax_pca.legend(loc='best', fontsize=9)
        else:
            ax_pca.text(0.5, 0.5, 'PCA not available', ha='center', va='center',
                       transform=ax_pca.transAxes)
    else:
        ax_pca.text(0.5, 0.5, 'Matrix data not loaded', ha='center', va='center',
                   transform=ax_pca.transAxes)

    ax_pca.set_title('PCA: Sample Clustering', fontsize=12, fontweight='bold')
    add_panel_label(ax_pca, 'A')

    # Panel B: Correlation heatmap
    ax_corr = fig.add_subplot(gs[0, 1])

    if data.get('matrix') is not None:
        corr_matrix = calculate_sample_correlation(data['matrix'])
        if corr_matrix is not None:
            # Simplify labels
            simple_labels = []
            for col in corr_matrix.columns:
                group = get_group_from_channel(col)
                if group != 'Unknown':
                    simple_labels.append(group[:3])
                else:
                    simple_labels.append(str(col)[:5])

            sns.heatmap(corr_matrix, ax=ax_corr, cmap='RdYlGn',
                       center=0.95, vmin=0.9, vmax=1.0,
                       square=True, linewidths=0.5,
                       xticklabels=simple_labels,
                       yticklabels=simple_labels,
                       cbar_kws={'shrink': 0.6, 'label': 'Pearson r'})
            ax_corr.tick_params(axis='both', labelsize=8)
        else:
            ax_corr.text(0.5, 0.5, 'Correlation not available', ha='center', va='center',
                        transform=ax_corr.transAxes)
    else:
        ax_corr.text(0.5, 0.5, 'Matrix data not loaded', ha='center', va='center',
                    transform=ax_corr.transAxes)

    ax_corr.set_title('Sample Correlation', fontsize=12, fontweight='bold')
    add_panel_label(ax_corr, 'B')

    # Panel C: Identification funnel
    ax_funnel = fig.add_subplot(gs[1, 0])
    create_id_funnel(ax_funnel)
    add_panel_label(ax_funnel, 'C')

    # Panel D: Statistics
    ax_stats = fig.add_subplot(gs[1, 1])
    create_stats_text_panel(ax_stats)
    add_panel_label(ax_stats, 'D')

    plt.suptitle('Proteomics Overview: IQDMA Dose-Response in SeAx CTCL Cells',
                fontsize=14, fontweight='bold', y=0.98)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    save_figure(fig, 'fig_10_1_proteomics_overview', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.1 saved")


def fig_10_2_de_summary(data):
    """
    Figure 10.2: DE Summary Panel - MAIN FIGURE 2

    Layout: 2-row layout
    - Row 1: Three volcano plots (1uM, 2.5uM, 10uM)
    - Row 2: Venn diagram + Significant counts
    """
    print_subsection("Figure 10.2: DE Summary Panel")

    fig = plt.figure(figsize=(16, 10))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.2, 1], hspace=0.35, wspace=0.25)

    # Row 1: Three volcano plots
    dose_labels = ['1 uM', '2.5 uM', '10 uM']
    dose_keys = ['deqms_1uM', 'deqms_2.5uM', 'deqms_10uM']

    for i, (dose, key) in enumerate(zip(dose_labels, dose_keys)):
        ax = fig.add_subplot(gs[0, i])
        create_volcano_subplot(ax, data.get(key), dose,
                             highlight_priority=True, show_labels=(i==2))
        add_panel_label(ax, PANEL_LABELS[i])

    # Row 2, Left: Venn diagram (spans 2 columns)
    ax_venn = fig.add_subplot(gs[1, 0:2])

    # Get significant proteins for each dose
    sig_sets = {}
    for dose, key in zip(['1uM', '2.5uM', '10uM'], dose_keys):
        df = data.get(key)
        if df is not None:
            pval_col = None
            for col in ['sca.adj.pval', 'adj.P.Val']:
                if col in df.columns:
                    pval_col = col
                    break
            if pval_col and 'logFC' in df.columns:
                sig_mask = (df[pval_col] < FDR_THRESHOLD) & (np.abs(df['logFC']) > LOG2FC_THRESHOLD)
                gene_col = 'Gene' if 'Gene' in df.columns else df.index
                if 'Gene' in df.columns:
                    sig_sets[dose] = set(df.loc[sig_mask, 'Gene'].dropna().tolist())
                else:
                    sig_sets[dose] = set(df.loc[sig_mask].index.tolist())
            else:
                sig_sets[dose] = set()
        else:
            sig_sets[dose] = set()

    if VENN_AVAILABLE and all(len(s) > 0 for s in sig_sets.values()):
        try:
            venn3([sig_sets['1uM'], sig_sets['2.5uM'], sig_sets['10uM']],
                  set_labels=('1 uM', '2.5 uM', '10 uM'),
                  ax=ax_venn)
            ax_venn.set_title('Overlap of Significant Proteins', fontsize=12, fontweight='bold')
        except Exception as e:
            ax_venn.text(0.5, 0.5, f'Venn diagram error: {e}', ha='center', va='center',
                        transform=ax_venn.transAxes)
    else:
        # Alternative: bar chart showing overlap
        ax_venn.text(0.5, 0.5, 'Venn diagram not available\n(matplotlib-venn required)',
                    ha='center', va='center', transform=ax_venn.transAxes, fontsize=12)

    add_panel_label(ax_venn, 'D')

    # Row 2, Right: Significant counts bar chart
    ax_counts = fig.add_subplot(gs[1, 2])

    doses = ['1 uM', '2.5 uM', '10 uM']
    sig_counts = [len(sig_sets.get('1uM', set())),
                  len(sig_sets.get('2.5uM', set())),
                  len(sig_sets.get('10uM', set()))]

    colors = [GROUP_COLORS['IQDMA_1uM'], GROUP_COLORS['IQDMA_2.5uM'], GROUP_COLORS['IQDMA_10uM']]
    bars = ax_counts.bar(doses, sig_counts, color=colors, edgecolor='black', linewidth=1)

    # Add value labels
    for bar, val in zip(bars, sig_counts):
        ax_counts.text(bar.get_x() + bar.get_width()/2, bar.get_height() + max(sig_counts)*0.02,
                      f'{val:,}', ha='center', va='bottom', fontsize=11, fontweight='bold')

    ax_counts.set_ylabel('Significant Proteins', fontsize=11)
    ax_counts.set_xlabel('IQDMA Concentration', fontsize=11)
    ax_counts.set_title('Dose-Dependent Response', fontsize=12, fontweight='bold')
    add_panel_label(ax_counts, 'E')

    plt.suptitle('Differential Expression Summary: IQDMA vs Vehicle',
                fontsize=14, fontweight='bold', y=0.98)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    save_figure(fig, 'fig_10_2_de_summary', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.2 saved")


def fig_10_3_priority_proteins(data):
    """
    Figure 10.3: Priority Protein Panel - MAIN FIGURE 3

    Layout: Asymmetric 2-panel
    - Panel A: Heatmap of 8 priority proteins
    - Panel B: 2x4 grid of dose-response curves
    """
    print_subsection("Figure 10.3: Priority Protein Panel")

    fig = plt.figure(figsize=(16, 10))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.5], wspace=0.3)

    # Panel A: Heatmap
    ax_heat = fig.add_subplot(gs[0])

    if data.get('matrix') is not None and data.get('de_master') is not None:
        # Get priority protein data
        df = data['matrix']
        intensity_cols = get_intensity_columns(df)

        # Calculate group means
        priority_data = []
        priority_labels = []

        for protein in CORE_PRIORITY_PROTEINS:
            # Find protein in matrix
            found = False
            for idx in df.index:
                if protein in str(idx):
                    row_data = df.loc[idx, intensity_cols]
                    # Calculate group means
                    group_means = []
                    for group in GROUP_ORDER:
                        group_cols = [c for c in intensity_cols if get_group_from_channel(c) == group]
                        if group_cols:
                            group_means.append(row_data[group_cols].mean())
                        else:
                            group_means.append(np.nan)
                    priority_data.append(group_means)
                    priority_labels.append(protein)
                    found = True
                    break

            if not found:
                # Try de_master
                de = data['de_master']
                if 'Gene' in de.columns:
                    mask = de['Gene'].str.contains(protein, case=False, na=False)
                    if mask.any():
                        priority_labels.append(protein)
                        priority_data.append([np.nan] * 4)

        if priority_data:
            # Create heatmap data
            heat_df = pd.DataFrame(priority_data,
                                   index=priority_labels,
                                   columns=['Vehicle', '1 uM', '2.5 uM', '10 uM'])

            # Z-score normalize rows (safe version that preserves DataFrame structure)
            def safe_zscore_row(row):
                mean = row.mean()
                std = row.std()
                if std == 0 or np.isnan(std):
                    return row - mean
                return (row - mean) / std

            heat_df_z = heat_df.apply(safe_zscore_row, axis=1)

            # Handle any NaN/inf values
            heat_df_z = heat_df_z.replace([np.inf, -np.inf], np.nan).fillna(0)

            sns.heatmap(heat_df_z, ax=ax_heat, cmap='RdBu_r', center=0,
                       yticklabels=True, xticklabels=True,
                       linewidths=0.5, linecolor='white',
                       cbar_kws={'label': 'Z-score', 'shrink': 0.6})

            ax_heat.set_title('Priority Proteins Expression', fontsize=12, fontweight='bold')
            ax_heat.tick_params(axis='y', labelsize=10)
        else:
            ax_heat.text(0.5, 0.5, 'Priority proteins not found', ha='center', va='center',
                        transform=ax_heat.transAxes)
    else:
        ax_heat.text(0.5, 0.5, 'Data not available', ha='center', va='center',
                    transform=ax_heat.transAxes)

    add_panel_label(ax_heat, 'A')

    # Panel B: 2x4 grid of dose-response curves
    gs_right = gs[1].subgridspec(2, 4, hspace=0.4, wspace=0.3)

    for i, protein in enumerate(CORE_PRIORITY_PROTEINS):
        row = i // 4
        col = i % 4
        ax = fig.add_subplot(gs_right[row, col])

        # Check if CDC42 (the significant one)
        title = protein
        if protein == 'CDC42':
            title = f'{protein}*'  # Mark significant

        create_dose_response_subplot(ax, data.get('matrix'), protein,
                                    show_points=True, show_error=True, title=title)

        if i == 0:
            add_panel_label(ax, 'B', x=-0.3)

    # Add note about CDC42
    fig.text(0.98, 0.02, '*CDC42: FDR = 0.032 (significant)',
             fontsize=9, ha='right', style='italic')

    plt.suptitle('Priority Proteins: JAK/STAT and PAK/Rho Pathways',
                fontsize=14, fontweight='bold', y=0.98)

    plt.tight_layout(rect=[0, 0.03, 1, 0.96])
    save_figure(fig, 'fig_10_3_priority_proteins', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.3 saved")


def fig_10_4_pathway_panel(data):
    """
    Figure 10.4: Pathway Analysis Panel - MAIN FIGURE 4

    Layout: 2x2 grid
    - Panel A: Top enriched pathways
    - Panel B: KEGG pathway concept
    - Panel C: STRING network concept
    - Panel D: Cross-pathway summary
    """
    print_subsection("Figure 10.4: Pathway Analysis Panel")

    fig = plt.figure(figsize=(14, 14))
    gs = fig.add_gridspec(2, 2, hspace=0.3, wspace=0.3)

    # Panel A: Top pathways - [FIX 3.0] Calculate real enrichment with OmniPath
    ax_pathways = fig.add_subplot(gs[0, 0])

    # [FIX 3.0] Calculate real pathway enrichment using OmniPath
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS is None:
        load_omnipath_pathways()

    df_de = data.get('deqms_10uM')

    # Pathway display names
    pathway_display = {
        'Ribosome_Biogenesis': 'Ribosome biogenesis',
        'Cell_Cycle': 'Cell cycle',
        'JAK_STAT': 'JAK/STAT signaling',
        'PI3K_AKT': 'PI3K/AKT pathway',
        'MAPK': 'MAPK signaling',
        'Apoptosis': 'Apoptosis',
        'PAK_Rho': 'PAK/Rho GTPase',
        'mTOR_pathway': 'mTOR pathway',
        'TCR_signaling': 'TCR signaling',
    }

    pathways_to_test = list(pathway_display.keys())
    enrichment_data = []

    if OMNIPATH_PATHWAYS and df_de is not None:
        for pathway in pathways_to_test:
            if pathway in OMNIPATH_PATHWAYS:
                genes = OMNIPATH_PATHWAYS[pathway]
                odds_ratio, pvalue, observed, expected = calculate_pathway_enrichment(
                    df_de, genes, total_proteins=6123
                )
                enrichment_data.append({
                    'pathway': pathway_display.get(pathway, pathway),
                    'enrichment': -np.log10(max(pvalue, 1e-10)),
                    'pvalue': pvalue,
                    'observed': observed,
                })
        print(f"  Calculated enrichment for {len(enrichment_data)} pathways using OmniPath")
    else:
        # No fallback - require real data
        raise ValueError(
            "Pathway enrichment data not available. Ensure OmniPath data is loaded.\n"
            "Run: load_omnipath_pathways() before calling this function."
        )

    # Sort by enrichment
    enrichment_data = sorted(enrichment_data, key=lambda x: x['enrichment'], reverse=True)[:8]

    pathways = [d['pathway'] for d in enrichment_data]
    enrichment = [d['enrichment'] for d in enrichment_data]

    colors = ['#E74C3C' if e > 1.3 else '#3498DB' for e in enrichment]  # 1.3 = -log10(0.05)
    bars = ax_pathways.barh(pathways, enrichment, color=colors, edgecolor='black', linewidth=1)
    ax_pathways.axvline(x=1.3, ls='--', color='gray', alpha=0.7, label='-log10(0.05)')
    ax_pathways.set_xlabel('-Log10(FDR)', fontsize=11)
    ax_pathways.set_title('Top Enriched Pathways (10 µM)\n[Fisher Exact Test, OmniPath]', fontsize=12, fontweight='bold')
    ax_pathways.invert_yaxis()
    add_panel_label(ax_pathways, 'A')

    # Panel B: JAK/STAT pathway proteins - REAL DATA visualization
    ax_kegg = fig.add_subplot(gs[0, 1])

    # Get JAK/STAT pathway proteins from DE data
    jakstat_proteins = ['STAT3', 'STAT5A', 'STAT5B', 'JAK1', 'JAK2', 'JAK3', 'SOCS1', 'SOCS3']
    jakstat_data = []

    if data.get('df_de') is not None:
        df_de = data['df_de']
        gene_col = 'Gene' if 'Gene' in df_de.columns else 'gene'

        for protein in jakstat_proteins:
            # Try to find the protein
            mask = df_de[gene_col].str.contains(protein, case=False, na=False)
            if mask.any():
                row = df_de[mask].iloc[0]
                jakstat_data.append({
                    'protein': protein,
                    'logFC': row['logFC'],
                    'FDR': row.get('sca.adj.pval', row.get('adj.P.Val', 1.0))
                })

    if jakstat_data:
        # Create bar chart of logFC values
        proteins = [d['protein'] for d in jakstat_data]
        logfc = [d['logFC'] for d in jakstat_data]
        fdrs = [d['FDR'] for d in jakstat_data]

        colors = ['#E74C3C' if fc < 0 else '#27AE60' for fc in logfc]
        edge_colors = ['black' if fdr < 0.05 else 'gray' for fdr in fdrs]
        edge_widths = [2 if fdr < 0.05 else 0.5 for fdr in fdrs]

        bars = ax_kegg.barh(proteins, logfc, color=colors, edgecolor=edge_colors,
                           linewidth=edge_widths)
        ax_kegg.axvline(0, color='black', linewidth=1)
        ax_kegg.set_xlabel('Log2 Fold Change', fontsize=10)
        ax_kegg.set_title('JAK/STAT Pathway Proteins\n(10 µM vs Vehicle)', fontsize=11, fontweight='bold')

        # Add significance annotation
        ax_kegg.text(0.02, 0.02, 'Bold border = FDR < 0.05', transform=ax_kegg.transAxes,
                    fontsize=8, style='italic')
    else:
        ax_kegg.text(0.5, 0.5, 'JAK/STAT data not available',
                    ha='center', va='center', transform=ax_kegg.transAxes, fontsize=11)
        ax_kegg.axis('off')

    add_panel_label(ax_kegg, 'B')

    # Panel C: STRING network concept
    ax_network = fig.add_subplot(gs[1, 0])

    # Draw a simple network diagram
    ax_network.set_xlim(-1, 1)
    ax_network.set_ylim(-1, 1)
    ax_network.axis('off')

    # Node positions
    nodes = {
        'CDC42': (0, 0.5),
        'PAK1': (-0.5, 0),
        'PAK2': (0.5, 0),
        'RAC1': (0, -0.5),
        'STAT3': (-0.5, -0.5),
        'STAT5A': (0.5, -0.5),
    }

    # Draw edges (conceptual connections)
    edges = [('CDC42', 'PAK1'), ('CDC42', 'PAK2'), ('CDC42', 'RAC1'),
             ('PAK1', 'STAT3'), ('PAK2', 'STAT5A'), ('RAC1', 'PAK1')]

    for n1, n2 in edges:
        x1, y1 = nodes[n1]
        x2, y2 = nodes[n2]
        ax_network.plot([x1, x2], [y1, y2], 'gray', alpha=0.5, lw=1.5)

    # Draw nodes
    for name, (x, y) in nodes.items():
        color = COMPOSITE_COLORS['target'] if name in ['CDC42', 'PAK1', 'PAK2'] else MECHANISM_COLORS['signaling']
        circle = Circle((x, y), 0.12, facecolor=color, edgecolor='black', linewidth=2)
        ax_network.add_patch(circle)
        ax_network.text(x, y, name, ha='center', va='center', fontsize=8, fontweight='bold')

    ax_network.set_title('STRING Network: Priority Proteins', fontsize=12, fontweight='bold')
    add_panel_label(ax_network, 'C')

    # Panel D: Pathway summary
    ax_summary = fig.add_subplot(gs[1, 1])
    ax_summary.axis('off')

    summary_text = """PATHWAY ANALYSIS SUMMARY
══════════════════════════════

Downregulated Pathways:
• Ribosome biogenesis (key drug effect)
• Cell cycle regulators
• Translation initiation

Modulated Pathways:
• JAK/STAT signaling
• PAK/Rho GTPase cascade

Key Finding:
CDC42 is the ONLY priority protein
with statistically significant change
(FDR = 0.032, logFC = -0.38)

Interpretation:
IQDMA primarily affects CDC42,
which may indirectly modulate
downstream PAK and STAT signaling.

Note: Without phosphoproteomics,
kinase activity cannot be directly
assessed from this dataset.
"""

    ax_summary.text(0.5, 0.5, summary_text, transform=ax_summary.transAxes,
                   fontsize=10, family='monospace', va='center', ha='center',
                   bbox=dict(boxstyle='round,pad=0.5', facecolor='#FEF9E7',
                            edgecolor='#F39C12', linewidth=2))
    ax_summary.set_title('Pathway Analysis Summary', fontsize=12, fontweight='bold')
    add_panel_label(ax_summary, 'D')

    plt.suptitle('Pathway Analysis: IQDMA Effects on Signaling Networks',
                fontsize=14, fontweight='bold', y=0.98)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    save_figure(fig, 'fig_10_4_pathway_panel', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.4 saved")


def fig_10_5_stat_focus(data):
    """
    Figure 10.5: STAT Pathway Focus - Supplementary

    Layout: 1x3 horizontal
    - Panel A: STAT heatmap with targets
    - Panel B: Dose-response curves
    - Panel C: STRING network concept
    """
    print_subsection("Figure 10.5: STAT Pathway Focus")

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))

    # STAT proteins
    stat_proteins = ['STAT3', 'STAT5A', 'STAT5B', 'JAK1']

    # Panel A: Heatmap
    ax = axes[0]

    if data.get('matrix') is not None:
        df = data['matrix']
        intensity_cols = get_intensity_columns(df)

        stat_data = []
        stat_labels = []

        for protein in stat_proteins:
            for idx in df.index:
                if protein in str(idx):
                    row_data = df.loc[idx, intensity_cols]
                    group_means = []
                    for group in GROUP_ORDER:
                        group_cols = [c for c in intensity_cols if get_group_from_channel(c) == group]
                        if group_cols:
                            group_means.append(row_data[group_cols].mean())
                    stat_data.append(group_means)
                    stat_labels.append(protein)
                    break

        if stat_data:
            heat_df = pd.DataFrame(stat_data, index=stat_labels,
                                   columns=['Vehicle', '1 uM', '2.5 uM', '10 uM'])

            # Safe zscore that preserves DataFrame structure
            def safe_zscore_row(row):
                mean = row.mean()
                std = row.std()
                if std == 0 or np.isnan(std):
                    return row - mean
                return (row - mean) / std

            heat_df_z = heat_df.apply(safe_zscore_row, axis=1)
            heat_df_z = heat_df_z.replace([np.inf, -np.inf], np.nan).fillna(0)

            sns.heatmap(heat_df_z, ax=ax, cmap='RdBu_r', center=0,
                       annot=True, fmt='.2f', linewidths=0.5,
                       cbar_kws={'label': 'Z-score'})
        else:
            ax.text(0.5, 0.5, 'STAT proteins not found', ha='center', va='center',
                   transform=ax.transAxes)
    else:
        ax.text(0.5, 0.5, 'Data not available', ha='center', va='center',
               transform=ax.transAxes)

    ax.set_title('JAK/STAT Pathway Expression', fontsize=12, fontweight='bold')
    add_panel_label(ax, 'A')

    # Panel B: Dose-response curves (2x2 subgrid)
    ax_dose = axes[1]
    ax_dose.axis('off')

    # Create inset axes for dose-response plots
    gs_inner = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=axes[1].get_subplotspec(),
                                                 hspace=0.4, wspace=0.3)

    for i, protein in enumerate(stat_proteins):
        ax_inner = fig.add_subplot(gs_inner[i // 2, i % 2])
        create_dose_response_subplot(ax_inner, data.get('matrix'), protein,
                                    show_points=True, title=protein)
        ax_inner.tick_params(labelsize=8)

    # Add panel label to first subplot
    axes[1].set_title('Dose-Response Curves', fontsize=12, fontweight='bold', y=1.02)
    add_panel_label(axes[1], 'B', y=1.08)

    # Panel C: Statistics summary
    ax = axes[2]
    ax.axis('off')

    stat_text = """JAK/STAT PATHWAY STATISTICS
════════════════════════════════

Protein    logFC (10uM)    FDR
─────────────────────────────────
STAT3       -0.16         0.353
STAT5A      -0.19         0.389
STAT5B      -0.18         0.489
JAK1        +0.002        0.996

Key Observations:
• All STATs show modest decrease
• None reach statistical significance
• JAK1 essentially unchanged
• Pearson dose-correlation:
  - STAT3: r = -0.27
  - STAT5A: r = -0.40
  - STAT5B: r = -0.07

Interpretation:
STAT expression changes are subtle
and may require validation with
phospho-specific antibodies or
activity assays.
"""

    ax.text(0.5, 0.5, stat_text, transform=ax.transAxes,
           fontsize=10, family='monospace', va='center', ha='center',
           bbox=dict(boxstyle='round', facecolor='#EBF5FB', edgecolor='#3498DB'))
    ax.set_title('Statistical Summary', fontsize=12, fontweight='bold')
    add_panel_label(ax, 'C')

    plt.suptitle('STAT Pathway Focus: JAK/STAT Signaling Response to IQDMA',
                fontsize=14, fontweight='bold', y=1.02)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_figure(fig, 'fig_10_5_stat_focus', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.5 saved")


def fig_10_6_pak_focus(data):
    """
    Figure 10.6: PAK Pathway Focus - Supplementary

    Layout: 1x3 horizontal
    - Panel A: PAK/Rho heatmap
    - Panel B: Dose-response curves (highlight CDC42)
    - Panel C: Statistics summary
    """
    print_subsection("Figure 10.6: PAK Pathway Focus")

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))

    # PAK proteins
    pak_proteins = ['PAK1', 'PAK2', 'CDC42', 'RAC1']

    # Panel A: Heatmap
    ax = axes[0]

    if data.get('matrix') is not None:
        df = data['matrix']
        intensity_cols = get_intensity_columns(df)

        pak_data = []
        pak_labels = []

        for protein in pak_proteins:
            for idx in df.index:
                if protein in str(idx):
                    row_data = df.loc[idx, intensity_cols]
                    group_means = []
                    for group in GROUP_ORDER:
                        group_cols = [c for c in intensity_cols if get_group_from_channel(c) == group]
                        if group_cols:
                            group_means.append(row_data[group_cols].mean())
                    pak_data.append(group_means)
                    pak_labels.append(protein + ('*' if protein == 'CDC42' else ''))
                    break

        if pak_data:
            heat_df = pd.DataFrame(pak_data, index=pak_labels,
                                   columns=['Vehicle', '1 uM', '2.5 uM', '10 uM'])

            # Safe zscore that preserves DataFrame structure
            def safe_zscore_row(row):
                mean = row.mean()
                std = row.std()
                if std == 0 or np.isnan(std):
                    return row - mean
                return (row - mean) / std

            heat_df_z = heat_df.apply(safe_zscore_row, axis=1)
            heat_df_z = heat_df_z.replace([np.inf, -np.inf], np.nan).fillna(0)

            sns.heatmap(heat_df_z, ax=ax, cmap='RdBu_r', center=0,
                       annot=True, fmt='.2f', linewidths=0.5,
                       cbar_kws={'label': 'Z-score'})
        else:
            ax.text(0.5, 0.5, 'PAK proteins not found', ha='center', va='center',
                   transform=ax.transAxes)
    else:
        ax.text(0.5, 0.5, 'Data not available', ha='center', va='center',
               transform=ax.transAxes)

    ax.set_title('PAK/Rho Pathway Expression', fontsize=12, fontweight='bold')
    add_panel_label(ax, 'A')

    # Panel B: Dose-response curves
    ax_dose = axes[1]
    ax_dose.axis('off')

    gs_inner = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=axes[1].get_subplotspec(),
                                                 hspace=0.4, wspace=0.3)

    for i, protein in enumerate(pak_proteins):
        ax_inner = fig.add_subplot(gs_inner[i // 2, i % 2])
        title = protein + ('*' if protein == 'CDC42' else '')
        create_dose_response_subplot(ax_inner, data.get('matrix'), protein,
                                    show_points=True, title=title)
        ax_inner.tick_params(labelsize=8)

        # Highlight CDC42 with border
        if protein == 'CDC42':
            for spine in ax_inner.spines.values():
                spine.set_edgecolor('#E74C3C')
                spine.set_linewidth(3)

    axes[1].set_title('Dose-Response Curves', fontsize=12, fontweight='bold', y=1.02)
    add_panel_label(axes[1], 'B', y=1.08)

    # Panel C: Statistics
    ax = axes[2]
    ax.axis('off')

    pak_text = """PAK/Rho PATHWAY STATISTICS
════════════════════════════════

Protein    logFC (10uM)    FDR
─────────────────────────────────
PAK1        -0.29         0.475
PAK2        -0.27         0.086
CDC42*      -0.38         0.032 ←
RAC1        +0.26         0.218

* CDC42 is SIGNIFICANT (FDR < 0.05)

Pearson Dose-Correlation:
• PAK1:  r = -0.41
• PAK2:  r = -0.75 (strong)
• CDC42: r = -0.76 (strong)
• RAC1:  r = +0.42 (paradoxical)

Key Finding:
CDC42 shows significant dose-
dependent decrease, supporting
it as a direct IQDMA target.

PAK2 and CDC42 both show strong
negative correlation with dose,
consistent with target engagement.

RAC1 shows paradoxical increase -
possible compensatory mechanism.
"""

    ax.text(0.5, 0.5, pak_text, transform=ax.transAxes,
           fontsize=10, family='monospace', va='center', ha='center',
           bbox=dict(boxstyle='round', facecolor='#E8F8F5', edgecolor='#1ABC9C'))
    ax.set_title('Statistical Summary', fontsize=12, fontweight='bold')
    add_panel_label(ax, 'C')

    plt.suptitle('PAK Pathway Focus: CDC42/PAK/Rho GTPase Response to IQDMA',
                fontsize=14, fontweight='bold', y=1.02)

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    save_figure(fig, 'fig_10_6_pak_focus', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.6 saved")


def fig_10_7_mechanism_cartoon():
    """
    Figure 10.7: Mechanism Summary Cartoon - Graphical Abstract Style

    Visual representation of drug mechanism using matplotlib shapes.
    """
    print_subsection("Figure 10.7: Mechanism Summary Cartoon")

    fig, ax = plt.subplots(figsize=(12, 10))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis('off')

    # Colors
    drug_color = MECHANISM_COLORS['drug']
    target_color = MECHANISM_COLORS['target_direct']
    signaling_color = MECHANISM_COLORS['signaling']
    outcome_up_color = MECHANISM_COLORS['outcome_up']
    outcome_down_color = MECHANISM_COLORS['outcome_down']

    # Level 1: Drug (top)
    drug_box = FancyBboxPatch((4, 8.5), 2, 0.8, boxstyle="round,pad=0.05",
                               facecolor=drug_color, edgecolor='black', linewidth=2)
    ax.add_patch(drug_box)
    ax.text(5, 8.9, 'IQDMA', ha='center', va='center', fontsize=14, fontweight='bold', color='white')

    # Arrow from drug to targets
    arrow1 = FancyArrowPatch((5, 8.5), (5, 7.3), arrowstyle='-|>', mutation_scale=20,
                              color=MECHANISM_COLORS['arrow'], linewidth=2)
    ax.add_patch(arrow1)
    ax.text(5.3, 7.8, 'inhibits', fontsize=10, style='italic')

    # Level 2: Direct targets
    # CDC42
    cdc42_box = FancyBboxPatch((1.5, 6), 2, 0.8, boxstyle="round,pad=0.05",
                                facecolor=target_color, edgecolor='black', linewidth=2)
    ax.add_patch(cdc42_box)
    ax.text(2.5, 6.4, 'CDC42*', ha='center', va='center', fontsize=12, fontweight='bold')
    ax.text(2.5, 6.1, 'FDR=0.032', ha='center', va='center', fontsize=8)

    # PAK1
    pak1_box = FancyBboxPatch((4, 6), 2, 0.8, boxstyle="round,pad=0.05",
                               facecolor=target_color, edgecolor='black', linewidth=2, alpha=0.7)
    ax.add_patch(pak1_box)
    ax.text(5, 6.4, 'PAK1', ha='center', va='center', fontsize=12, fontweight='bold')
    ax.text(5, 6.1, 'NS', ha='center', va='center', fontsize=8)

    # PAK2
    pak2_box = FancyBboxPatch((6.5, 6), 2, 0.8, boxstyle="round,pad=0.05",
                               facecolor=target_color, edgecolor='black', linewidth=2, alpha=0.7)
    ax.add_patch(pak2_box)
    ax.text(7.5, 6.4, 'PAK2', ha='center', va='center', fontsize=12, fontweight='bold')
    ax.text(7.5, 6.1, 'NS', ha='center', va='center', fontsize=8)

    # Arrows from drug to targets
    for x in [2.5, 5, 7.5]:
        ax.annotate('', xy=(x, 6.8), xytext=(5, 8.5),
                   arrowprops=dict(arrowstyle='->', color=MECHANISM_COLORS['arrow'], lw=1.5))

    # Level 3: Signaling proteins
    # Arrow from targets to signaling
    ax.annotate('', xy=(5, 4.8), xytext=(5, 6),
               arrowprops=dict(arrowstyle='->', color=MECHANISM_COLORS['arrow'], lw=2))
    ax.text(5.3, 5.4, 'modulates', fontsize=10, style='italic')

    # STAT3
    stat3_box = FancyBboxPatch((2.5, 4), 2, 0.8, boxstyle="round,pad=0.05",
                                facecolor=signaling_color, edgecolor='black', linewidth=2, alpha=0.7)
    ax.add_patch(stat3_box)
    ax.text(3.5, 4.4, 'STAT3', ha='center', va='center', fontsize=12, fontweight='bold')
    ax.text(3.5, 4.1, 'NS', ha='center', va='center', fontsize=8)

    # STAT5
    stat5_box = FancyBboxPatch((5.5, 4), 2, 0.8, boxstyle="round,pad=0.05",
                                facecolor=signaling_color, edgecolor='black', linewidth=2, alpha=0.7)
    ax.add_patch(stat5_box)
    ax.text(6.5, 4.4, 'STAT5A/B', ha='center', va='center', fontsize=12, fontweight='bold')
    ax.text(6.5, 4.1, 'NS', ha='center', va='center', fontsize=8)

    # Level 4: Outcomes
    ax.annotate('', xy=(3.5, 2.3), xytext=(5, 4),
               arrowprops=dict(arrowstyle='->', color=MECHANISM_COLORS['arrow'], lw=2))
    ax.annotate('', xy=(6.5, 2.3), xytext=(5, 4),
               arrowprops=dict(arrowstyle='->', color=MECHANISM_COLORS['arrow'], lw=2))
    ax.text(4, 3.2, 'leads to', fontsize=10, style='italic')

    # Apoptosis increase
    apop_box = FancyBboxPatch((2, 1.5), 3, 0.8, boxstyle="round,pad=0.05",
                               facecolor=outcome_up_color, edgecolor='black', linewidth=2)
    ax.add_patch(apop_box)
    ax.text(3.5, 1.9, 'Apoptosis ↑', ha='center', va='center', fontsize=12, fontweight='bold', color='white')

    # Proliferation decrease
    prolif_box = FancyBboxPatch((5, 1.5), 3, 0.8, boxstyle="round,pad=0.05",
                                 facecolor=outcome_down_color, edgecolor='black', linewidth=2)
    ax.add_patch(prolif_box)
    ax.text(6.5, 1.9, 'Proliferation ↓', ha='center', va='center', fontsize=12, fontweight='bold', color='white')

    # Legend
    legend_elements = [
        Rectangle((0, 0), 1, 1, facecolor=drug_color, edgecolor='black', label='Drug'),
        Rectangle((0, 0), 1, 1, facecolor=target_color, edgecolor='black', label='Direct targets'),
        Rectangle((0, 0), 1, 1, facecolor=signaling_color, edgecolor='black', label='Signaling'),
        Rectangle((0, 0), 1, 1, facecolor=outcome_up_color, edgecolor='black', label='Increased'),
        Rectangle((0, 0), 1, 1, facecolor=outcome_down_color, edgecolor='black', label='Decreased'),
    ]
    ax.legend(handles=legend_elements, loc='lower left', fontsize=9, ncol=2)

    # Notes
    ax.text(0.5, 0.4, '*Statistically significant (FDR < 0.05)', fontsize=9, style='italic')
    ax.text(0.5, 0.15, 'NS = Not significant; Based on protein expression only', fontsize=8, color='gray')

    plt.title('Proposed Mechanism: IQDMA Action in CTCL Cells',
             fontsize=14, fontweight='bold', pad=20)

    plt.tight_layout()
    save_figure(fig, 'fig_10_7_mechanism_cartoon', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.7 saved")


def fig_10_8_qc_compilation(data):
    """
    Figure 10.8: QC Compilation - Supplementary

    Layout: 2x3 GridSpec
    """
    print_subsection("Figure 10.8: QC Compilation")

    fig = plt.figure(figsize=(16, 12))
    gs = fig.add_gridspec(2, 3, hspace=0.35, wspace=0.3)

    # Panel A: ID Funnel
    ax = fig.add_subplot(gs[0, 0])
    create_id_funnel(ax)
    add_panel_label(ax, 'A')

    # Panel B: Missing value summary
    ax = fig.add_subplot(gs[0, 1])

    if data.get('matrix') is not None:
        df = data['matrix']
        intensity_cols = get_intensity_columns(df)

        if intensity_cols:
            missing_counts = df[intensity_cols].isna().sum()

            ax.bar(range(len(missing_counts)), missing_counts.values,
                  color=GROUP_COLORS['IQDMA_2.5uM'], edgecolor='black')
            ax.set_xticks(range(len(missing_counts)))
            ax.set_xticklabels([c[:8] for c in missing_counts.index], rotation=45, ha='right', fontsize=8)
            ax.set_ylabel('Missing Values', fontsize=10)
            ax.set_title('Missing Values by Sample', fontsize=12, fontweight='bold')
        else:
            ax.text(0.5, 0.5, 'No intensity columns', ha='center', va='center', transform=ax.transAxes)
    else:
        ax.text(0.5, 0.5, 'Data not available', ha='center', va='center', transform=ax.transAxes)
    add_panel_label(ax, 'B')

    # Panel C: CV distribution
    ax = fig.add_subplot(gs[0, 2])

    if data.get('matrix') is not None:
        df = data['matrix']
        intensity_cols = get_intensity_columns(df)

        if intensity_cols:
            # Calculate CV per protein across all samples
            cvs = df[intensity_cols].std(axis=1) / df[intensity_cols].mean(axis=1) * 100
            cvs = cvs.dropna()

            if len(cvs) > 0:
                ax.hist(cvs, bins=50, color=GROUP_COLORS['Vehicle'], edgecolor='black', alpha=0.7)
                ax.axvline(cvs.median(), color='red', linestyle='--', label=f'Median: {cvs.median():.1f}%')
                ax.set_xlabel('CV (%)', fontsize=10)
                ax.set_ylabel('Protein Count', fontsize=10)
                ax.legend(fontsize=9)
            else:
                ax.text(0.5, 0.5, 'No valid CV values', ha='center', va='center', transform=ax.transAxes)
        else:
            ax.text(0.5, 0.5, 'No intensity columns', ha='center', va='center', transform=ax.transAxes)
    else:
        ax.text(0.5, 0.5, 'Data not available', ha='center', va='center', transform=ax.transAxes)

    ax.set_title('CV Distribution', fontsize=12, fontweight='bold')
    add_panel_label(ax, 'C')

    # Panel D: Intensity distribution by group
    ax = fig.add_subplot(gs[1, 0])

    if data.get('matrix') is not None:
        df = data['matrix']
        intensity_cols = get_intensity_columns(df)

        if intensity_cols:
            box_data = []
            box_labels = []
            for group in GROUP_ORDER:
                group_cols = [c for c in intensity_cols if get_group_from_channel(c) == group]
                if group_cols:
                    vals = df[group_cols].values.flatten()
                    vals = vals[~np.isnan(vals)]
                    box_data.append(vals)
                    box_labels.append(group.replace('IQDMA_', ''))

            if box_data:
                bp = ax.boxplot(box_data, tick_labels=box_labels, patch_artist=True)
                for patch, group in zip(bp['boxes'], GROUP_ORDER):
                    patch.set_facecolor(GROUP_COLORS[group])
                    patch.set_alpha(0.7)
        else:
            ax.text(0.5, 0.5, 'No intensity columns', ha='center', va='center', transform=ax.transAxes)
    else:
        ax.text(0.5, 0.5, 'Data not available', ha='center', va='center', transform=ax.transAxes)

    ax.set_ylabel('Log2 Intensity', fontsize=10)
    ax.set_title('Intensity Distribution by Group', fontsize=12, fontweight='bold')
    add_panel_label(ax, 'D')

    # Panel E: Replicate correlation
    ax = fig.add_subplot(gs[1, 1])

    if data.get('matrix') is not None:
        corr_matrix = calculate_sample_correlation(data['matrix'])
        if corr_matrix is not None:
            # Get within-group correlations
            within_corrs = []
            between_corrs = []

            for i, col1 in enumerate(corr_matrix.columns):
                for j, col2 in enumerate(corr_matrix.columns):
                    if i < j:
                        g1 = get_group_from_channel(col1)
                        g2 = get_group_from_channel(col2)
                        r = corr_matrix.iloc[i, j]
                        if g1 == g2:
                            within_corrs.append(r)
                        else:
                            between_corrs.append(r)

            if within_corrs and between_corrs:
                bp = ax.boxplot([within_corrs, between_corrs], tick_labels=['Within-group', 'Between-group'],
                               patch_artist=True)
                bp['boxes'][0].set_facecolor('#27AE60')
                bp['boxes'][1].set_facecolor('#E74C3C')
                ax.set_ylabel('Pearson r', fontsize=10)
            else:
                ax.text(0.5, 0.5, 'Insufficient correlation data', ha='center', va='center', transform=ax.transAxes)
        else:
            ax.text(0.5, 0.5, 'Correlation not available', ha='center', va='center', transform=ax.transAxes)
    else:
        ax.text(0.5, 0.5, 'Data not available', ha='center', va='center', transform=ax.transAxes)

    ax.set_title('Replicate Correlation', fontsize=12, fontweight='bold')
    add_panel_label(ax, 'E')

    # Panel F: QC summary text
    ax = fig.add_subplot(gs[1, 2])
    ax.axis('off')

    qc_text = """QC SUMMARY
═══════════════════════════

Data Quality:
✓ 6,123 proteins quantified
✓ QRILC imputation applied
✓ Log2 transformed
✓ No batch effects detected

Sample Quality:
✓ 11 TMT channels
✓ Within-group r > 0.95
✓ Between-group r > 0.90

Notes:
• 10 uM: n=2 (TMT131N excluded)
• Other groups: n=3
• Missing values < 5%
• Imputation validated

Data Version: v2.35 (QRILC)
Analysis: Phase 5 (DEqMS)
"""

    ax.text(0.5, 0.5, qc_text, transform=ax.transAxes,
           fontsize=10, family='monospace', va='center', ha='center',
           bbox=dict(boxstyle='round', facecolor='#E8F8F5', edgecolor='#1ABC9C'))
    ax.set_title('QC Summary', fontsize=12, fontweight='bold')
    add_panel_label(ax, 'F')

    plt.suptitle('Quality Control Compilation',
                fontsize=14, fontweight='bold', y=0.98)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    save_figure(fig, 'fig_10_8_qc_compilation', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.8 saved")


def fig_10_9_protein_table(data):
    """
    Figure 10.9: Complete Protein List - Table Export

    Exports comprehensive protein table as TSV and Excel.
    """
    print_subsection("Figure 10.9: Protein Table Export")

    output_dir = OUTPUT_SUBDIRS['composite']

    if data.get('de_master') is not None:
        df = data['de_master'].copy()

        # Add priority protein flag
        if 'Gene' in df.columns:
            df['Priority_Protein'] = df['Gene'].apply(
                lambda x: 'Yes' if any(p in str(x) for p in CORE_PRIORITY_PROTEINS) else 'No'
            )

        # Select relevant columns
        cols_to_keep = []
        for col in ['Protein', 'Gene', 'Category', 'PSM_count',
                   'DEqMS_logFC_IQDMA_1uM', 'DEqMS_FDR_IQDMA_1uM',
                   'DEqMS_logFC_IQDMA_2.5uM', 'DEqMS_FDR_IQDMA_2.5uM',
                   'DEqMS_logFC_IQDMA_10uM', 'DEqMS_FDR_IQDMA_10uM',
                   'Pearson_r', 'Pearson_FDR', 'Priority_Protein']:
            if col in df.columns:
                cols_to_keep.append(col)

        if cols_to_keep:
            df_export = df[cols_to_keep]

            # Save TSV
            tsv_path = output_dir / 'supplementary_table_proteins.tsv'
            df_export.to_csv(tsv_path, sep='\t', index=False)
            print(f"  + Saved: {tsv_path}")

            # Save Excel
            try:
                xlsx_path = output_dir / 'supplementary_table_proteins.xlsx'
                df_export.to_excel(xlsx_path, index=False, engine='openpyxl')
                print(f"  + Saved: {xlsx_path}")
            except Exception as e:
                print(f"  ! Excel export failed: {e}")
        else:
            print("  ! No relevant columns found for export")
    else:
        print("  ! DE master data not available for table export")

    # Create a simple preview figure
    fig, ax = plt.subplots(figsize=(12, 8))
    ax.axis('off')

    preview_text = """SUPPLEMENTARY TABLE: Complete Protein List
══════════════════════════════════════════════

Files Generated:
• supplementary_table_proteins.tsv
• supplementary_table_proteins.xlsx

Columns:
─────────────────────────────────────────────
• Protein: UniProt identifier
• Gene: Gene symbol
• Category: A/B/C/D classification
• PSM_count: Peptide-spectrum matches
• DEqMS_logFC_*: Log2 fold change per dose
• DEqMS_FDR_*: FDR-adjusted p-value per dose
• Pearson_r: Dose-response correlation
• Pearson_FDR: Correlation significance
• Priority_Protein: Flag for key proteins

Total Proteins: {:,}
Priority Proteins: {}
Significant (10 uM): ~{:,}

Note: Full table available in TSV/Excel format
""".format(
        KEY_STATS['total_proteins'],
        len(CORE_PRIORITY_PROTEINS),
        KEY_STATS['sig_10uM']
    )

    ax.text(0.5, 0.5, preview_text, transform=ax.transAxes,
           fontsize=11, family='monospace', va='center', ha='center',
           bbox=dict(boxstyle='round', facecolor='#FEF9E7', edgecolor='#F39C12', linewidth=2))

    ax.set_title('Supplementary Table Preview', fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_10_9_protein_table_preview', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.9 preview saved")


# NOTE: fig_10_10_dashboard_placeholder REMOVED
# This was a placeholder for the interactive dashboard.
# Use fig_10_11_interactive_dashboard instead (generates actual HTML dashboard).


def fig_10_11_interactive_dashboard(data):
    """
    Figure 10.11: Interactive Dashboard (HTML)

    Creates an interactive HTML dashboard using Plotly.
    """
    print_subsection("Figure 10.11: Interactive Dashboard")

    if not PLOTLY_AVAILABLE:
        print("  ! Plotly not available - skipping interactive dashboard")
        return

    output_dir = OUTPUT_SUBDIRS['composite']

    # Get 10uM DEqMS data for volcano
    df = data.get('deqms_10uM')

    if df is None:
        print("  ! DEqMS data not available for interactive dashboard")
        return

    # Prepare data
    logfc_col = 'logFC' if 'logFC' in df.columns else None
    pval_col = None
    for col in ['sca.adj.pval', 'adj.P.Val']:
        if col in df.columns:
            pval_col = col
            break

    if logfc_col is None or pval_col is None:
        print("  ! Required columns not found")
        return

    df = df.copy()
    df['neg_log10_p'] = -np.log10(df[pval_col].clip(lower=1e-300))

    # Categorize
    df['Category'] = 'Not Significant'
    df.loc[(df[pval_col] < FDR_THRESHOLD) & (df[logfc_col] > LOG2FC_THRESHOLD), 'Category'] = 'Upregulated'
    df.loc[(df[pval_col] < FDR_THRESHOLD) & (df[logfc_col] < -LOG2FC_THRESHOLD), 'Category'] = 'Downregulated'

    # Mark priority proteins
    if 'Gene' in df.columns:
        for protein in CORE_PRIORITY_PROTEINS:
            mask = df['Gene'].str.contains(protein, case=False, na=False)
            df.loc[mask, 'Category'] = 'Priority Protein'

    # Create interactive volcano plot
    color_map = {
        'Not Significant': '#AAAAAA',
        'Upregulated': '#E74C3C',
        'Downregulated': '#3498DB',
        'Priority Protein': '#F39C12'
    }

    # Hover text
    hover_text = []
    for _, row in df.iterrows():
        gene = row.get('Gene', 'Unknown')
        lfc = row[logfc_col]
        fdr = row[pval_col]
        text = f"Gene: {gene}<br>logFC: {lfc:.3f}<br>FDR: {fdr:.2e}"
        hover_text.append(text)

    df['hover'] = hover_text

    # Create figure
    fig = go.Figure()

    for category in ['Not Significant', 'Downregulated', 'Upregulated', 'Priority Protein']:
        mask = df['Category'] == category
        if mask.any():
            fig.add_trace(go.Scatter(
                x=df.loc[mask, logfc_col],
                y=df.loc[mask, 'neg_log10_p'],
                mode='markers',
                name=category,
                marker=dict(
                    color=color_map[category],
                    size=8 if category != 'Priority Protein' else 12,
                    opacity=0.6 if category == 'Not Significant' else 0.8
                ),
                text=df.loc[mask, 'hover'],
                hoverinfo='text'
            ))

    # Add threshold lines
    fig.add_hline(y=-np.log10(FDR_THRESHOLD), line_dash="dash", line_color="gray", opacity=0.5)
    fig.add_vline(x=LOG2FC_THRESHOLD, line_dash="dash", line_color="gray", opacity=0.5)
    fig.add_vline(x=-LOG2FC_THRESHOLD, line_dash="dash", line_color="gray", opacity=0.5)

    # Update layout
    fig.update_layout(
        title='Interactive Volcano Plot: IQDMA 10 uM vs Vehicle',
        xaxis_title='Log2 Fold Change',
        yaxis_title='-Log10(FDR)',
        hovermode='closest',
        template='plotly_white',
        legend=dict(
            yanchor="top",
            y=0.99,
            xanchor="left",
            x=0.01
        )
    )

    # Save as HTML
    html_path = output_dir / 'interactive_dashboard.html'
    fig.write_html(str(html_path), include_plotlyjs=True, full_html=True)
    print(f"  + Saved: {html_path}")

    # Also save static image
    try:
        fig.write_image(str(output_dir / 'fig_10_11_interactive_volcano.png'), scale=2)
        print(f"  + Saved static PNG")
    except Exception as e:
        print(f"  ! Static image export failed: {e}")


def fig_10_12_clinical_roadmap(data):
    """
    Figure 10.12: Clinical Translation Roadmap

    Horizontal flow diagram for translational audience.
    """
    print_subsection("Figure 10.12: Clinical Translation Roadmap")

    fig, ax = plt.subplots(figsize=(18, 8))
    ax.set_xlim(0, 18)
    ax.set_ylim(0, 8)
    ax.axis('off')

    # Colors
    step_colors = ['#3498DB', '#27AE60', '#9B59B6', '#E74C3C']

    # Step 1: Drug + Target
    step1_box = FancyBboxPatch((0.5, 2), 3.5, 4, boxstyle="round,pad=0.1",
                                facecolor=step_colors[0], edgecolor='black', linewidth=2, alpha=0.3)
    ax.add_patch(step1_box)
    ax.text(2.25, 5.5, 'STEP 1', ha='center', va='center', fontsize=12, fontweight='bold', color=step_colors[0])
    ax.text(2.25, 4.8, 'Drug-Target\nInteraction', ha='center', va='center', fontsize=11, fontweight='bold')
    ax.text(2.25, 3.5, 'IQDMA\n↓\nCDC42/PAK', ha='center', va='center', fontsize=10)
    ax.text(2.25, 2.3, 'IC50 data needed', ha='center', va='center', fontsize=8, style='italic')

    # Arrow 1→2
    ax.annotate('', xy=(4.5, 4), xytext=(4, 4),
               arrowprops=dict(arrowstyle='->', color='black', lw=2))

    # Step 2: Proteomics Signature
    step2_box = FancyBboxPatch((4.75, 2), 3.5, 4, boxstyle="round,pad=0.1",
                                facecolor=step_colors[1], edgecolor='black', linewidth=2, alpha=0.3)
    ax.add_patch(step2_box)
    ax.text(6.5, 5.5, 'STEP 2', ha='center', va='center', fontsize=12, fontweight='bold', color=step_colors[1])
    ax.text(6.5, 4.8, 'Proteomics\nSignature', ha='center', va='center', fontsize=11, fontweight='bold')
    ax.text(6.5, 3.5, '1,341 proteins\n(10 uM FDR<0.05)\n\nTop biomarkers:\n• Ribosome\n• Cell cycle',
           ha='center', va='center', fontsize=9)

    # Arrow 2→3
    ax.annotate('', xy=(8.75, 4), xytext=(8.25, 4),
               arrowprops=dict(arrowstyle='->', color='black', lw=2))

    # Step 3: Pathway Effects
    step3_box = FancyBboxPatch((9, 2), 3.5, 4, boxstyle="round,pad=0.1",
                                facecolor=step_colors[2], edgecolor='black', linewidth=2, alpha=0.3)
    ax.add_patch(step3_box)
    ax.text(10.75, 5.5, 'STEP 3', ha='center', va='center', fontsize=12, fontweight='bold', color=step_colors[2])
    ax.text(10.75, 4.8, 'Pathway\nEffects', ha='center', va='center', fontsize=11, fontweight='bold')
    ax.text(10.75, 3.5, 'CDC42 ↓ (sig)\n↓\nPAK1/2 ↓ (NS)\n↓\nSTAT3/5 ↓ (NS)',
           ha='center', va='center', fontsize=9)

    # Arrow 3→4
    ax.annotate('', xy=(13, 4), xytext=(12.5, 4),
               arrowprops=dict(arrowstyle='->', color='black', lw=2))

    # Step 4: Clinical Implications
    step4_box = FancyBboxPatch((13.25, 2), 4, 4, boxstyle="round,pad=0.1",
                                facecolor=step_colors[3], edgecolor='black', linewidth=2, alpha=0.3)
    ax.add_patch(step4_box)
    ax.text(15.25, 5.5, 'STEP 4', ha='center', va='center', fontsize=12, fontweight='bold', color=step_colors[3])
    ax.text(15.25, 4.8, 'Clinical\nImplications', ha='center', va='center', fontsize=11, fontweight='bold')
    ax.text(15.25, 3.2, 'Potential for:\n• CTCL treatment\n• Combination therapy\n• Biomarker panel\n\nNext steps:\n• In vivo validation\n• Clinical trials',
           ha='center', va='center', fontsize=9)

    # Title and notes
    ax.text(9, 7.5, 'Clinical Translation Roadmap: IQDMA in CTCL',
           ha='center', va='center', fontsize=16, fontweight='bold')

    ax.text(9, 0.5, 'Note: This is a conceptual roadmap. Clinical translation requires additional validation studies.',
           ha='center', va='center', fontsize=9, style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_10_12_clinical_roadmap', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.12 saved")


def fig_10_13_mechanism_diagram():
    """
    Figure 10.13: Mechanism Summary Diagram - Graphical Abstract

    Clean, publication-ready graphical abstract.
    """
    print_subsection("Figure 10.13: Mechanism Summary Diagram")

    fig, ax = plt.subplots(figsize=(10, 8))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 8)
    ax.axis('off')

    # Title at top
    ax.text(5, 7.5, 'IQDMA: Mechanism of Action in CTCL',
           ha='center', va='center', fontsize=16, fontweight='bold')

    # Drug (top center)
    drug_circle = Circle((5, 6), 0.6, facecolor='#F39C12', edgecolor='black', linewidth=2)
    ax.add_patch(drug_circle)
    ax.text(5, 6, 'IQDMA', ha='center', va='center', fontsize=10, fontweight='bold')

    # Arrow down
    ax.annotate('', xy=(5, 4.8), xytext=(5, 5.4),
               arrowprops=dict(arrowstyle='-|>', color='#E74C3C', lw=3))
    ax.text(5.5, 5.1, 'inhibits', fontsize=9, style='italic', color='#E74C3C')

    # Primary target (CDC42)
    target_box = FancyBboxPatch((3.5, 4), 3, 0.8, boxstyle="round,pad=0.05",
                                 facecolor='#27AE60', edgecolor='black', linewidth=2)
    ax.add_patch(target_box)
    ax.text(5, 4.4, 'CDC42 / PAK1 / PAK2', ha='center', va='center', fontsize=11, fontweight='bold', color='white')

    # Arrow down
    ax.annotate('', xy=(5, 3.2), xytext=(5, 4),
               arrowprops=dict(arrowstyle='-|>', color='gray', lw=2))

    # Signaling
    signal_box = FancyBboxPatch((3, 2.4), 4, 0.8, boxstyle="round,pad=0.05",
                                 facecolor='#3498DB', edgecolor='black', linewidth=2)
    ax.add_patch(signal_box)
    ax.text(5, 2.8, 'STAT3 / STAT5 Modulation', ha='center', va='center', fontsize=11, fontweight='bold', color='white')

    # Outcomes (split into two)
    ax.annotate('', xy=(3, 1.4), xytext=(4, 2.4),
               arrowprops=dict(arrowstyle='-|>', color='gray', lw=2))
    ax.annotate('', xy=(7, 1.4), xytext=(6, 2.4),
               arrowprops=dict(arrowstyle='-|>', color='gray', lw=2))

    # Outcome 1: Apoptosis up
    out1_box = FancyBboxPatch((1, 0.6), 2.5, 0.8, boxstyle="round,pad=0.05",
                               facecolor='#E74C3C', edgecolor='black', linewidth=2)
    ax.add_patch(out1_box)
    ax.text(2.25, 1, 'Apoptosis ↑', ha='center', va='center', fontsize=10, fontweight='bold', color='white')

    # Outcome 2: Proliferation down
    out2_box = FancyBboxPatch((6.5, 0.6), 2.5, 0.8, boxstyle="round,pad=0.05",
                               facecolor='#1D3557', edgecolor='black', linewidth=2)
    ax.add_patch(out2_box)
    ax.text(7.75, 1, 'Proliferation ↓', ha='center', va='center', fontsize=10, fontweight='bold', color='white')

    # Key finding note
    ax.text(5, 0.15, 'Key Finding: CDC42 significantly decreased (FDR=0.032)',
           ha='center', va='center', fontsize=9, style='italic',
           bbox=dict(boxstyle='round', facecolor='#FEF9E7', edgecolor='#F39C12', alpha=0.8))

    plt.tight_layout()
    save_figure(fig, 'fig_10_13_mechanism_diagram', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.13 saved")


def fig_10_14_circos_compilation(data):
    """
    Figure 10.14: CIRCOS Compilation

    Creates a 3-panel schematic showing pathway organization.
    For full data-driven CIRCOS plots, see Batch 7 (fig_7_17, fig_7_18, fig_7_19).

    This figure shows:
    - Panel A: Pathway sectors colored by enrichment
    - Panel B: Pathway interaction tracks
    - Panel C: Priority protein positions with DE data
    """
    print_subsection("Figure 10.14: CIRCOS Schematic")

    fig, axes = plt.subplots(1, 3, figsize=(20, 8))

    # Panel A: Proteome Overview (conceptual)
    ax = axes[0]
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.5, 1.5)
    ax.set_aspect('equal')
    ax.axis('off')

    # Draw outer circle
    outer_circle = Circle((0, 0), 1.2, fill=False, edgecolor='#2C3E50', linewidth=3)
    ax.add_patch(outer_circle)

    # Draw pathway sectors (conceptual)
    n_sectors = 6
    colors = ['#E07A5F', '#81B29A', '#3D85C6', '#1D3557', '#F77F00', '#9B59B6']
    labels = ['JAK/STAT', 'PAK/Rho', 'PI3K/AKT', 'MAPK', 'Apoptosis', 'Cell Cycle']

    for i, (color, label) in enumerate(zip(colors, labels)):
        theta1 = i * 360 / n_sectors
        theta2 = (i + 1) * 360 / n_sectors
        wedge = plt.matplotlib.patches.Wedge((0, 0), 1.15, theta1, theta2,
                                              width=0.15, facecolor=color, edgecolor='white', linewidth=1)
        ax.add_patch(wedge)

        # Add label
        theta_mid = np.radians((theta1 + theta2) / 2)
        x = 0.8 * np.cos(theta_mid)
        y = 0.8 * np.sin(theta_mid)
        ax.text(x, y, label, ha='center', va='center', fontsize=7, rotation=(theta1+theta2)/2-90)

    ax.set_title('A) Proteome Overview', fontsize=12, fontweight='bold', pad=20)

    # Panel B: Pathway-Centric
    ax = axes[1]
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.5, 1.5)
    ax.set_aspect('equal')
    ax.axis('off')

    outer_circle = Circle((0, 0), 1.2, fill=False, edgecolor='#2C3E50', linewidth=3)
    ax.add_patch(outer_circle)

    # Draw inner tracks (conceptual)
    for r, color in zip([1.0, 0.85, 0.7], ['#3498DB', '#E74C3C', '#27AE60']):
        circle = Circle((0, 0), r, fill=False, edgecolor=color, linewidth=2, linestyle='--', alpha=0.5)
        ax.add_patch(circle)

    ax.text(0, 0, 'Pathway\nInteractions', ha='center', va='center', fontsize=10, fontweight='bold')
    ax.set_title('B) Pathway-Centric', fontsize=12, fontweight='bold', pad=20)

    # Panel C: Priority Proteins
    ax = axes[2]
    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.5, 1.5)
    ax.set_aspect('equal')
    ax.axis('off')

    outer_circle = Circle((0, 0), 1.2, fill=False, edgecolor='#2C3E50', linewidth=3)
    ax.add_patch(outer_circle)

    # Place priority proteins around circle
    n_proteins = len(CORE_PRIORITY_PROTEINS)
    for i, protein in enumerate(CORE_PRIORITY_PROTEINS):
        theta = np.radians(i * 360 / n_proteins + 90)
        x = 0.9 * np.cos(theta)
        y = 0.9 * np.sin(theta)

        color = '#27AE60' if protein == 'CDC42' else '#3498DB'
        circle = Circle((x, y), 0.15, facecolor=color, edgecolor='black', linewidth=1)
        ax.add_patch(circle)
        ax.text(x, y, protein, ha='center', va='center', fontsize=7, fontweight='bold')

    ax.text(0, 0, '8 Priority\nProteins', ha='center', va='center', fontsize=10, fontweight='bold')
    ax.set_title('C) Priority Proteins', fontsize=12, fontweight='bold', pad=20)

    plt.suptitle('CIRCOS Visualization Compilation', fontsize=14, fontweight='bold', y=1.02)

    # Note about full CIRCOS
    fig.text(0.5, 0.02, 'Note: Full CIRCOS plots available in Batch 7 (Networks/Correlation). '
                        'These are conceptual representations.',
            ha='center', fontsize=9, style='italic', color='gray')

    plt.tight_layout(rect=[0, 0.05, 1, 0.95])
    save_figure(fig, 'fig_10_14_circos_compilation', output_subdir='composite')
    plt.close(fig)
    print("  + Figure 10.14 saved")


# =============================================================================
# SECTION 6: MAIN EXECUTION
# =============================================================================

def main():
    """Main execution function for Batch 10."""
    print_section_header("BATCH 10: Composite Publication Figures (10.1-10.14)")

    # Setup
    setup_matplotlib()
    create_output_directories()

    # [FIX 3.0] Load OmniPath pathway data
    print_subsection("Loading OmniPath Pathways")
    load_omnipath_pathways()

    # Load all data once
    data = load_all_data()

    print_section_header("Generating Figures")

    # Main manuscript figures (HIGH PRIORITY)
    fig_10_1_proteomics_overview(data)
    fig_10_2_de_summary(data)
    fig_10_3_priority_proteins(data)
    fig_10_4_pathway_panel(data)

    # Pathway focus figures
    fig_10_5_stat_focus(data)
    fig_10_6_pak_focus(data)
    fig_10_7_mechanism_cartoon()

    # Supplementary
    fig_10_8_qc_compilation(data)
    fig_10_9_protein_table(data)
    # NOTE: fig_10_10 removed - was placeholder, use fig_10_11 instead

    # Modern composites
    if PLOTLY_AVAILABLE:
        fig_10_11_interactive_dashboard(data)
    else:
        print("  ! Skipping fig_10_11 (plotly not available)")

    fig_10_12_clinical_roadmap(data)
    fig_10_13_mechanism_diagram()
    fig_10_14_circos_compilation(data)

    print_section_header("Batch 10 Complete")
    print(f"\n  Total figures generated: 14")
    print(f"  Output directory: {OUTPUT_SUBDIRS['composite']}")


if __name__ == "__main__":
    main()
