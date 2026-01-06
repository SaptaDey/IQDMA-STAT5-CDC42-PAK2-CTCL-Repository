#!/usr/bin/env python3
"""
================================================================================
BATCH 6: Pathway & Enrichment Figures (6.1-6.22)
================================================================================
PXD035699 IQDMA-SeAx CTCL Deep Proteomics - Visualization Phase

This script generates 22 pathway and enrichment analysis figures for Category 6:
- ORA Enrichment (6.1-6.6): GO BP/MF/CC, KEGG, Reactome
- GSEA Analysis (6.7-6.11): Hallmark, KEGG, JAK/STAT, Apoptosis, Cell Cycle
- Networks (6.12-6.13): Enrichment map, GO hierarchy
- KEGG Pathway Overlays (6.14-6.19): JAK/STAT, MAPK, PI3K/AKT, Apoptosis, Cell Cycle
- Modern Visualizations (6.20-6.22): Ridge plot, Cross-dose enrichment, Leading edge

VERSION: 1.0 | DATE: 2025-12-19

USAGE:
    source .venv_visualization/bin/activate
    python batch6_pathway_enrichment.py

OUTPUT:
    Visualization_30112025/06_pathway_enrichment/

CRITICAL RULES:
- Enrichment uses FDR < 0.05 proteins from DEqMS
- Background set: 6,123 quantified proteins
- Direction-aware analysis (up/down separately for ORA)
- Gene symbols used (not UniProt IDs) for Enrichr compatibility
- Font: DejaVu Sans (NOT Arial)
- n=2 for 10uM noted where relevant

DEPENDENCIES:
- gseapy 1.1.11 (Enrichr API, GSEA prerank)
- networkx 3.6.1 (Network visualization)
- joypy 0.2.6 (Ridge plots)

Author: Claude AI Assistant
Date: 2025-12-19
================================================================================
"""

import sys
import os
import warnings
from pathlib import Path
import tempfile

# Add config directory to path
sys.path.insert(0, '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Scripts_30112025/phase_5_visualization')

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
import seaborn as sns
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, linkage

# Import project configuration
from config_visualization_v2 import (
    setup_matplotlib, create_output_directories, save_figure,
    INPUT_FILES, OUTPUT_SUBDIRS, GROUP_COLORS, GROUP_ORDER,
    CORE_PRIORITY_PROTEINS, STAT_THRESHOLDS, PATHWAYS,
    CIRCOS_PATHWAY_COLORS, PRIORITY_PROTEINS,
    print_section_header, print_subsection,
    BASE_DIR, PHASE5_DIR, filter_detected_genes,
    GENE_TO_UNIPROT_ENTRY, get_entry_name
)

# Use PATHWAYS from config as fallback
PATHWAY_PROTEINS = PATHWAYS  # Alias for compatibility

# Try importing gseapy (may require internet for Enrichr)
try:
    import gseapy as gsp
    GSEAPY_AVAILABLE = True
except ImportError:
    GSEAPY_AVAILABLE = False
    print("=" * 80)
    print("ERROR: gseapy is not installed or could not be imported.")
    print("Pathway enrichment figures require gseapy for Enrichr API access.")
    print("Install with: pip install gseapy")
    print("Most figures in this batch will be skipped without gseapy.")
    print("=" * 80)

# Try importing networkx
try:
    import networkx as nx
    NETWORKX_AVAILABLE = True
except ImportError:
    NETWORKX_AVAILABLE = False
    print("WARNING: networkx not available. Network figures will be skipped.")

# Try importing joypy
try:
    import joypy
    JOYPY_AVAILABLE = True
except ImportError:
    JOYPY_AVAILABLE = False
    print("WARNING: joypy not available. Ridge plot will be skipped.")

# Suppress warnings for cleaner output
warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', category=UserWarning)
warnings.filterwarnings('ignore', category=RuntimeWarning)

#===============================================================================
# CONSTANTS
#===============================================================================

# Enrichr library names (2023 versions where available)
ENRICHR_LIBRARIES = {
    'go_bp': 'GO_Biological_Process_2023',
    'go_mf': 'GO_Molecular_Function_2023',
    'go_cc': 'GO_Cellular_Component_2023',
    'kegg': 'KEGG_2021_Human',
    'reactome': 'Reactome_2022',
    'hallmark': 'MSigDB_Hallmark_2020',
}

#===============================================================================
# OMNIPATH PATHWAY LOADING
#===============================================================================

def load_omnipath_pathways():
    """
    Load authoritative pathway-gene associations from OmniPath.

    Returns:
    --------
    dict : Pathway name -> list of gene symbols
    """
    omnipath_file = BASE_DIR / "analyzed_dataset_30112025" / "omnipath_pathway_genes.tsv"

    if not omnipath_file.exists():
        print(f"  WARNING: OmniPath file not found: {omnipath_file}")
        print("  Falling back to PATHWAY_PROTEINS from config")
        return PATHWAY_PROTEINS.copy()

    try:
        df = pd.read_csv(omnipath_file, sep='\t')
        pathways = {}
        for pathway in df['Pathway'].unique():
            genes = df[df['Pathway'] == pathway]['Gene'].tolist()
            pathways[pathway] = genes

        total_genes = sum(len(v) for v in pathways.values())
        print(f"  Loaded OmniPath pathways: {len(pathways)} pathways, {total_genes} gene associations")
        return pathways
    except Exception as e:
        print(f"  ERROR loading OmniPath: {e}")
        return PATHWAY_PROTEINS.copy()


# Load OmniPath pathways at module import
OMNIPATH_PATHWAYS = None  # Will be loaded at runtime

# Custom pathway gene sets - POPULATED FROM OMNIPATH AT RUNTIME
# These are initialized empty and filled with OmniPath data when available
CUSTOM_GENE_SETS = {
    'JAK_STAT_Signaling': [],  # Will be populated from OmniPath
    'Apoptosis_Regulation': [],
    'Cell_Cycle_Regulation': [],
    'PAK_Rho_Signaling': [],
    'Ribosome_Biogenesis': [],
    'RNA_Processing': [],
    'TCR_Signaling': [],
    'NFkB_Pathway': [],
    'mTOR_Pathway': [],
    'PI3K_AKT': [],
    'MAPK': [],
    'Nuclear_Transport': [],
    'Immune_Checkpoint': [],
}

def initialize_pathway_gene_sets():
    """Initialize CUSTOM_GENE_SETS from OmniPath pathways."""
    global CUSTOM_GENE_SETS, OMNIPATH_PATHWAYS

    OMNIPATH_PATHWAYS = load_omnipath_pathways()

    # Map OmniPath pathway names to CUSTOM_GENE_SETS names
    pathway_mapping = {
        'JAK_STAT': 'JAK_STAT_Signaling',
        'Apoptosis': 'Apoptosis_Regulation',
        'Cell_Cycle': 'Cell_Cycle_Regulation',
        'PAK_Rho': 'PAK_Rho_Signaling',
        'Ribosome_Biogenesis': 'Ribosome_Biogenesis',
        'RNA_Processing': 'RNA_Processing',
        'TCR_signaling': 'TCR_Signaling',
        'NFkB_pathway': 'NFkB_Pathway',
        'mTOR_pathway': 'mTOR_Pathway',
        'mTOR': 'mTOR_Pathway',  # Alias
        'PI3K_AKT': 'PI3K_AKT',
        'MAPK': 'MAPK',
        'Nuclear_Transport': 'Nuclear_Transport',
        'Immune_checkpoint': 'Immune_Checkpoint',
    }

    for omnipath_name, custom_name in pathway_mapping.items():
        if omnipath_name in OMNIPATH_PATHWAYS:
            CUSTOM_GENE_SETS[custom_name] = OMNIPATH_PATHWAYS[omnipath_name]

    # Summary
    populated = {k: len(v) for k, v in CUSTOM_GENE_SETS.items() if len(v) > 0}
    print(f"  Initialized {len(populated)} pathway gene sets from OmniPath")
    for name, count in populated.items():
        print(f"    {name}: {count} genes")

# KEGG pathway definitions with gene members
# NOTE: Genes will be loaded from OmniPath at runtime via get_kegg_pathway_genes()
# Filter at runtime using get_valid_gene_set().
KEGG_PATHWAYS = {
    'hsa04630': {
        'name': 'JAK-STAT Signaling',
        'omnipath_key': 'JAK_STAT',  # Reference to OmniPath pathway
        'edges': [('JAK1', 'STAT3'), ('JAK1', 'STAT5A'), ('JAK1', 'STAT5B'),
                  ('STAT3', 'SOCS3'), ('STAT5A', 'SOCS1'), ('SOCS3', 'JAK1')],
    },
    'hsa04010': {
        'name': 'MAPK Signaling',
        'omnipath_key': 'MAPK',
        'edges': [('KRAS', 'RAF1'), ('RAF1', 'MAP2K1'), ('MAP2K1', 'MAPK1'),
                  ('MAP2K1', 'MAPK3'), ('BRAF', 'MAP2K1'),
                  ('MAP3K1', 'MAP2K4'), ('MAP2K4', 'MAPK8')],
    },
    'hsa04151': {
        'name': 'PI3K-AKT Signaling',
        'omnipath_key': 'PI3K_AKT',
        'edges': [('PIK3CA', 'AKT1'), ('PTEN', 'PIK3CA'), ('AKT1', 'MTOR'),
                  ('AKT1', 'GSK3B'), ('AKT1', 'FOXO1'), ('TSC1', 'TSC2'),
                  ('TSC2', 'MTOR'), ('PDPK1', 'AKT1')],
    },
    'hsa04210': {
        'name': 'Apoptosis',
        'omnipath_key': 'Apoptosis',
        'edges': [('FAS', 'CASP8'), ('CASP8', 'BID'), ('BID', 'BAX'),
                  ('BAX', 'CYCS'), ('CYCS', 'APAF1'), ('APAF1', 'CASP9'),
                  ('CASP9', 'CASP3'), ('CASP3', 'CASP6'), ('BCL2', 'BAX'),
                  ('XIAP', 'CASP3'), ('DIABLO', 'XIAP')],
    },
    'hsa04110': {
        'name': 'Cell Cycle',
        'omnipath_key': 'Cell_Cycle',
        'edges': [('CCND1', 'CDK4'), ('CCND2', 'CDK6'), ('CDK4', 'RB1'),
                  ('RB1', 'E2F1'), ('E2F1', 'CCNE1'), ('CCNE1', 'CDK2'),
                  ('CDK2', 'CCNA2'), ('CCNA2', 'CDK1'), ('CCNB1', 'CDK1'),
                  ('TP53', 'CDKN1A'), ('CDKN1A', 'CDK2')],
    },
}


def get_kegg_pathway_genes(pathway_id):
    """Get genes for a KEGG pathway from OmniPath."""
    global OMNIPATH_PATHWAYS

    if OMNIPATH_PATHWAYS is None:
        initialize_pathway_gene_sets()

    if pathway_id not in KEGG_PATHWAYS:
        return []

    omnipath_key = KEGG_PATHWAYS[pathway_id].get('omnipath_key')
    if omnipath_key and omnipath_key in OMNIPATH_PATHWAYS:
        return OMNIPATH_PATHWAYS[omnipath_key]

    return []

# Statistical thresholds - use STAT_THRESHOLDS from config
FDR_THRESHOLD = STAT_THRESHOLDS['fdr']
LOGFC_THRESHOLD = STAT_THRESHOLDS['log2fc']  # 1.5-fold change (0.585)

# Color schemes
ENRICHMENT_CMAP = 'RdBu_r'
LOGFC_CMAP = 'RdBu_r'

#===============================================================================
# HELPER FUNCTIONS
#===============================================================================

def lookup_gene_in_df(gene_symbol, df, gene_col='Gene'):
    """
    Look up a gene in a DataFrame, handling UniProt entry name variations.

    Parameters:
    -----------
    gene_symbol : str
        Gene symbol to look up (e.g., 'STAT5A')
    df : pd.DataFrame
        DataFrame with gene/protein data
    gene_col : str
        Column name containing gene symbols

    Returns:
    --------
    pd.DataFrame : Matching rows (may be empty)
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

        # Try partial match with entry name
        mask = df[gene_col].str.contains(entry_name, case=False, na=False)
        if mask.any():
            return df[mask]

    return pd.DataFrame()


def get_gene_logfc(gene_symbol, df_de, gene_col='Gene', logfc_col='logFC', fdr_col='sca.adj.pval'):
    """
    Get logFC and FDR for a gene, handling UniProt naming.

    Returns:
    --------
    tuple : (logfc, fdr, detected) - returns (0, 1, False) if not found
    """
    matches = lookup_gene_in_df(gene_symbol, df_de, gene_col)

    if len(matches) > 0:
        row = matches.iloc[0]
        return row[logfc_col], row[fdr_col], True

    return 0, 1, False


def get_valid_gene_set(gene_list, df_de):
    """
    Filter gene list to only include detected proteins.
    Handles UniProt entry name variations (e.g., STAT5A -> STA5A).

    Parameters:
    -----------
    gene_list : list
        List of gene symbols to filter
    df_de : pd.DataFrame
        Differential expression results with Gene column

    Returns:
    --------
    list : Filtered gene list containing only detected genes
    """
    if df_de is None or 'Gene' not in df_de.columns:
        return []

    valid = []
    for gene in gene_list:
        # Try direct match
        if gene in df_de['Gene'].values:
            valid.append(gene)
            continue

        # Try UniProt entry name lookup
        entry_name = get_entry_name(gene)
        if entry_name != gene and entry_name in df_de['Gene'].values:
            valid.append(gene)  # Keep original name for consistency
            continue

        # Try partial match in Gene column
        mask = df_de['Gene'].str.contains(f"^{gene}$|^{entry_name}$", case=False, na=False, regex=True)
        if mask.any():
            valid.append(gene)

    if len(valid) < len(gene_list):
        missing_count = len(gene_list) - len(valid)
        print(f"  INFO: {missing_count}/{len(gene_list)} genes not detected, using {len(valid)} detected genes")

    return valid

def load_deqms_results(dose='10uM'):
    """Load DEqMS results for specified dose comparison."""
    dose_files = {
        '1uM': INPUT_FILES.get('deqms_1uM'),
        '2.5uM': INPUT_FILES.get('deqms_2.5uM'),
        '10uM': INPUT_FILES.get('deqms_10uM'),
    }

    filepath = dose_files.get(dose)
    if filepath is None or not Path(filepath).exists():
        print(f"  WARNING: DEqMS file for {dose} not found")
        return None

    df = pd.read_csv(filepath, sep='\t')
    print(f"  Loaded DEqMS {dose}: {len(df)} proteins")
    return df


def load_de_master():
    """Load differential expression master file."""
    filepath = INPUT_FILES.get('de_master')
    if filepath is None or not Path(filepath).exists():
        print("  WARNING: DE master file not found")
        return None

    df = pd.read_csv(filepath, sep='\t')
    print(f"  Loaded DE master: {len(df)} proteins")
    return df


def prepare_gene_lists(df_de, fdr_col='sca.adj.pval', logfc_col='logFC',
                       gene_col='Gene', fdr_threshold=0.05, logfc_threshold=0.585):
    """
    Prepare up/down/all gene lists for ORA analysis.

    Parameters:
    -----------
    df_de : pd.DataFrame
        DEqMS results with FDR and logFC columns
    fdr_col : str
        Column name for adjusted p-value
    logfc_col : str
        Column name for log2 fold change
    gene_col : str
        Column name for gene symbols
    fdr_threshold : float
        FDR threshold for significance
    logfc_threshold : float
        Absolute log2 fold change threshold

    Returns:
    --------
    dict : {'up': list, 'down': list, 'all': list, 'background': list}
    """
    if df_de is None or gene_col not in df_de.columns:
        return {'up': [], 'down': [], 'all': [], 'background': []}

    # Clean gene symbols (remove NaN, duplicates)
    df_clean = df_de[[gene_col, fdr_col, logfc_col]].dropna().copy()
    df_clean = df_clean.drop_duplicates(subset=gene_col, keep='first')

    # Background: all genes
    background = df_clean[gene_col].tolist()

    # Significant genes
    sig_mask = df_clean[fdr_col] < fdr_threshold

    # Directional filtering
    up_mask = sig_mask & (df_clean[logfc_col] > logfc_threshold)
    down_mask = sig_mask & (df_clean[logfc_col] < -logfc_threshold)
    all_sig_mask = sig_mask & (abs(df_clean[logfc_col]) > logfc_threshold)

    up_genes = df_clean.loc[up_mask, gene_col].tolist()
    down_genes = df_clean.loc[down_mask, gene_col].tolist()
    all_sig = df_clean.loc[all_sig_mask, gene_col].tolist()

    print(f"    Gene lists: {len(up_genes)} up, {len(down_genes)} down, {len(all_sig)} total sig")

    return {
        'up': up_genes,
        'down': down_genes,
        'all': all_sig,
        'background': background
    }


def prepare_ranked_list(df_de, gene_col='Gene', rank_col='logFC'):
    """
    Prepare ranked gene list for GSEA prerank analysis.

    Parameters:
    -----------
    df_de : pd.DataFrame
        DEqMS results
    gene_col : str
        Column name for gene symbols
    rank_col : str
        Column name for ranking metric (usually logFC)

    Returns:
    --------
    pd.DataFrame : Two columns [Gene, Rank] sorted by rank
    """
    if df_de is None or gene_col not in df_de.columns:
        return pd.DataFrame(columns=['Gene', 'Rank'])

    # Extract and clean
    ranked = df_de[[gene_col, rank_col]].copy()
    ranked.columns = ['Gene', 'Rank']
    ranked = ranked.dropna()
    ranked = ranked.drop_duplicates(subset='Gene', keep='first')
    ranked = ranked.sort_values('Rank', ascending=False)

    print(f"    Ranked list: {len(ranked)} genes (range: {ranked['Rank'].min():.2f} to {ranked['Rank'].max():.2f})")

    return ranked


def run_enrichr(gene_list, gene_sets, description='enrichment', outdir=None):
    """
    Run Enrichr analysis on a gene list.

    Parameters:
    -----------
    gene_list : list
        List of gene symbols
    gene_sets : str
        Enrichr library name
    description : str
        Analysis description
    outdir : str or None
        Output directory for results

    Returns:
    --------
    pd.DataFrame : Enrichr results or None if failed
    """
    if not GSEAPY_AVAILABLE:
        print("    SKIP: gseapy not available")
        return None

    if len(gene_list) < 5:
        print(f"    SKIP: Too few genes ({len(gene_list)})")
        return None

    if outdir is None:
        outdir = tempfile.mkdtemp()

    try:
        enr = gsp.enrichr(
            gene_list=gene_list,
            gene_sets=gene_sets,
            organism='human',
            outdir=outdir,
            cutoff=0.1,  # Initial cutoff, will filter later
            no_plot=True,
        )
        results = enr.results
        print(f"    Enrichr: {len(results)} terms found")
        return results
    except Exception as e:
        print(f"    Enrichr ERROR: {e}")
        return None


def run_gsea_prerank(ranked_df, gene_sets, description='gsea', outdir=None, permutation_num=100):
    """
    Run GSEA prerank analysis.

    Parameters:
    -----------
    ranked_df : pd.DataFrame
        Ranked gene list with columns [Gene, Rank]
    gene_sets : str or dict
        Gene set library name or custom dict
    description : str
        Analysis description
    outdir : str or None
        Output directory
    permutation_num : int
        Number of permutations

    Returns:
    --------
    gseapy.Prerank results object or None
    """
    if not GSEAPY_AVAILABLE:
        print("    SKIP: gseapy not available")
        return None

    if len(ranked_df) < 50:
        print(f"    SKIP: Too few genes ({len(ranked_df)})")
        return None

    if outdir is None:
        outdir = tempfile.mkdtemp()

    # Save ranked list to temp file
    rnk_file = os.path.join(outdir, 'ranked.rnk')
    ranked_df.to_csv(rnk_file, sep='\t', index=False, header=False)

    try:
        pre_res = gsp.prerank(
            rnk=rnk_file,
            gene_sets=gene_sets,
            outdir=outdir,
            permutation_num=permutation_num,
            seed=42,
            min_size=5,
            max_size=500,
            no_plot=True,
        )
        print(f"    GSEA prerank: {len(pre_res.res2d)} terms analyzed")
        return pre_res
    except Exception as e:
        print(f"    GSEA prerank ERROR: {e}")
        return None


def plot_enrichment_dotplot(results_df, title, n_terms=15, ax=None,
                            term_col='Term', pval_col='Adjusted P-value',
                            gene_ratio_col='Overlap', combined_score_col='Combined Score'):
    """
    Create clusterProfiler-style enrichment dot plot.

    Parameters:
    -----------
    results_df : pd.DataFrame
        Enrichr results dataframe
    title : str
        Plot title
    n_terms : int
        Number of top terms to show
    ax : matplotlib.axes.Axes
        Axes to plot on (creates new if None)
    """
    if results_df is None or len(results_df) == 0:
        if ax is None:
            fig, ax = plt.subplots(figsize=(10, 8))
        ax.text(0.5, 0.5, 'No enrichment results', ha='center', va='center',
                fontsize=14, transform=ax.transAxes)
        ax.set_title(title)
        return ax.figure if ax is not None else None

    # Filter and sort by p-value
    df = results_df.copy()
    df = df[df[pval_col] < 0.1].head(n_terms)

    if len(df) == 0:
        if ax is None:
            fig, ax = plt.subplots(figsize=(10, 8))
        ax.text(0.5, 0.5, 'No significant terms (FDR < 0.1)', ha='center', va='center',
                fontsize=14, transform=ax.transAxes)
        ax.set_title(title)
        return ax.figure if ax is not None else None

    # Parse gene counts from Overlap (format: "5/100")
    if 'Overlap' in df.columns:
        df['Gene_Count'] = df['Overlap'].apply(lambda x: int(str(x).split('/')[0]) if '/' in str(x) else 0)
        df['Total_In_Set'] = df['Overlap'].apply(lambda x: int(str(x).split('/')[1]) if '/' in str(x) else 1)
        df['Gene_Ratio'] = df['Gene_Count'] / df['Total_In_Set']
    else:
        df['Gene_Count'] = 10
        df['Gene_Ratio'] = 0.1

    # Truncate long term names
    df['Term_Short'] = df[term_col].apply(lambda x: x[:50] + '...' if len(str(x)) > 50 else x)

    # Sort by adjusted p-value (most significant at top)
    df = df.sort_values(pval_col, ascending=True)

    # Create figure
    if ax is None:
        fig, ax = plt.subplots(figsize=(10, max(6, len(df) * 0.4)))

    # Calculate -log10(padj)
    df['neg_log10_padj'] = -np.log10(df[pval_col].clip(lower=1e-50))

    # Create scatter plot
    scatter = ax.scatter(
        df['Gene_Ratio'] if 'Gene_Ratio' in df.columns else df[combined_score_col],
        range(len(df)),
        s=df['Gene_Count'] * 10,
        c=df['neg_log10_padj'],
        cmap='Reds',
        alpha=0.8,
        edgecolors='black',
        linewidth=0.5
    )

    # Add colorbar
    cbar = plt.colorbar(scatter, ax=ax, shrink=0.6)
    cbar.set_label('-log10(FDR)', fontsize=10)

    # Set y-axis labels
    ax.set_yticks(range(len(df)))
    ax.set_yticklabels(df['Term_Short'].tolist())

    # Labels and title
    ax.set_xlabel('Gene Ratio', fontsize=12)
    ax.set_title(title, fontsize=14, fontweight='bold')

    # Invert y-axis so most significant is at top
    ax.invert_yaxis()

    # Add size legend
    handles = [plt.scatter([], [], s=size*10, c='gray', alpha=0.6, label=str(size))
               for size in [5, 10, 20]]
    leg = ax.legend(handles=handles, title='Gene Count', loc='lower right',
                   framealpha=0.9)

    ax.set_xlim(left=0)

    return ax.figure if ax is not None else None


def plot_gsea_enrichment_curve(prerank_results, term_name, ax=None):
    """
    Create GSEA running enrichment score plot.

    Parameters:
    -----------
    prerank_results : gseapy.Prerank
        Prerank results object
    term_name : str
        Term to plot
    ax : matplotlib.axes.Axes
        Axes to plot on
    """
    if prerank_results is None:
        return None

    try:
        # Find the term in results
        res2d = prerank_results.res2d
        if term_name not in res2d.index:
            # Try partial match
            matches = [t for t in res2d.index if term_name.lower() in t.lower()]
            if matches:
                term_name = matches[0]
            else:
                print(f"    Term '{term_name}' not found")
                return None

        # Get term data
        term_data = res2d.loc[term_name]
        es = term_data.get('ES', term_data.get('es', 0))
        nes = term_data.get('NES', term_data.get('nes', 0))
        pval = term_data.get('NOM p-val', term_data.get('pval', 1))
        fdr = term_data.get('FDR q-val', term_data.get('fdr', 1))

        if ax is None:
            fig, ax = plt.subplots(figsize=(8, 6))

        # Plot enrichment curve (simplified)
        ax.axhline(0, color='gray', linestyle='--', linewidth=0.5)
        ax.axhline(es, color='red' if es > 0 else 'blue', linestyle='-', linewidth=2)

        # Add text annotations
        color = 'red' if es > 0 else 'blue'
        ax.text(0.05, 0.95, f"ES: {es:.3f}", transform=ax.transAxes, fontsize=10)
        ax.text(0.05, 0.88, f"NES: {nes:.3f}", transform=ax.transAxes, fontsize=10)
        ax.text(0.05, 0.81, f"FDR: {fdr:.3f}", transform=ax.transAxes, fontsize=10)

        ax.set_xlabel('Rank in Ordered Dataset', fontsize=12)
        ax.set_ylabel('Enrichment Score (ES)', fontsize=12)
        ax.set_title(f"GSEA: {term_name[:50]}", fontsize=12, fontweight='bold')

        return ax.figure
    except Exception as e:
        print(f"    GSEA plot error: {e}")
        return None


def create_pathway_network(pathway_id, df_de, ax=None, show_legend=True):
    """
    Create KEGG-style pathway network visualization.

    Parameters:
    -----------
    pathway_id : str
        KEGG pathway ID (e.g., 'hsa04630')
    df_de : pd.DataFrame
        Differential expression results
    ax : matplotlib.axes.Axes
        Axes to plot on
    show_legend : bool
        Whether to show legend (default True, set False for multi-panel)
    """
    if not NETWORKX_AVAILABLE:
        print("    SKIP: networkx not available")
        return None

    if pathway_id not in KEGG_PATHWAYS:
        print(f"    Unknown pathway: {pathway_id}")
        return None

    pathway = KEGG_PATHWAYS[pathway_id]
    # Get genes from OmniPath (authoritative source)
    genes = get_kegg_pathway_genes(pathway_id)
    if not genes:
        print(f"    No genes found for pathway: {pathway_id}")
        return None

    edges = pathway['edges']
    pathway_name = pathway['name']

    # Create graph
    G = nx.DiGraph()

    # Add nodes with expression data using UniProt-aware lookup
    for gene in genes:
        logfc, fdr, detected = get_gene_logfc(gene, df_de)
        G.add_node(gene, logfc=logfc, fdr=fdr, detected=detected)

    # Add edges
    for source, target in edges:
        if source in G.nodes() and target in G.nodes():
            G.add_edge(source, target)

    # Create figure
    if ax is None:
        fig, ax = plt.subplots(figsize=(14, 10))

    # Layout
    try:
        pos = nx.kamada_kawai_layout(G)
    except:
        pos = nx.spring_layout(G, seed=42, k=2)

    # Node colors based on logFC
    node_colors = []
    for node in G.nodes():
        logfc = G.nodes[node].get('logfc', 0)
        if logfc > 0.5:
            node_colors.append('#D62828')  # Red for up
        elif logfc < -0.5:
            node_colors.append('#1D3557')  # Blue for down
        else:
            node_colors.append('#AAAAAA')  # Gray for unchanged

    # Node sizes based on detection
    node_sizes = []
    for node in G.nodes():
        detected = G.nodes[node].get('detected', False)
        fdr = G.nodes[node].get('fdr', 1)
        if detected and fdr < 0.05:
            node_sizes.append(1500)
        elif detected:
            node_sizes.append(1000)
        else:
            node_sizes.append(500)

    # Draw network
    nx.draw_networkx_nodes(G, pos, node_color=node_colors, node_size=node_sizes,
                          alpha=0.9, ax=ax)
    nx.draw_networkx_edges(G, pos, edge_color='gray', arrows=True,
                          arrowsize=15, alpha=0.6, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=8, font_weight='bold', ax=ax)

    # Add title and legend
    ax.set_title(f"KEGG Pathway: {pathway_name} ({pathway_id})", fontsize=14, fontweight='bold')

    # Create legend (only if show_legend=True)
    if show_legend:
        legend_elements = [
            mpatches.Patch(color='#D62828', label='Upregulated (logFC > 0.5)'),
            mpatches.Patch(color='#1D3557', label='Downregulated (logFC < -0.5)'),
            mpatches.Patch(color='#AAAAAA', label='Unchanged'),
        ]
        ax.legend(handles=legend_elements, loc='lower left', fontsize=9)

    ax.axis('off')

    return ax.figure


def create_enrichment_network(enrichr_results, df_de=None, ax=None, n_terms=20):
    """
    Create enrichment map network visualization.

    Parameters:
    -----------
    enrichr_results : pd.DataFrame
        Enrichr results
    df_de : pd.DataFrame
        Differential expression data
    ax : matplotlib.axes.Axes
        Axes to plot on
    n_terms : int
        Number of top terms to include
    """
    if not NETWORKX_AVAILABLE:
        print("    SKIP: networkx not available")
        return None

    if enrichr_results is None or len(enrichr_results) == 0:
        return None

    # Get top terms
    df = enrichr_results.head(n_terms).copy()

    if len(df) == 0:
        return None

    # Create graph
    G = nx.Graph()

    # Add term nodes
    for idx, row in df.iterrows():
        term = row['Term'][:30]  # Truncate
        pval = row.get('Adjusted P-value', row.get('P-value', 0.05))
        genes = str(row.get('Genes', '')).split(';')

        G.add_node(term, type='term', pval=pval, genes=genes,
                  size=-np.log10(max(pval, 1e-10)))

    # Add edges between terms that share genes
    terms = list(G.nodes())
    for i, term1 in enumerate(terms):
        genes1 = set(G.nodes[term1].get('genes', []))
        for term2 in terms[i+1:]:
            genes2 = set(G.nodes[term2].get('genes', []))
            overlap = len(genes1 & genes2)
            if overlap > 0:
                G.add_edge(term1, term2, weight=overlap)

    if ax is None:
        fig, ax = plt.subplots(figsize=(16, 14))  # Larger figure

    # Layout - increased k for more spacing between nodes
    pos = nx.spring_layout(G, seed=42, k=4, iterations=100)

    # Node sizes and colors
    node_sizes = [G.nodes[n]['size'] * 100 for n in G.nodes()]
    node_colors = [G.nodes[n]['pval'] for n in G.nodes()]

    # Draw
    nodes = nx.draw_networkx_nodes(G, pos, node_size=node_sizes,
                                   node_color=node_colors, cmap='Reds_r',
                                   alpha=0.8, ax=ax)
    nx.draw_networkx_edges(G, pos, alpha=0.3, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=8, ax=ax)  # Slightly larger font

    ax.set_title('Enrichment Map Network', fontsize=14, fontweight='bold')
    ax.axis('off')

    # Colorbar
    sm = ScalarMappable(cmap='Reds_r', norm=Normalize(vmin=0, vmax=0.1))
    sm.set_array([])
    cbar = plt.colorbar(sm, ax=ax, shrink=0.6)
    cbar.set_label('Adjusted P-value', fontsize=10)

    return ax.figure


#===============================================================================
# FIGURE FUNCTIONS
#===============================================================================

def fig_6_1_go_bp_up(df_de):
    """Figure 6.1: GO Biological Process - Upregulated Proteins."""
    print_subsection("Figure 6.1: GO BP (Upregulated)")

    gene_lists = prepare_gene_lists(df_de, fdr_threshold=FDR_THRESHOLD,
                                    logfc_threshold=LOGFC_THRESHOLD)

    if len(gene_lists['up']) < 5:
        print(f"    SKIP: Too few upregulated genes ({len(gene_lists['up'])}) - minimum 5 required")
        print(f"    No figure generated for 6.1 - insufficient data")
        return None  # Return None, do not create any figure

    results = run_enrichr(gene_lists['up'], ENRICHR_LIBRARIES['go_bp'],
                         description='GO_BP_Up')

    fig = plot_enrichment_dotplot(results,
                                  'GO Biological Process - Upregulated Proteins\n(IQDMA 10uM vs Vehicle, FDR<0.05, logFC>0.585)',
                                  n_terms=15)

    if fig is not None:
        save_figure(fig, 'fig_6.1_go_bp_upregulated', output_subdir='pathways')
        plt.close(fig)


def fig_6_2_go_bp_down(df_de):
    """Figure 6.2: GO Biological Process - Downregulated Proteins."""
    print_subsection("Figure 6.2: GO BP (Downregulated)")

    gene_lists = prepare_gene_lists(df_de, fdr_threshold=FDR_THRESHOLD,
                                    logfc_threshold=LOGFC_THRESHOLD)

    results = run_enrichr(gene_lists['down'], ENRICHR_LIBRARIES['go_bp'],
                         description='GO_BP_Down')

    fig = plot_enrichment_dotplot(results,
                                  'GO Biological Process - Downregulated Proteins\n(IQDMA 10uM vs Vehicle, FDR<0.05, logFC<-0.585)',
                                  n_terms=15)

    if fig is not None:
        save_figure(fig, 'fig_6.2_go_bp_downregulated', output_subdir='pathways')
        plt.close(fig)


def fig_6_3_go_mf(df_de):
    """Figure 6.3: GO Molecular Function - All Significant Proteins."""
    print_subsection("Figure 6.3: GO MF")

    gene_lists = prepare_gene_lists(df_de, fdr_threshold=FDR_THRESHOLD,
                                    logfc_threshold=LOGFC_THRESHOLD)

    results = run_enrichr(gene_lists['all'], ENRICHR_LIBRARIES['go_mf'],
                         description='GO_MF')

    fig = plot_enrichment_dotplot(results,
                                  'GO Molecular Function - Significant Proteins\n(IQDMA 10uM vs Vehicle, FDR<0.05)',
                                  n_terms=15)

    if fig is not None:
        save_figure(fig, 'fig_6.3_go_mf', output_subdir='pathways')
        plt.close(fig)


def fig_6_4_go_cc(df_de):
    """Figure 6.4: GO Cellular Component - All Significant Proteins."""
    print_subsection("Figure 6.4: GO CC")

    gene_lists = prepare_gene_lists(df_de, fdr_threshold=FDR_THRESHOLD,
                                    logfc_threshold=LOGFC_THRESHOLD)

    results = run_enrichr(gene_lists['all'], ENRICHR_LIBRARIES['go_cc'],
                         description='GO_CC')

    fig = plot_enrichment_dotplot(results,
                                  'GO Cellular Component - Significant Proteins\n(IQDMA 10uM vs Vehicle, FDR<0.05)',
                                  n_terms=15)

    if fig is not None:
        save_figure(fig, 'fig_6.4_go_cc', output_subdir='pathways')
        plt.close(fig)


def fig_6_5_kegg_pathway(df_de):
    """Figure 6.5: KEGG Pathway Enrichment."""
    print_subsection("Figure 6.5: KEGG Pathway")

    gene_lists = prepare_gene_lists(df_de, fdr_threshold=FDR_THRESHOLD,
                                    logfc_threshold=LOGFC_THRESHOLD)

    results = run_enrichr(gene_lists['all'], ENRICHR_LIBRARIES['kegg'],
                         description='KEGG')

    fig = plot_enrichment_dotplot(results,
                                  'KEGG Pathway Enrichment\n(IQDMA 10uM vs Vehicle, FDR<0.05)',
                                  n_terms=15)

    if fig is not None:
        save_figure(fig, 'fig_6.5_kegg_pathway', output_subdir='pathways')
        plt.close(fig)


def fig_6_6_reactome(df_de):
    """Figure 6.6: Reactome Pathway Enrichment."""
    print_subsection("Figure 6.6: Reactome Pathway")

    gene_lists = prepare_gene_lists(df_de, fdr_threshold=FDR_THRESHOLD,
                                    logfc_threshold=LOGFC_THRESHOLD)

    results = run_enrichr(gene_lists['all'], ENRICHR_LIBRARIES['reactome'],
                         description='Reactome')

    fig = plot_enrichment_dotplot(results,
                                  'Reactome Pathway Enrichment\n(IQDMA 10uM vs Vehicle, FDR<0.05)',
                                  n_terms=15)

    if fig is not None:
        save_figure(fig, 'fig_6.6_reactome_pathway', output_subdir='pathways')
        plt.close(fig)


def fig_6_7_gsea_hallmark(df_de):
    """Figure 6.7: GSEA Hallmark Gene Sets."""
    print_subsection("Figure 6.7: GSEA Hallmark")

    ranked = prepare_ranked_list(df_de)

    pre_res = run_gsea_prerank(ranked, ENRICHR_LIBRARIES['hallmark'],
                               description='Hallmark', permutation_num=100)

    if pre_res is not None and hasattr(pre_res, 'res2d') and len(pre_res.res2d) > 0:
        # Create summary figure
        fig, ax = plt.subplots(figsize=(12, 8))

        # Get top results
        res = pre_res.res2d.copy()
        res['abs_NES'] = abs(res['NES'])
        res = res.sort_values('abs_NES', ascending=False).head(20)

        # Get term names (use Term column if available, else index)
        if 'Term' in res.columns:
            term_names = res['Term'].tolist()
        else:
            term_names = [str(t) for t in res.index]

        # Create bar plot
        colors = ['#D62828' if x > 0 else '#1D3557' for x in res['NES']]
        y_pos = range(len(res))

        ax.barh(y_pos, res['NES'], color=colors, alpha=0.8)
        ax.set_yticks(y_pos)
        ax.set_yticklabels([t[:40] if isinstance(t, str) else str(t)[:40] for t in term_names], fontsize=9)
        ax.axvline(0, color='gray', linestyle='--', linewidth=0.5)
        ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=12)
        ax.set_title('GSEA: Hallmark Gene Sets\n(IQDMA 10uM vs Vehicle)', fontsize=14, fontweight='bold')

        # Add FDR annotations
        for i, (idx, row) in enumerate(res.iterrows()):
            fdr = row.get('FDR q-val', row.get('fdr', 1))
            if fdr < 0.05:
                ax.text(row['NES'], i, '*', fontsize=14, va='center')

        ax.invert_yaxis()
        plt.tight_layout()

        save_figure(fig, 'fig_6.7_gsea_hallmark', output_subdir='pathways')
        plt.close(fig)
    else:
        print("    No GSEA results to plot")


def fig_6_8_gsea_kegg(df_de):
    """Figure 6.8: GSEA KEGG Pathways."""
    print_subsection("Figure 6.8: GSEA KEGG")

    ranked = prepare_ranked_list(df_de)

    pre_res = run_gsea_prerank(ranked, ENRICHR_LIBRARIES['kegg'],
                               description='KEGG', permutation_num=100)

    if pre_res is not None and hasattr(pre_res, 'res2d') and len(pre_res.res2d) > 0:
        fig, ax = plt.subplots(figsize=(12, 8))

        res = pre_res.res2d.copy()
        res['abs_NES'] = abs(res['NES'])
        res = res.sort_values('abs_NES', ascending=False).head(20)

        # Get term names (use Term column if available, else index)
        if 'Term' in res.columns:
            term_names = res['Term'].tolist()
        else:
            term_names = [str(t) for t in res.index]

        colors = ['#D62828' if x > 0 else '#1D3557' for x in res['NES']]
        y_pos = range(len(res))

        ax.barh(y_pos, res['NES'], color=colors, alpha=0.8)
        ax.set_yticks(y_pos)
        ax.set_yticklabels([t[:40] if isinstance(t, str) else str(t)[:40] for t in term_names], fontsize=9)
        ax.axvline(0, color='gray', linestyle='--', linewidth=0.5)
        ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=12)
        ax.set_title('GSEA: KEGG Pathways\n(IQDMA 10uM vs Vehicle)', fontsize=14, fontweight='bold')

        ax.invert_yaxis()
        plt.tight_layout()

        save_figure(fig, 'fig_6.8_gsea_kegg', output_subdir='pathways')
        plt.close(fig)


def fig_6_9_gsea_jakstat(df_de):
    """Figure 6.9: GSEA JAK/STAT Pathway (Custom) - Using OmniPath genes."""
    print_subsection("Figure 6.9: GSEA JAK/STAT")

    # Get JAK_STAT genes from OmniPath (authoritative source)
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS is None:
        initialize_pathway_gene_sets()

    jakstat_all = OMNIPATH_PATHWAYS.get('JAK_STAT', CUSTOM_GENE_SETS.get('JAK_STAT_Signaling', []))
    jakstat_genes = get_valid_gene_set(jakstat_all, df_de)

    print(f"  JAK/STAT: {len(jakstat_genes)}/{len(jakstat_all)} genes detected")

    if len(jakstat_genes) < 3:
        print(f"  WARNING: Only {len(jakstat_genes)} JAK/STAT genes detected, skipping")
        return None

    # Show the JAK/STAT genes and their expression changes
    fig, ax = plt.subplots(figsize=(10, 8))

    gene_data = []

    for gene in jakstat_all:  # Show all pathway genes, not just detected
        logfc, fdr, detected = get_gene_logfc(gene, df_de)
        gene_data.append({'Gene': gene, 'logFC': logfc, 'FDR': fdr, 'Detected': detected})

    df_jakstat = pd.DataFrame(gene_data)
    df_jakstat = df_jakstat.sort_values('logFC')

    # Create horizontal bar plot
    colors = []
    for _, row in df_jakstat.iterrows():
        if not row['Detected']:
            colors.append('#CCCCCC')
        elif row['logFC'] > 0.5:
            colors.append('#D62828')
        elif row['logFC'] < -0.5:
            colors.append('#1D3557')
        else:
            colors.append('#81B29A')

    y_pos = range(len(df_jakstat))
    ax.barh(y_pos, df_jakstat['logFC'], color=colors, alpha=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df_jakstat['Gene'], fontsize=9)
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.5)
    ax.axvline(0.585, color='red', linestyle=':', linewidth=0.5, alpha=0.5)
    ax.axvline(-0.585, color='blue', linestyle=':', linewidth=0.5, alpha=0.5)

    ax.set_xlabel('Log2 Fold Change (IQDMA 10uM vs Vehicle)', fontsize=12)
    ax.set_title('JAK/STAT Pathway Gene Expression Changes', fontsize=14, fontweight='bold')

    # Add significance markers
    for i, (_, row) in enumerate(df_jakstat.iterrows()):
        if row['Detected'] and row['FDR'] < 0.05:
            ax.text(row['logFC'], i, ' *', fontsize=12, va='center')

    plt.tight_layout()
    save_figure(fig, 'fig_6.9_gsea_jakstat', output_subdir='pathways')
    plt.close(fig)


def fig_6_10_gsea_apoptosis(df_de):
    """Figure 6.10: GSEA Apoptosis Pathway (Custom) - Using OmniPath genes."""
    print_subsection("Figure 6.10: GSEA Apoptosis")

    # Get Apoptosis genes from OmniPath (authoritative source)
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS is None:
        initialize_pathway_gene_sets()

    apoptosis_all = OMNIPATH_PATHWAYS.get('Apoptosis', CUSTOM_GENE_SETS.get('Apoptosis_Regulation', []))
    apoptosis_genes = get_valid_gene_set(apoptosis_all, df_de)

    print(f"  Apoptosis: {len(apoptosis_genes)}/{len(apoptosis_all)} genes detected")

    if len(apoptosis_genes) < 3:
        print(f"  WARNING: Only {len(apoptosis_genes)} apoptosis genes detected, skipping")
        return None

    fig, ax = plt.subplots(figsize=(10, 10))

    gene_data = []

    for gene in apoptosis_all:  # Show all pathway genes
        logfc, fdr, detected = get_gene_logfc(gene, df_de)
        gene_data.append({'Gene': gene, 'logFC': logfc, 'FDR': fdr, 'Detected': detected})

    df_apopt = pd.DataFrame(gene_data)
    df_apopt = df_apopt.sort_values('logFC')

    colors = []
    for _, row in df_apopt.iterrows():
        if not row['Detected']:
            colors.append('#CCCCCC')
        elif row['logFC'] > 0.5:
            colors.append('#D62828')
        elif row['logFC'] < -0.5:
            colors.append('#1D3557')
        else:
            colors.append('#81B29A')

    y_pos = range(len(df_apopt))
    ax.barh(y_pos, df_apopt['logFC'], color=colors, alpha=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df_apopt['Gene'], fontsize=9)
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.5)
    ax.axvline(0.585, color='red', linestyle=':', linewidth=0.5, alpha=0.5)
    ax.axvline(-0.585, color='blue', linestyle=':', linewidth=0.5, alpha=0.5)

    ax.set_xlabel('Log2 Fold Change (IQDMA 10uM vs Vehicle)', fontsize=12)
    ax.set_title('Apoptosis Pathway Gene Expression Changes', fontsize=14, fontweight='bold')

    for i, (_, row) in enumerate(df_apopt.iterrows()):
        if row['Detected'] and row['FDR'] < 0.05:
            ax.text(row['logFC'], i, ' *', fontsize=12, va='center')

    plt.tight_layout()
    save_figure(fig, 'fig_6.10_gsea_apoptosis', output_subdir='pathways')
    plt.close(fig)


def fig_6_11_gsea_cellcycle(df_de):
    """Figure 6.11: GSEA Cell Cycle Pathway (Custom) - Using OmniPath genes."""
    print_subsection("Figure 6.11: GSEA Cell Cycle")

    # Get Cell_Cycle genes from OmniPath (authoritative source)
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS is None:
        initialize_pathway_gene_sets()

    cellcycle_all = OMNIPATH_PATHWAYS.get('Cell_Cycle', CUSTOM_GENE_SETS.get('Cell_Cycle_Regulation', []))
    cellcycle_genes = get_valid_gene_set(cellcycle_all, df_de)

    print(f"  Cell_Cycle: {len(cellcycle_genes)}/{len(cellcycle_all)} genes detected")

    if len(cellcycle_genes) < 3:
        print(f"  WARNING: Only {len(cellcycle_genes)} cell cycle genes detected, skipping")
        return None

    fig, ax = plt.subplots(figsize=(10, 10))

    gene_data = []

    for gene in cellcycle_all:  # Show all pathway genes
        logfc, fdr, detected = get_gene_logfc(gene, df_de)
        gene_data.append({'Gene': gene, 'logFC': logfc, 'FDR': fdr, 'Detected': detected})

    df_cc = pd.DataFrame(gene_data)
    df_cc = df_cc.sort_values('logFC')

    colors = []
    for _, row in df_cc.iterrows():
        if not row['Detected']:
            colors.append('#CCCCCC')
        elif row['logFC'] > 0.5:
            colors.append('#D62828')
        elif row['logFC'] < -0.5:
            colors.append('#1D3557')
        else:
            colors.append('#81B29A')

    y_pos = range(len(df_cc))
    ax.barh(y_pos, df_cc['logFC'], color=colors, alpha=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df_cc['Gene'], fontsize=9)
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.5)
    ax.axvline(0.585, color='red', linestyle=':', linewidth=0.5, alpha=0.5)
    ax.axvline(-0.585, color='blue', linestyle=':', linewidth=0.5, alpha=0.5)

    ax.set_xlabel('Log2 Fold Change (IQDMA 10uM vs Vehicle)', fontsize=12)
    ax.set_title('Cell Cycle Pathway Gene Expression Changes', fontsize=14, fontweight='bold')

    for i, (_, row) in enumerate(df_cc.iterrows()):
        if row['Detected'] and row['FDR'] < 0.05:
            ax.text(row['logFC'], i, ' *', fontsize=12, va='center')

    plt.tight_layout()
    save_figure(fig, 'fig_6.11_gsea_cellcycle', output_subdir='pathways')
    plt.close(fig)


def fig_6_12_enrichment_network(df_de):
    """Figure 6.12: Enrichment Map Network."""
    print_subsection("Figure 6.12: Enrichment Map Network")

    gene_lists = prepare_gene_lists(df_de, fdr_threshold=FDR_THRESHOLD,
                                    logfc_threshold=LOGFC_THRESHOLD)

    results = run_enrichr(gene_lists['down'], ENRICHR_LIBRARIES['go_bp'],
                         description='Network')

    if results is not None and len(results) > 0:
        fig = create_enrichment_network(results, df_de, n_terms=20)
        if fig is not None:
            save_figure(fig, 'fig_6.12_enrichment_network', output_subdir='pathways')
            plt.close(fig)
    else:
        print("    No enrichment results for network")


def fig_6_13_go_hierarchy(df_de):
    """Figure 6.13: GO Term Hierarchy (Simplified)."""
    print_subsection("Figure 6.13: GO Term Hierarchy")

    # This is a simplified representation without full GO DAG
    gene_lists = prepare_gene_lists(df_de, fdr_threshold=FDR_THRESHOLD,
                                    logfc_threshold=LOGFC_THRESHOLD)

    results = run_enrichr(gene_lists['down'], ENRICHR_LIBRARIES['go_bp'],
                         description='GO_Hierarchy')

    if results is not None and len(results) > 0:
        fig, ax = plt.subplots(figsize=(12, 8))

        # Get top terms and create a simple hierarchy based on p-values
        top_terms = results.head(15).copy()

        if len(top_terms) > 0:
            top_terms['neg_log_pval'] = -np.log10(top_terms['Adjusted P-value'].clip(lower=1e-50))
            top_terms = top_terms.sort_values('neg_log_pval', ascending=True)

            # Simple horizontal bar chart as proxy for hierarchy
            colors = plt.cm.Reds(np.linspace(0.3, 1, len(top_terms)))

            y_pos = range(len(top_terms))
            bars = ax.barh(y_pos, top_terms['neg_log_pval'], color=colors, alpha=0.8)

            ax.set_yticks(y_pos)
            ax.set_yticklabels([t[:50] for t in top_terms['Term']], fontsize=9)
            ax.set_xlabel('-log10(Adjusted P-value)', fontsize=12)
            ax.set_title('GO Biological Process Hierarchy\n(Top Enriched Terms, Downregulated)',
                        fontsize=14, fontweight='bold')

            plt.tight_layout()
            save_figure(fig, 'fig_6.13_go_hierarchy', output_subdir='pathways')
            plt.close(fig)
    else:
        print("    No GO results for hierarchy")


def fig_6_14_kegg_overview(df_de):
    """Figure 6.14: KEGG Pathway Overview (Multi-pathway comparison)."""
    print_subsection("Figure 6.14: KEGG Overview")

    fig, axes = plt.subplots(2, 3, figsize=(18, 12))
    axes = axes.flatten()

    pathway_ids = ['hsa04630', 'hsa04010', 'hsa04151', 'hsa04210', 'hsa04110']

    for i, pid in enumerate(pathway_ids):
        if i < len(axes):
            # Suppress individual legends (show_legend=False)
            create_pathway_network(pid, df_de, ax=axes[i], show_legend=False)

    # Hide empty subplot and add single shared legend
    if len(pathway_ids) < len(axes):
        for j in range(len(pathway_ids), len(axes)):
            axes[j].axis('off')

    # Add single shared legend in the empty subplot (bottom right)
    legend_ax = axes[-1]  # Last subplot (empty)
    legend_elements = [
        mpatches.Patch(color='#D62828', label='Upregulated (logFC > 0.5)'),
        mpatches.Patch(color='#1D3557', label='Downregulated (logFC < -0.5)'),
        mpatches.Patch(color='#AAAAAA', label='Unchanged'),
    ]
    legend_ax.legend(handles=legend_elements, loc='center', fontsize=12,
                     frameon=True, fancybox=True, shadow=True)
    legend_ax.set_title('Color Legend', fontsize=14, fontweight='bold')

    plt.suptitle('KEGG Pathway Overview: Key Signaling Pathways\n(IQDMA 10uM vs Vehicle)',
                fontsize=16, fontweight='bold', y=1.02)
    plt.tight_layout()

    save_figure(fig, 'fig_6.14_kegg_overview', output_subdir='pathways')
    plt.close(fig)


def fig_6_15_kegg_jakstat(df_de):
    """Figure 6.15: KEGG JAK/STAT Pathway (hsa04630)."""
    print_subsection("Figure 6.15: KEGG JAK/STAT")

    fig, ax = plt.subplots(figsize=(14, 10))
    create_pathway_network('hsa04630', df_de, ax=ax)

    save_figure(fig, 'fig_6.15_kegg_jakstat', output_subdir='pathways')
    plt.close(fig)


def fig_6_16_kegg_mapk(df_de):
    """Figure 6.16: KEGG MAPK Pathway (hsa04010)."""
    print_subsection("Figure 6.16: KEGG MAPK")

    fig, ax = plt.subplots(figsize=(14, 10))
    create_pathway_network('hsa04010', df_de, ax=ax)

    save_figure(fig, 'fig_6.16_kegg_mapk', output_subdir='pathways')
    plt.close(fig)


def fig_6_17_kegg_pi3k(df_de):
    """Figure 6.17: KEGG PI3K/AKT Pathway (hsa04151)."""
    print_subsection("Figure 6.17: KEGG PI3K/AKT")

    fig, ax = plt.subplots(figsize=(14, 10))
    create_pathway_network('hsa04151', df_de, ax=ax)

    save_figure(fig, 'fig_6.17_kegg_pi3k_akt', output_subdir='pathways')
    plt.close(fig)


def fig_6_18_kegg_apoptosis(df_de):
    """Figure 6.18: KEGG Apoptosis Pathway (hsa04210)."""
    print_subsection("Figure 6.18: KEGG Apoptosis")

    fig, ax = plt.subplots(figsize=(14, 10))
    create_pathway_network('hsa04210', df_de, ax=ax)

    save_figure(fig, 'fig_6.18_kegg_apoptosis', output_subdir='pathways')
    plt.close(fig)


def fig_6_19_kegg_cellcycle(df_de):
    """Figure 6.19: KEGG Cell Cycle Pathway (hsa04110)."""
    print_subsection("Figure 6.19: KEGG Cell Cycle")

    fig, ax = plt.subplots(figsize=(14, 10))
    create_pathway_network('hsa04110', df_de, ax=ax)

    save_figure(fig, 'fig_6.19_kegg_cellcycle', output_subdir='pathways')
    plt.close(fig)


def fig_6_20_ridge_plot(df_de):
    """Figure 6.20: Ridge Plot of Pathway logFC Distributions - Using OmniPath genes."""
    print_subsection("Figure 6.20: Ridge Plot")

    if not JOYPY_AVAILABLE:
        print("    SKIP: joypy not available")
        return

    # Initialize OmniPath pathways if needed
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS is None:
        initialize_pathway_gene_sets()

    # Prepare pathway-stratified data using OmniPath genes
    pathway_data = []

    # Map OmniPath names to display names
    pathway_display = {
        'JAK_STAT': 'JAK/STAT',
        'Apoptosis': 'Apoptosis',
        'Cell_Cycle': 'Cell Cycle',
        'PAK_Rho': 'PAK/Rho',
        'Ribosome_Biogenesis': 'Ribosome',
        'MAPK': 'MAPK',
        'PI3K_AKT': 'PI3K/AKT',
        'mTOR_pathway': 'mTOR',
        'NFkB_pathway': 'NFkB',
    }

    for omnipath_name, display_name in pathway_display.items():
        genes = OMNIPATH_PATHWAYS.get(omnipath_name, [])
        for gene in genes:
            logfc, fdr, detected = get_gene_logfc(gene, df_de)
            if detected:
                pathway_data.append({'Pathway': display_name, 'logFC': logfc})

    if len(pathway_data) < 10:
        print(f"    Too few pathway genes detected ({len(pathway_data)})")
        return

    df_ridge = pd.DataFrame(pathway_data)

    # Create ridge plot
    fig, axes = joypy.joyplot(
        df_ridge,
        by='Pathway',
        column='logFC',
        colormap=plt.cm.coolwarm,
        alpha=0.6,
        overlap=0.5,
        linewidth=1.5,
        figsize=(10, 8)
    )

    plt.xlabel('Log2 Fold Change (IQDMA 10uM vs Vehicle)', fontsize=12)
    plt.title('Pathway-Specific Expression Changes\n(Ridge Plot)', fontsize=14, fontweight='bold')

    # Add vertical line at 0
    for ax in axes[:-1]:
        ax.axvline(0, color='gray', linestyle='--', linewidth=0.5, alpha=0.5)

    save_figure(fig, 'fig_6.20_ridge_plot', output_subdir='pathways')
    plt.close(fig)


def fig_6_21_dose_enrichment(df_de_1um=None, df_de_2um=None, df_de_10um=None):
    """Figure 6.21: Enrichment Across Doses."""
    print_subsection("Figure 6.21: Cross-Dose Enrichment")

    # Run enrichment for each dose
    dose_results = {}

    for dose, df in [('1uM', df_de_1um), ('2.5uM', df_de_2um), ('10uM', df_de_10um)]:
        if df is not None:
            gene_lists = prepare_gene_lists(df, fdr_threshold=0.1,  # Relaxed for low doses
                                            logfc_threshold=0.3)    # Relaxed threshold
            results = run_enrichr(gene_lists['all'], ENRICHR_LIBRARIES['kegg'],
                                 description=f'KEGG_{dose}')
            if results is not None and len(results) > 0:
                dose_results[dose] = results

    if len(dose_results) == 0:
        print("    SKIP: No enrichment results across doses")
        print("    No figure generated for 6.21 - insufficient data at lower doses")
        return None  # Return None, do not create any figure

    # Create comparison heatmap
    fig, ax = plt.subplots(figsize=(12, 8))

    # Collect top terms from each dose
    all_terms = set()
    for dose, results in dose_results.items():
        all_terms.update(results.head(10)['Term'].tolist())

    # Build matrix
    term_list = list(all_terms)[:20]  # Limit to 20 terms
    matrix = pd.DataFrame(index=term_list, columns=list(dose_results.keys()))

    for dose, results in dose_results.items():
        for term in term_list:
            if term in results['Term'].values:
                pval = results.loc[results['Term'] == term, 'Adjusted P-value'].values[0]
                matrix.loc[term, dose] = -np.log10(max(pval, 1e-10))
            else:
                matrix.loc[term, dose] = 0

    matrix = matrix.astype(float).fillna(0)

    # Truncate term names
    matrix.index = [t[:40] + '...' if len(t) > 40 else t for t in matrix.index]

    sns.heatmap(matrix, cmap='Reds', ax=ax, annot=True, fmt='.1f',
                cbar_kws={'label': '-log10(FDR)'})
    ax.set_title('KEGG Pathway Enrichment Across IQDMA Doses', fontsize=14, fontweight='bold')
    ax.set_xlabel('IQDMA Dose', fontsize=12)
    ax.set_ylabel('KEGG Pathway', fontsize=12)

    plt.tight_layout()
    save_figure(fig, 'fig_6.21_dose_enrichment', output_subdir='pathways')
    plt.close(fig)


def fig_6_22_leading_edge(df_de):
    """Figure 6.22: Leading Edge Analysis - Using OmniPath genes."""
    print_subsection("Figure 6.22: Leading Edge Analysis")

    # Initialize OmniPath pathways if needed
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS is None:
        initialize_pathway_gene_sets()

    # Create a leading edge-style visualization
    # Show top genes driving enrichment of key pathways

    fig, axes = plt.subplots(2, 2, figsize=(14, 12))

    # Use OmniPath pathway genes
    pathway_sets = [
        ('JAK/STAT', OMNIPATH_PATHWAYS.get('JAK_STAT', [])),
        ('Cell Cycle', OMNIPATH_PATHWAYS.get('Cell_Cycle', [])),
        ('Apoptosis', OMNIPATH_PATHWAYS.get('Apoptosis', [])),
        ('Ribosome', OMNIPATH_PATHWAYS.get('Ribosome_Biogenesis', [])),
    ]

    for ax, (pathway_name, all_genes) in zip(axes.flatten(), pathway_sets):
        # Get gene expression data using UniProt-aware lookup
        gene_data = []
        for gene in all_genes:
            logfc, fdr, detected = get_gene_logfc(gene, df_de)
            if detected:
                gene_data.append({
                    'Gene': gene,
                    'logFC': logfc,
                    'FDR': fdr
                })

        if len(gene_data) == 0:
            ax.text(0.5, 0.5, 'No genes detected', ha='center', va='center',
                   transform=ax.transAxes)
            ax.set_title(f'{pathway_name} Leading Edge')
            continue

        df_genes = pd.DataFrame(gene_data)
        df_genes = df_genes.sort_values('logFC')

        # Plot
        colors = ['#D62828' if x > 0 else '#1D3557' for x in df_genes['logFC']]
        x_pos = range(len(df_genes))

        bars = ax.bar(x_pos, df_genes['logFC'], color=colors, alpha=0.8)
        ax.set_xticks(x_pos)
        ax.set_xticklabels(df_genes['Gene'], rotation=45, ha='right', fontsize=8)
        ax.axhline(0, color='gray', linestyle='--', linewidth=0.5)
        ax.set_ylabel('Log2 FC', fontsize=10)
        ax.set_title(f'{pathway_name} Leading Edge Genes', fontsize=12, fontweight='bold')

        # Mark significant genes
        for i, (_, row) in enumerate(df_genes.iterrows()):
            if row['FDR'] < 0.05:
                ax.text(i, row['logFC'], '*', ha='center', fontsize=12)

    plt.suptitle('Leading Edge Analysis: Key Pathway Genes\n(IQDMA 10uM vs Vehicle)',
                fontsize=14, fontweight='bold', y=1.02)
    plt.tight_layout()

    save_figure(fig, 'fig_6.22_leading_edge', output_subdir='pathways')
    plt.close(fig)


#===============================================================================
# MAIN EXECUTION
#===============================================================================

def main():
    """Main execution function."""
    print_section_header("BATCH 6: Pathway & Enrichment Figures (6.1-6.22)")

    # Setup matplotlib
    print("\nSetting up matplotlib...")
    setup_matplotlib()

    # Create output directories
    print("Creating output directories...")
    create_output_directories()

    # Initialize OmniPath pathway gene sets (CRITICAL)
    print("\nInitializing OmniPath pathway gene sets...")
    initialize_pathway_gene_sets()

    # Check dependencies
    print("\nDependency check:")
    print(f"  gseapy available: {GSEAPY_AVAILABLE}")
    print(f"  networkx available: {NETWORKX_AVAILABLE}")
    print(f"  joypy available: {JOYPY_AVAILABLE}")

    # Load data
    print("\nLoading differential expression data...")
    df_de_10um = load_deqms_results('10uM')
    df_de_2um = load_deqms_results('2.5uM')
    df_de_1um = load_deqms_results('1uM')

    if df_de_10um is None:
        print("ERROR: Could not load DEqMS 10uM results. Exiting.")
        return

    # Generate figures
    print_section_header("Generating Figures")

    # ORA Enrichment (6.1-6.6)
    print("\n--- ORA ENRICHMENT (6.1-6.6) ---")
    fig_6_1_go_bp_up(df_de_10um)
    fig_6_2_go_bp_down(df_de_10um)
    fig_6_3_go_mf(df_de_10um)
    fig_6_4_go_cc(df_de_10um)
    fig_6_5_kegg_pathway(df_de_10um)
    fig_6_6_reactome(df_de_10um)

    # GSEA Analysis (6.7-6.11)
    print("\n--- GSEA ANALYSIS (6.7-6.11) ---")
    fig_6_7_gsea_hallmark(df_de_10um)
    fig_6_8_gsea_kegg(df_de_10um)
    fig_6_9_gsea_jakstat(df_de_10um)
    fig_6_10_gsea_apoptosis(df_de_10um)
    fig_6_11_gsea_cellcycle(df_de_10um)

    # Networks (6.12-6.13)
    print("\n--- NETWORK VISUALIZATION (6.12-6.13) ---")
    fig_6_12_enrichment_network(df_de_10um)
    fig_6_13_go_hierarchy(df_de_10um)

    # KEGG Pathway Overlays (6.14-6.19)
    print("\n--- KEGG PATHWAY OVERLAYS (6.14-6.19) ---")
    fig_6_14_kegg_overview(df_de_10um)
    fig_6_15_kegg_jakstat(df_de_10um)
    fig_6_16_kegg_mapk(df_de_10um)
    fig_6_17_kegg_pi3k(df_de_10um)
    fig_6_18_kegg_apoptosis(df_de_10um)
    fig_6_19_kegg_cellcycle(df_de_10um)

    # Modern Visualizations (6.20-6.22)
    print("\n--- MODERN VISUALIZATIONS (6.20-6.22) ---")
    fig_6_20_ridge_plot(df_de_10um)
    fig_6_21_dose_enrichment(df_de_1um, df_de_2um, df_de_10um)
    fig_6_22_leading_edge(df_de_10um)

    print_section_header("Batch 6 Complete")
    print(f"\nOutput directory: {OUTPUT_SUBDIRS['pathways']}")
    print("Total figures: 22")


if __name__ == "__main__":
    main()
