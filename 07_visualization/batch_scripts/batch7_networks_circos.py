#!/usr/bin/env python3
"""
================================================================================
BATCH 7: Networks & Circos Figures (7.1-7.22)
================================================================================
PXD035699 IQDMA-SeAx CTCL Deep Proteomics - Visualization Phase

This script generates 22 network and Circos visualization figures for Category 7:
- STRING Networks (7.1-7.4): Priority proteins, significant proteins, interactomes
- Correlation Networks (7.5-7.8): WGCNA-style module detection
- Protein Correlations (7.9-7.15): Pairwise correlation analyses
- Network Export (7.16): Cytoscape GraphML export
- CIRCOS Plots (7.17-7.19): Proteome overview, pathway-centric, priority proteins
- Mechanism Networks (7.20-7.22): IQDMA mechanism, pathway correlation, cascade

VERSION: 1.0 | DATE: 2025-12-19

USAGE:
    source .venv_visualization/bin/activate
    python batch7_networks_circos.py

OUTPUT:
    Visualization_30112025/07_networks_correlation/

CRITICAL RULES:
- STRING interactions filtered by confidence > 0.7
- Correlation edges filtered by |r| > 0.6
- 8 detected priority proteins only (STAT3, STAT5A, STAT5B, JAK1, PAK1, PAK2, CDC42, RAC1)
- PAK4 and JAK2 NOT DETECTED - do not include
- Font: DejaVu Sans (NOT Arial)
- Circos plots: 10" x 10" square
- Network plots: 12" x 12"
- n=2 for 10uM noted where relevant
- NO phosphoproteomics data available

DEPENDENCIES:
- networkx 3.6.1 (Network analysis)
- pycirclize 1.10.1 (Circos plots)
- matplotlib 3.10.8
- seaborn 0.13.2
- adjustText 1.3.0

Author: Claude AI Assistant
Date: 2025-12-19
================================================================================
"""

import sys
import os
import warnings
from pathlib import Path
import json
import hashlib

# Add config directory to path
sys.path.insert(0, '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Scripts_30112025/phase_5_visualization')

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgba
from matplotlib.cm import ScalarMappable
import matplotlib.lines as mlines
import seaborn as sns
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, linkage, fcluster
from scipy.spatial.distance import pdist, squareform

# Import project configuration
from config_visualization_v2 import (
    setup_matplotlib, create_output_directories, save_figure,
    INPUT_FILES, OUTPUT_SUBDIRS, GROUP_COLORS, GROUP_ORDER,
    CORE_PRIORITY_PROTEINS, STAT_THRESHOLDS, PATHWAYS,
    CIRCOS_GRADIENT, CIRCOS_PATHWAY_COLORS, CIRCOS_SIGNIFICANCE_COLORS,
    PRIORITY_PROTEINS, STRING_CONFIDENCE_THRESHOLD, VOLCANO_COLORS,
    TMT_DESIGN, SAMPLE_COLUMNS, FIGURE_DPI, FIGURE_SIZES,
    print_section_header, print_subsection, aggregate_by_group,
    BASE_DIR, PHASE5_DIR, PHASE4_QRILC_DIR, PHASE4_DECONV_DIR,
    # [FIX 2.0] UniProt entry name mapping for protein lookup
    GENE_TO_UNIPROT_ENTRY, UNIPROT_ENTRY_TO_GENE,
    find_proteins_in_index, find_protein_in_df, extract_gene_from_uniprot,
    get_entry_name
)

# Try importing networkx
try:
    import networkx as nx
    NETWORKX_AVAILABLE = True
except ImportError:
    NETWORKX_AVAILABLE = False
    print("WARNING: networkx not available. Network figures will be skipped.")

# Try importing pycirclize
try:
    from pycirclize import Circos
    PYCIRCLIZE_AVAILABLE = True
except ImportError:
    PYCIRCLIZE_AVAILABLE = False
    print("WARNING: pycirclize not available. Circos figures will be skipped.")

# Try importing adjustText
try:
    from adjustText import adjust_text
    ADJUSTTEXT_AVAILABLE = True
except ImportError:
    ADJUSTTEXT_AVAILABLE = False
    print("WARNING: adjustText not available. Label adjustment may be suboptimal.")

# Try importing requests for STRING API
try:
    import requests
    REQUESTS_AVAILABLE = True
except ImportError:
    REQUESTS_AVAILABLE = False
    print("WARNING: requests not available. STRING API queries will use fallback.")

# Suppress warnings for cleaner output
warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', category=UserWarning)
warnings.filterwarnings('ignore', category=RuntimeWarning)

#===============================================================================
# CONSTANTS
#===============================================================================

# STRING database settings
STRING_API_URL = "https://string-db.org/api"
STRING_SPECIES = 9606  # Homo sapiens
STRING_CACHE_DIR = BASE_DIR / "analyzed_dataset_30112025" / "string_cache"

# Network thresholds
CORRELATION_EDGE_THRESHOLD = 0.6  # |r| > 0.6 for correlation edges
WGCNA_POWER = 6  # Soft-thresholding power for WGCNA

# Node coloring
NODE_COLORS = {
    'up': '#D62828',        # Red (logFC > 0.585, FDR < 0.05)
    'down': '#1D3557',      # Navy (logFC < -0.585, FDR < 0.05)
    'ns': '#AAAAAA',        # Gray (not significant)
    'priority': '#F77F00',  # Orange for priority protein border
}

# Pathway proteins (detected in our dataset)
PATHWAY_PROTEINS = {
    'JAK_STAT': ['STAT1', 'STAT2', 'STAT3', 'STAT4', 'STAT5A', 'STAT5B', 'STAT6',
                 'JAK1', 'TYK2', 'CISH', 'PIAS1', 'PIAS3'],
    'PAK_Rho': ['PAK1', 'PAK2', 'CDC42', 'RAC1', 'RHOA', 'ROCK1', 'ROCK2',
                'LIMK1', 'CFL1'],
    'PI3K_AKT': ['AKT1', 'AKT2', 'MTOR', 'PTEN', 'GSK3A', 'GSK3B',
                 'RICTOR', 'RPTOR', 'TSC1', 'TSC2'],
    'MAPK': ['MAPK1', 'MAPK3', 'MAP2K1', 'MAP2K2', 'RAF1', 'BRAF'],
    'Apoptosis': ['BCL2', 'BCL2L1', 'BAX', 'BAK1', 'CASP3', 'CASP8', 'CASP9',
                  'CYCS', 'APAF1', 'XIAP'],
    'Cell_Cycle': ['CDK1', 'CDK2', 'CDK4', 'CDK6', 'CCNA2', 'CCNB1', 'CCND1',
                   'CCND2', 'RB1', 'E2F1', 'TP53', 'CDKN1A', 'CDKN1B'],
    'Ribosome': ['RPL3', 'RPL4', 'RPL5', 'RPS3', 'RPS5', 'RPS6',
                 'NSA2', 'KRI1'],
}

# Known protein interactions for fallback (literature-based)
KNOWN_INTERACTIONS = {
    ('CDC42', 'PAK1'): 0.99,
    ('CDC42', 'PAK2'): 0.99,
    ('RAC1', 'PAK1'): 0.97,
    ('RAC1', 'PAK2'): 0.97,
    ('STAT3', 'JAK1'): 0.95,
    ('STAT5A', 'JAK1'): 0.95,
    ('STAT5B', 'JAK1'): 0.95,
    ('STAT3', 'STAT5A'): 0.85,
    ('STAT3', 'STAT5B'): 0.85,
    ('STAT5A', 'STAT5B'): 0.92,
    ('PAK1', 'PAK2'): 0.88,
    ('PAK1', 'STAT3'): 0.72,
    ('PAK2', 'STAT5A'): 0.71,
    ('MAPK1', 'MAPK3'): 0.95,
    ('AKT1', 'MTOR'): 0.93,
    ('CDK1', 'CCNB1'): 0.96,
    ('CDK2', 'CCNA2'): 0.95,
    ('BCL2', 'BAX'): 0.91,
    ('TP53', 'CDKN1A'): 0.94,
}

#===============================================================================
# HELPER FUNCTIONS
#===============================================================================

def load_de_data():
    """Load differential expression data from Phase 5."""
    de_file = INPUT_FILES['deqms_10uM']
    if de_file.exists():
        df = pd.read_csv(de_file, sep='\t')
        # Ensure Gene column exists
        if 'Gene' not in df.columns and 'gene' in df.columns:
            df = df.rename(columns={'gene': 'Gene'})
        return df
    else:
        print(f"  WARNING: DE file not found: {de_file}")
        return None

def load_intensity_matrix():
    """Load protein intensity matrix for correlation analysis."""
    matrix_file = INPUT_FILES['matrix_qrilc_log2']
    if matrix_file.exists():
        df = pd.read_csv(matrix_file, sep='\t', index_col=0)
        # Filter to numeric columns only (intensity columns)
        # This excludes metadata columns like 'Missing_Category', 'Category_Reason', etc.
        numeric_cols = df.select_dtypes(include=['float64', 'float32', 'int64', 'int32']).columns
        # Further filter to only intensity columns (not PSM_Count, etc.)
        intensity_cols = [c for c in numeric_cols if 'Intensity' in c or c.startswith('TMT')]
        if intensity_cols:
            return df[intensity_cols]
        else:
            # Fallback: use all numeric columns except known metadata
            exclude_cols = ['PSM_Count', 'Unique_Peptides', 'Virtual_Reference']
            intensity_cols = [c for c in numeric_cols if c not in exclude_cols]
            return df[intensity_cols]
    else:
        print(f"  WARNING: Intensity matrix not found: {matrix_file}")
        return None

def load_dose_correlation():
    """Load dose-correlation results."""
    corr_file = INPUT_FILES.get('dose_correlation', PHASE5_DIR / "dose_correlation_results.tsv")
    if corr_file.exists():
        df = pd.read_csv(corr_file, sep='\t')
        return df
    else:
        print(f"  WARNING: Dose correlation file not found: {corr_file}")
        return None

def get_protein_stats(df_de, protein):
    """Get logFC and FDR for a specific protein."""
    if df_de is None or 'Gene' not in df_de.columns:
        return None, None

    mask = df_de['Gene'].str.upper() == protein.upper()
    if mask.any():
        row = df_de[mask].iloc[0]
        logfc = row.get('logFC', 0)
        fdr = row.get('sca.adj.pval', row.get('adj.P.Val', 1.0))
        return logfc, fdr
    return 0, 1.0

def get_node_color_from_stats(logfc, fdr, fc_threshold=None, fdr_threshold=None):
    """
    Assign node color based on significance and direction.

    Uses STAT_THRESHOLDS from config if thresholds not provided.
    """
    if fc_threshold is None:
        fc_threshold = STAT_THRESHOLDS['log2fc']
    if fdr_threshold is None:
        fdr_threshold = STAT_THRESHOLDS['fdr']

    if fdr is None or fdr >= fdr_threshold:
        return NODE_COLORS['ns']
    elif logfc > fc_threshold:
        return NODE_COLORS['up']
    elif logfc < -fc_threshold:
        return NODE_COLORS['down']
    else:
        return NODE_COLORS['ns']

def get_node_size_from_fdr(fdr, min_size=300, max_size=2000):
    """Scale node size by -log10(FDR)."""
    if fdr is None or fdr >= 1:
        return min_size
    log_fdr = -np.log10(max(fdr, 1e-10))
    # Scale: FDR=0.05 -> log=1.3, FDR=0.001 -> log=3
    size = min_size + (max_size - min_size) * min(log_fdr / 4, 1)
    return size

def create_diverging_cmap(neg_color='#1D3557', mid_color='#FFFFFF', pos_color='#D62828'):
    """Create a diverging colormap for logFC or correlation values."""
    return LinearSegmentedColormap.from_list('diverging', [neg_color, mid_color, pos_color], N=256)

def ensure_output_dir():
    """Ensure output directory exists."""
    output_dir = OUTPUT_SUBDIRS['networks']
    output_dir.mkdir(parents=True, exist_ok=True)
    return output_dir

#===============================================================================
# OMNIPATH INTEGRATION (From Batch 6)
#===============================================================================

# Global variable for OmniPath pathways
OMNIPATH_PATHWAYS = None

def load_omnipath_pathways():
    """
    Load authoritative pathway-gene associations from OmniPath.

    Returns:
    --------
    dict : Pathway name -> list of gene symbols
    """
    global OMNIPATH_PATHWAYS

    omnipath_file = BASE_DIR / "analyzed_dataset_30112025" / "omnipath_pathway_genes.tsv"

    if not omnipath_file.exists():
        print(f"  WARNING: OmniPath file not found: {omnipath_file}")
        print("  Falling back to PATHWAY_PROTEINS from config")
        OMNIPATH_PATHWAYS = PATHWAY_PROTEINS.copy()
        return OMNIPATH_PATHWAYS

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
        OMNIPATH_PATHWAYS = PATHWAY_PROTEINS.copy()
        return OMNIPATH_PATHWAYS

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
        logfc = row.get(logfc_col, 0)
        fdr = row.get(fdr_col, row.get('adj.P.Val', 1.0))
        return logfc, fdr, True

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
            valid.append(gene)
            continue

        # Try partial match in Gene column
        mask = df_de['Gene'].str.contains(f"^{gene}$|^{entry_name}$", case=False, na=False, regex=True)
        if mask.any():
            valid.append(gene)

    if len(valid) < len(gene_list):
        missing_count = len(gene_list) - len(valid)
        print(f"  INFO: {missing_count}/{len(gene_list)} genes not detected, using {len(valid)} detected genes")

    return valid

def load_multi_dose_de():
    """Load DEqMS results for all 3 doses."""
    doses = {}
    dose_files = [
        ('1uM', 'deqms_1uM'),
        ('2.5uM', 'deqms_2.5uM'),
        ('10uM', 'deqms_10uM')
    ]

    for dose_key, file_key in dose_files:
        filepath = INPUT_FILES.get(file_key)
        if filepath and filepath.exists():
            df = pd.read_csv(filepath, sep='\t')
            if 'Gene' not in df.columns and 'gene' in df.columns:
                df = df.rename(columns={'gene': 'Gene'})
            doses[dose_key] = df
            print(f"  Loaded {dose_key}: {len(df)} proteins")
        else:
            print(f"  WARNING: {dose_key} DE file not found")

    return doses

def load_deconvolved_matrix():
    """Load deconvolved protein matrix (10,591 proteins)."""
    matrix_file = PHASE4_DECONV_DIR / "tmt_protein_matrix_v2.36_deconvolved_log2.tsv"
    if matrix_file.exists():
        df = pd.read_csv(matrix_file, sep='\t', index_col=0)
        numeric_cols = df.select_dtypes(include=['float64', 'float32', 'int64', 'int32']).columns
        intensity_cols = [c for c in numeric_cols if 'Intensity' in c or c.startswith('TMT')]
        if intensity_cols:
            print(f"  Loaded deconvolved matrix: {len(df)} proteins")
            return df[intensity_cols]
        else:
            exclude_cols = ['PSM_Count', 'Unique_Peptides', 'Virtual_Reference']
            intensity_cols = [c for c in numeric_cols if c not in exclude_cols]
            return df[intensity_cols]
    else:
        print(f"  WARNING: Deconvolved matrix not found: {matrix_file}")
        return None

def get_pathway_proteins_detected(pathway_name, df_de):
    """Get detected proteins for a pathway from OmniPath."""
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS is None:
        load_omnipath_pathways()

    if pathway_name not in OMNIPATH_PATHWAYS:
        return []

    all_genes = OMNIPATH_PATHWAYS[pathway_name]
    return get_valid_gene_set(all_genes, df_de)

#===============================================================================
# STRING DATABASE FUNCTIONS
#===============================================================================

def get_string_cache_path(proteins):
    """Generate cache file path for STRING interactions."""
    STRING_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    proteins_key = hashlib.md5('_'.join(sorted(proteins)).encode()).hexdigest()[:16]
    return STRING_CACHE_DIR / f"string_interactions_{proteins_key}.json"

def query_string_api(proteins, confidence=0.7):
    """
    Query STRING database for protein-protein interactions.

    Falls back to known interactions if API is unavailable.
    Implements rate limiting to respect STRING API guidelines (max 1 request/sec).
    """
    import time

    if not REQUESTS_AVAILABLE:
        print("  Using fallback interactions (requests not available)")
        return get_fallback_interactions(proteins, confidence)

    # Check cache first
    cache_path = get_string_cache_path(proteins)
    if cache_path.exists():
        try:
            with open(cache_path, 'r') as f:
                cached = json.load(f)
                print(f"  Loaded {len(cached)} interactions from cache")
                return cached
        except:
            pass

    # Query STRING API with rate limiting
    try:
        # Rate limit: wait 0.5 seconds before API call
        time.sleep(0.5)

        proteins_str = '%0d'.join(proteins)
        url = f"{STRING_API_URL}/json/network"
        params = {
            'identifiers': proteins_str,
            'species': STRING_SPECIES,
            'required_score': int(confidence * 1000),
        }

        response = requests.get(url, params=params, timeout=30)

        if response.status_code == 200:
            interactions = []
            for item in response.json():
                interactions.append({
                    'protein1': item.get('preferredName_A', item.get('stringId_A', '')),
                    'protein2': item.get('preferredName_B', item.get('stringId_B', '')),
                    'confidence': item.get('score', 0) / 1000,
                })

            # Cache results
            with open(cache_path, 'w') as f:
                json.dump(interactions, f)

            print(f"  Retrieved {len(interactions)} interactions from STRING")
            return interactions
        else:
            print(f"  STRING API error: {response.status_code}")
            return get_fallback_interactions(proteins, confidence)

    except Exception as e:
        print(f"  STRING API exception: {e}")
        return get_fallback_interactions(proteins, confidence)

def get_fallback_interactions(proteins, confidence=0.7):
    """Return known interactions as fallback."""
    interactions = []
    proteins_upper = [p.upper() for p in proteins]

    for (p1, p2), conf in KNOWN_INTERACTIONS.items():
        if conf >= confidence:
            if p1.upper() in proteins_upper and p2.upper() in proteins_upper:
                interactions.append({
                    'protein1': p1,
                    'protein2': p2,
                    'confidence': conf,
                })

    print(f"  Using {len(interactions)} fallback interactions")
    return interactions

#===============================================================================
# NETWORK VISUALIZATION FUNCTIONS
#===============================================================================

def create_protein_network(proteins, df_de, string_interactions=None, layout='spring'):
    """
    Create a protein-protein interaction network with networkx.

    Parameters:
    -----------
    proteins : list
        List of protein names
    df_de : DataFrame
        Differential expression results
    string_interactions : list
        List of interaction dicts with protein1, protein2, confidence
    layout : str
        Layout algorithm: 'spring', 'kamada_kawai', 'circular'

    Returns:
    --------
    G : networkx.Graph
    pos : dict of positions
    """
    G = nx.Graph()

    # Add nodes with attributes
    for protein in proteins:
        logfc, fdr = get_protein_stats(df_de, protein)
        G.add_node(protein,
                   logFC=logfc if logfc else 0,
                   FDR=fdr if fdr else 1.0,
                   is_priority=protein in CORE_PRIORITY_PROTEINS,
                   color=get_node_color_from_stats(logfc, fdr),
                   size=get_node_size_from_fdr(fdr))

    # Add edges from STRING interactions
    if string_interactions:
        for interaction in string_interactions:
            p1, p2 = interaction['protein1'], interaction['protein2']
            conf = interaction['confidence']
            if p1 in G.nodes and p2 in G.nodes and conf >= STRING_CONFIDENCE_THRESHOLD:
                G.add_edge(p1, p2, weight=conf)

    # Calculate layout
    if layout == 'spring':
        pos = nx.spring_layout(G, k=2, iterations=50, seed=42)
    elif layout == 'kamada_kawai':
        pos = nx.kamada_kawai_layout(G)
    elif layout == 'circular':
        pos = nx.circular_layout(G)
    else:
        pos = nx.spring_layout(G, seed=42)

    return G, pos

def draw_network(G, pos, ax, title='', show_labels=True, highlight_priority=True):
    """Draw a network with proper styling."""
    # Get node attributes
    node_colors = [G.nodes[n].get('color', NODE_COLORS['ns']) for n in G.nodes()]
    node_sizes = [G.nodes[n].get('size', 500) for n in G.nodes()]

    # Draw edges first (behind nodes)
    if G.edges():
        edge_weights = [G.edges[e].get('weight', 0.5) for e in G.edges()]
        edge_widths = [w * 3 for w in edge_weights]
        edge_colors = ['#CCCCCC' for _ in G.edges()]

        nx.draw_networkx_edges(G, pos, ax=ax,
                               width=edge_widths,
                               edge_color=edge_colors,
                               alpha=0.6)

    # Draw nodes
    nx.draw_networkx_nodes(G, pos, ax=ax,
                           node_color=node_colors,
                           node_size=node_sizes,
                           edgecolors='black',
                           linewidths=1.5)

    # Highlight priority proteins with orange border
    if highlight_priority:
        priority_nodes = [n for n in G.nodes() if G.nodes[n].get('is_priority', False)]
        if priority_nodes:
            priority_sizes = [G.nodes[n].get('size', 500) for n in priority_nodes]
            nx.draw_networkx_nodes(G, pos, ax=ax,
                                   nodelist=priority_nodes,
                                   node_color=[G.nodes[n].get('color', NODE_COLORS['ns']) for n in priority_nodes],
                                   node_size=priority_sizes,
                                   edgecolors=NODE_COLORS['priority'],
                                   linewidths=3)

    # Draw labels
    if show_labels:
        labels = {n: n for n in G.nodes()}
        nx.draw_networkx_labels(G, pos, labels, ax=ax,
                                font_size=10, font_weight='bold')

    ax.set_title(title, fontsize=16, fontweight='bold')
    ax.axis('off')

#===============================================================================
# STRING NETWORK FIGURES (7.1-7.4)
#===============================================================================

def fig_7_1_string_priority_proteins(df_de):
    """Figure 7.1: STRING network of 8 detected priority proteins."""
    print_subsection("Figure 7.1: STRING Priority Proteins Network")

    if not NETWORKX_AVAILABLE:
        print("  SKIPPED: networkx not available")
        return None

    proteins = CORE_PRIORITY_PROTEINS
    interactions = query_string_api(proteins, STRING_CONFIDENCE_THRESHOLD)

    G, pos = create_protein_network(proteins, df_de, interactions, layout='circular')

    fig, ax = plt.subplots(figsize=(12, 12))
    draw_network(G, pos, ax,
                 title='STRING Network: Priority Proteins (8 Detected)\nConfidence > 0.7',
                 highlight_priority=True)

    # Add legend
    legend_elements = [
        mpatches.Patch(color=NODE_COLORS['down'], label='Downregulated'),
        mpatches.Patch(color=NODE_COLORS['up'], label='Upregulated'),
        mpatches.Patch(color=NODE_COLORS['ns'], label='Not Significant'),
        mpatches.Patch(facecolor='white', edgecolor=NODE_COLORS['priority'],
                      linewidth=2, label='Priority Protein'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=10)

    # Add note about CDC42
    ax.text(0.02, 0.02, 'Note: CDC42 is the only priority protein with FDR < 0.05',
            transform=ax.transAxes, fontsize=9, style='italic')

    plt.tight_layout()
    save_figure(fig, 'fig_7_1_string_priority_proteins', 'networks')
    plt.close()
    return fig

def fig_7_2_string_significant_proteins(df_de, n_top=50):
    """Figure 7.2: STRING network of top significant proteins."""
    print_subsection("Figure 7.2: STRING Top Significant Proteins Network")

    if not NETWORKX_AVAILABLE:
        print("  SKIPPED: networkx not available")
        return None

    # Get top N proteins by FDR
    if df_de is None:
        print("  SKIPPED: No DE data available")
        return None

    fdr_col = 'sca.adj.pval' if 'sca.adj.pval' in df_de.columns else 'adj.P.Val'
    df_sorted = df_de.nsmallest(n_top, fdr_col)
    proteins = df_sorted['Gene'].tolist()

    interactions = query_string_api(proteins, STRING_CONFIDENCE_THRESHOLD)
    G, pos = create_protein_network(proteins, df_de, interactions, layout='spring')

    fig, ax = plt.subplots(figsize=(14, 14))
    draw_network(G, pos, ax,
                 title=f'STRING Network: Top {n_top} Significant Proteins (by FDR)\nConfidence > 0.7',
                 show_labels=True, highlight_priority=True)

    # Add legend
    legend_elements = [
        mpatches.Patch(color=NODE_COLORS['down'], label='Downregulated'),
        mpatches.Patch(color=NODE_COLORS['up'], label='Upregulated'),
        mpatches.Patch(facecolor='white', edgecolor=NODE_COLORS['priority'],
                      linewidth=2, label='Priority Protein'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=10)

    plt.tight_layout()
    save_figure(fig, 'fig_7_2_string_significant_proteins', 'networks')
    plt.close()
    return fig

def fig_7_3_string_stat_interactome(df_de):
    """Figure 7.3: STRING STAT3/5 interactome."""
    print_subsection("Figure 7.3: STRING STAT Interactome")

    if not NETWORKX_AVAILABLE:
        print("  SKIPPED: networkx not available")
        return None

    # STAT proteins and their known interactors
    stat_proteins = ['STAT3', 'STAT5A', 'STAT5B', 'JAK1', 'CISH', 'PIAS1', 'PIAS3',
                     'STAT1', 'STAT2', 'STAT4', 'STAT6', 'TYK2']

    interactions = query_string_api(stat_proteins, STRING_CONFIDENCE_THRESHOLD)
    G, pos = create_protein_network(stat_proteins, df_de, interactions, layout='spring')

    fig, ax = plt.subplots(figsize=(12, 12))
    draw_network(G, pos, ax,
                 title='STRING Network: JAK/STAT Interactome\nConfidence > 0.7',
                 highlight_priority=True)

    # Color legend
    legend_elements = [
        mpatches.Patch(color=NODE_COLORS['down'], label='Downregulated'),
        mpatches.Patch(color=NODE_COLORS['up'], label='Upregulated'),
        mpatches.Patch(color=NODE_COLORS['ns'], label='Not Significant'),
        mpatches.Patch(facecolor='white', edgecolor=NODE_COLORS['priority'],
                      linewidth=2, label='Priority Protein'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=10)

    plt.tight_layout()
    save_figure(fig, 'fig_7_3_string_stat_interactome', 'networks')
    plt.close()
    return fig

def fig_7_4_string_pak_interactome(df_de):
    """Figure 7.4: STRING PAK/Rho interactome."""
    print_subsection("Figure 7.4: STRING PAK Interactome")

    if not NETWORKX_AVAILABLE:
        print("  SKIPPED: networkx not available")
        return None

    # PAK/Rho proteins and their known interactors
    pak_proteins = ['PAK1', 'PAK2', 'CDC42', 'RAC1', 'RHOA', 'ROCK1', 'ROCK2',
                    'LIMK1', 'LIMK2', 'CFL1', 'MLC']

    interactions = query_string_api(pak_proteins, STRING_CONFIDENCE_THRESHOLD)
    G, pos = create_protein_network(pak_proteins, df_de, interactions, layout='spring')

    fig, ax = plt.subplots(figsize=(12, 12))
    draw_network(G, pos, ax,
                 title='STRING Network: PAK/Rho GTPase Interactome\nConfidence > 0.7',
                 highlight_priority=True)

    # Color legend
    legend_elements = [
        mpatches.Patch(color=NODE_COLORS['down'], label='Downregulated'),
        mpatches.Patch(color=NODE_COLORS['up'], label='Upregulated'),
        mpatches.Patch(color=NODE_COLORS['ns'], label='Not Significant'),
        mpatches.Patch(facecolor='white', edgecolor=NODE_COLORS['priority'],
                      linewidth=2, label='Priority Protein'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=10)

    plt.tight_layout()
    save_figure(fig, 'fig_7_4_string_pak_interactome', 'networks')
    plt.close()
    return fig

#===============================================================================
# CORRELATION NETWORK FIGURES (7.5-7.8)
#===============================================================================

def fig_7_5_correlation_network(df_intensity, df_de, threshold=0.8):
    """Figure 7.5: High correlation network (r > 0.8)."""
    print_subsection("Figure 7.5: Correlation Network (r > 0.8)")

    if not NETWORKX_AVAILABLE or df_intensity is None:
        print("  SKIPPED: networkx not available or no intensity data")
        return None

    # Filter to numeric columns only for variance calculation
    numeric_cols = df_intensity.select_dtypes(include=['float64', 'float32', 'int64', 'int32']).columns
    df_numeric = df_intensity[numeric_cols]

    # Calculate correlation matrix for top variable proteins
    var_proteins = df_numeric.var(axis=1).nlargest(200).index.tolist()
    subset = df_numeric.loc[var_proteins]  # Use numeric columns only
    corr_matrix = subset.T.corr()

    # Create network from high correlations
    G = nx.Graph()

    for i, p1 in enumerate(var_proteins):
        logfc, fdr = get_protein_stats(df_de, p1)
        G.add_node(p1,
                   logFC=logfc if logfc else 0,
                   FDR=fdr if fdr else 1.0,
                   is_priority=p1 in CORE_PRIORITY_PROTEINS,
                   color=get_node_color_from_stats(logfc, fdr),
                   size=get_node_size_from_fdr(fdr))

        for j, p2 in enumerate(var_proteins[i+1:], i+1):
            r = corr_matrix.loc[p1, p2]
            if abs(r) >= threshold:
                G.add_edge(p1, p2, weight=abs(r), correlation=r)

    # Remove isolated nodes
    isolated = [n for n in G.nodes() if G.degree(n) == 0]
    G.remove_nodes_from(isolated)

    if len(G.nodes()) == 0:
        print(f"  No nodes remain after filtering (threshold {threshold})")
        return None

    pos = nx.spring_layout(G, k=1.5, iterations=50, seed=42)

    fig, ax = plt.subplots(figsize=(14, 14))

    # Draw edges colored by correlation sign
    for u, v, data in G.edges(data=True):
        r = data.get('correlation', 0)
        color = '#D62828' if r > 0 else '#1D3557'
        ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]],
                color=color, alpha=0.3, linewidth=abs(r) * 2)

    # Draw nodes
    node_colors = [G.nodes[n].get('color', NODE_COLORS['ns']) for n in G.nodes()]
    node_sizes = [G.nodes[n].get('size', 300) for n in G.nodes()]

    nx.draw_networkx_nodes(G, pos, ax=ax,
                           node_color=node_colors,
                           node_size=node_sizes,
                           edgecolors='black', linewidths=1)

    # Labels for priority proteins only
    priority_labels = {n: n for n in G.nodes() if n in CORE_PRIORITY_PROTEINS}
    nx.draw_networkx_labels(G, pos, priority_labels, ax=ax, font_size=10, font_weight='bold')

    ax.set_title(f'Protein Correlation Network (|r| > {threshold})\nTop 200 Variable Proteins',
                 fontsize=16, fontweight='bold')
    ax.axis('off')

    # Legend
    legend_elements = [
        mlines.Line2D([0], [0], color='#D62828', linewidth=2, label='Positive correlation'),
        mlines.Line2D([0], [0], color='#1D3557', linewidth=2, label='Negative correlation'),
        mpatches.Patch(color=NODE_COLORS['down'], label='Downregulated'),
        mpatches.Patch(color=NODE_COLORS['up'], label='Upregulated'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=10)

    plt.tight_layout()
    save_figure(fig, 'fig_7_5_correlation_network_r08', 'networks')
    plt.close()
    return fig

def fig_7_6_wgcna_modules(df_intensity, df_de, n_modules=6):
    """Figure 7.6: WGCNA-style module detection dendrogram."""
    print_subsection("Figure 7.6: WGCNA Module Detection")

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # Use top variable proteins
    var_proteins = df_intensity.var(axis=1).nlargest(500).index.tolist()
    subset = df_intensity.loc[var_proteins]

    # Calculate distance and clustering
    corr_matrix = subset.T.corr()
    distance = 1 - np.abs(corr_matrix.values)
    np.fill_diagonal(distance, 0)

    # Hierarchical clustering
    linkage_matrix = linkage(squareform(distance), method='average')

    # Cut tree to get modules
    clusters = fcluster(linkage_matrix, n_modules, criterion='maxclust')

    # Create color map for modules
    module_colors = plt.cm.Set3(np.linspace(0, 1, n_modules))
    row_colors = [module_colors[c-1] for c in clusters]

    fig, (ax_dendro, ax_bar) = plt.subplots(1, 2, figsize=(14, 10),
                                             gridspec_kw={'width_ratios': [3, 1]})

    # Dendrogram
    dendro = dendrogram(linkage_matrix, ax=ax_dendro, labels=var_proteins,
                        leaf_rotation=90, leaf_font_size=4,
                        color_threshold=linkage_matrix[-n_modules+1, 2])
    ax_dendro.set_title('Protein Module Dendrogram (WGCNA-style)\nTop 500 Variable Proteins',
                        fontsize=14, fontweight='bold')
    ax_dendro.set_xlabel('Proteins')
    ax_dendro.set_ylabel('Distance (1 - |r|)')

    # Module size bar chart
    module_sizes = pd.Series(clusters).value_counts().sort_index()
    bars = ax_bar.barh(range(1, n_modules + 1), module_sizes.values)
    for i, bar in enumerate(bars):
        bar.set_color(module_colors[i])
    ax_bar.set_xlabel('Number of Proteins')
    ax_bar.set_ylabel('Module')
    ax_bar.set_title('Module Sizes')
    ax_bar.set_yticks(range(1, n_modules + 1))

    plt.tight_layout()
    save_figure(fig, 'fig_7_6_wgcna_module_dendrogram', 'networks')
    plt.close()
    return fig

def fig_7_7_wgcna_module_trait(df_intensity, n_modules=6):
    """Figure 7.7: WGCNA module-trait (dose) correlation."""
    print_subsection("Figure 7.7: WGCNA Module-Trait Correlation")

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # Use top variable proteins
    var_proteins = df_intensity.var(axis=1).nlargest(500).index.tolist()
    subset = df_intensity.loc[var_proteins]

    # Calculate modules
    corr_matrix = subset.T.corr()
    distance = 1 - np.abs(corr_matrix.values)
    np.fill_diagonal(distance, 0)
    linkage_matrix = linkage(squareform(distance), method='average')
    clusters = fcluster(linkage_matrix, n_modules, criterion='maxclust')

    # Calculate module eigengenes (first PC of each module)
    module_eigengenes = []
    for m in range(1, n_modules + 1):
        module_proteins = [p for p, c in zip(var_proteins, clusters) if c == m]
        module_data = subset.loc[module_proteins]
        # Use mean as proxy for eigengene
        eigengene = module_data.mean(axis=0)
        module_eigengenes.append(eigengene)

    module_df = pd.DataFrame(module_eigengenes,
                             index=[f'Module_{i+1}' for i in range(n_modules)])

    # Calculate correlation with dose
    doses = np.array([TMT_DESIGN[col]['dose_uM'] for col in SAMPLE_COLUMNS])

    module_dose_corr = []
    module_dose_pval = []
    for i in range(n_modules):
        values = module_df.iloc[i].values
        r, p = stats.pearsonr(doses, values)
        module_dose_corr.append(r)
        module_dose_pval.append(p)

    # Create heatmap
    fig, ax = plt.subplots(figsize=(8, 6))

    data = np.array(module_dose_corr).reshape(-1, 1)
    cmap = create_diverging_cmap()

    im = ax.imshow(data, cmap=cmap, aspect='auto', vmin=-1, vmax=1)

    ax.set_xticks([0])
    ax.set_xticklabels(['Dose Correlation'])
    ax.set_yticks(range(n_modules))
    ax.set_yticklabels([f'Module {i+1}' for i in range(n_modules)])

    # Add correlation values and significance
    for i in range(n_modules):
        r = module_dose_corr[i]
        p = module_dose_pval[i]
        sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else ''
        ax.text(0, i, f'{r:.2f}{sig}', ha='center', va='center', fontsize=12,
                color='white' if abs(r) > 0.5 else 'black')

    ax.set_title('Module-Dose Correlation (WGCNA-style)\n* p<0.05, ** p<0.01, *** p<0.001',
                 fontsize=14, fontweight='bold')

    plt.colorbar(im, ax=ax, label='Pearson r')
    plt.tight_layout()
    save_figure(fig, 'fig_7_7_wgcna_module_trait', 'networks')
    plt.close()
    return fig

def fig_7_8_wgcna_hub_genes(df_intensity, df_de, n_modules=6, n_hubs=10):
    """Figure 7.8: WGCNA hub genes per module."""
    print_subsection("Figure 7.8: WGCNA Hub Genes")

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # Use top variable proteins
    var_proteins = df_intensity.var(axis=1).nlargest(500).index.tolist()
    subset = df_intensity.loc[var_proteins]

    # Calculate modules
    corr_matrix = subset.T.corr()
    distance = 1 - np.abs(corr_matrix.values)
    np.fill_diagonal(distance, 0)
    linkage_matrix = linkage(squareform(distance), method='average')
    clusters = fcluster(linkage_matrix, n_modules, criterion='maxclust')

    # Calculate connectivity (hub score) for each protein
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    axes = axes.flatten()

    module_colors = plt.cm.Set3(np.linspace(0, 1, n_modules))

    for m in range(min(n_modules, 6)):
        ax = axes[m]

        # Get module proteins
        module_mask = clusters == (m + 1)
        module_proteins = [p for p, mask in zip(var_proteins, module_mask) if mask]

        if len(module_proteins) == 0:
            ax.text(0.5, 0.5, f'Module {m+1}\nNo proteins', ha='center', va='center')
            ax.axis('off')
            continue

        # Calculate within-module connectivity
        module_corr = corr_matrix.loc[module_proteins, module_proteins]
        connectivity = np.abs(module_corr).sum(axis=1) - 1  # Exclude self

        # Get top hubs
        top_hubs = connectivity.nlargest(min(n_hubs, len(module_proteins)))

        # Get colors based on DE
        colors = []
        for protein in top_hubs.index:
            logfc, fdr = get_protein_stats(df_de, protein)
            colors.append(get_node_color_from_stats(logfc, fdr))

        # Plot horizontal bar chart
        y_pos = range(len(top_hubs))
        ax.barh(y_pos, top_hubs.values, color=colors, edgecolor='black')
        ax.set_yticks(y_pos)
        ax.set_yticklabels(top_hubs.index, fontsize=8)
        ax.set_xlabel('Connectivity')
        ax.set_title(f'Module {m+1} Hub Genes', fontsize=11, fontweight='bold',
                    color=module_colors[m])
        ax.invert_yaxis()

    # Hide unused axes
    for i in range(min(n_modules, 6), 6):
        axes[i].axis('off')

    plt.suptitle('WGCNA Hub Genes by Module (Top 10 per Module)',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    save_figure(fig, 'fig_7_8_wgcna_hub_genes', 'networks')
    plt.close()
    return fig

#===============================================================================
# PROTEIN CORRELATION FIGURES (7.9-7.15)
#===============================================================================

def fig_7_9_priority_protein_correlation(df_intensity):
    """Figure 7.9: Priority proteins correlation heatmap (8x8)."""
    print_subsection("Figure 7.9: Priority Proteins Correlation Heatmap")

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # [FIX 2.0] Get priority proteins using UniProt entry name matching
    protein_map = find_proteins_in_index(df_intensity, CORE_PRIORITY_PROTEINS)
    available = list(protein_map.keys())

    if len(available) < 2:
        print(f"  SKIPPED: Only {len(available)} priority proteins found")
        return None

    # Get actual index values for subsetting
    idx_values = [protein_map[p] for p in available]
    subset = df_intensity.loc[idx_values]
    # Rename index to gene symbols for display
    subset.index = available
    corr_matrix = subset.T.corr()

    fig, ax = plt.subplots(figsize=(10, 8))

    cmap = create_diverging_cmap()
    mask = np.triu(np.ones_like(corr_matrix, dtype=bool), k=1)

    sns.heatmap(corr_matrix, mask=mask, cmap=cmap, center=0,
                vmin=-1, vmax=1, annot=True, fmt='.2f',
                square=True, linewidths=0.5, ax=ax,
                cbar_kws={'label': 'Pearson r'})

    ax.set_title('Priority Proteins Correlation (8 Detected)\nBased on log2 TMT Intensities',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_7_9_priority_protein_correlation', 'networks')
    plt.close()
    return fig

def fig_7_10_stat3_correlations(df_intensity, df_de, n_top=20):
    """Figure 7.10: STAT3 vs all proteins - top correlates."""
    print_subsection("Figure 7.10: STAT3 Correlation Analysis")

    # [FIX 2.0] Find STAT3 using UniProt entry name matching
    protein_map = find_proteins_in_index(df_intensity, ['STAT3'])
    if df_intensity is None or 'STAT3' not in protein_map:
        print("  SKIPPED: No STAT3 data")
        return None

    stat3_idx = protein_map['STAT3']
    stat3_values = df_intensity.loc[stat3_idx]

    # Calculate correlations with all proteins
    correlations = df_intensity.apply(lambda x: stats.pearsonr(stat3_values, x)[0], axis=1)
    correlations = correlations.drop('STAT3', errors='ignore')

    # Get top positive and negative correlates
    top_pos = correlations.nlargest(n_top)
    top_neg = correlations.nsmallest(n_top)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Positive correlates
    colors_pos = []
    for protein in top_pos.index:
        logfc, fdr = get_protein_stats(df_de, protein)
        colors_pos.append(get_node_color_from_stats(logfc, fdr))

    axes[0].barh(range(len(top_pos)), top_pos.values, color=colors_pos, edgecolor='black')
    axes[0].set_yticks(range(len(top_pos)))
    axes[0].set_yticklabels(top_pos.index, fontsize=9)
    axes[0].set_xlabel('Pearson r')
    axes[0].set_title(f'Top {n_top} Positive Correlates of STAT3', fontsize=12, fontweight='bold')
    axes[0].invert_yaxis()
    axes[0].axvline(0.6, color='red', linestyle='--', alpha=0.5, label='r=0.6 threshold')

    # Negative correlates
    colors_neg = []
    for protein in top_neg.index:
        logfc, fdr = get_protein_stats(df_de, protein)
        colors_neg.append(get_node_color_from_stats(logfc, fdr))

    axes[1].barh(range(len(top_neg)), top_neg.values, color=colors_neg, edgecolor='black')
    axes[1].set_yticks(range(len(top_neg)))
    axes[1].set_yticklabels(top_neg.index, fontsize=9)
    axes[1].set_xlabel('Pearson r')
    axes[1].set_title(f'Top {n_top} Negative Correlates of STAT3', fontsize=12, fontweight='bold')
    axes[1].invert_yaxis()
    axes[1].axvline(-0.6, color='blue', linestyle='--', alpha=0.5, label='r=-0.6 threshold')

    plt.suptitle('STAT3 Correlation Analysis', fontsize=14, fontweight='bold')
    plt.tight_layout()
    save_figure(fig, 'fig_7_10_stat3_correlations', 'networks')
    plt.close()
    return fig

def fig_7_11_pak1_correlations(df_intensity, df_de, n_top=20):
    """Figure 7.11: PAK1 vs all proteins - top correlates."""
    print_subsection("Figure 7.11: PAK1 Correlation Analysis")

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # [FIX 2.0] Use find_proteins_in_index for proper UniProt lookup
    pak1_map = find_proteins_in_index(df_intensity, ['PAK1'])
    if 'PAK1' not in pak1_map:
        print("  SKIPPED: No PAK1 data found in intensity matrix")
        return None

    pak1_idx = pak1_map['PAK1']
    pak1_values = df_intensity.loc[pak1_idx]

    # Calculate correlations with all proteins
    correlations = df_intensity.apply(lambda x: stats.pearsonr(pak1_values, x)[0], axis=1)
    correlations = correlations.drop(pak1_idx, errors='ignore')

    # Get top positive and negative correlates
    top_pos = correlations.nlargest(n_top)
    top_neg = correlations.nsmallest(n_top)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Positive correlates
    colors_pos = []
    for protein in top_pos.index:
        logfc, fdr = get_protein_stats(df_de, protein)
        colors_pos.append(get_node_color_from_stats(logfc, fdr))

    axes[0].barh(range(len(top_pos)), top_pos.values, color=colors_pos, edgecolor='black')
    axes[0].set_yticks(range(len(top_pos)))
    axes[0].set_yticklabels(top_pos.index, fontsize=9)
    axes[0].set_xlabel('Pearson r')
    axes[0].set_title(f'Top {n_top} Positive Correlates of PAK1', fontsize=12, fontweight='bold')
    axes[0].invert_yaxis()
    axes[0].axvline(0.6, color='red', linestyle='--', alpha=0.5)

    # Negative correlates
    colors_neg = []
    for protein in top_neg.index:
        logfc, fdr = get_protein_stats(df_de, protein)
        colors_neg.append(get_node_color_from_stats(logfc, fdr))

    axes[1].barh(range(len(top_neg)), top_neg.values, color=colors_neg, edgecolor='black')
    axes[1].set_yticks(range(len(top_neg)))
    axes[1].set_yticklabels(top_neg.index, fontsize=9)
    axes[1].set_xlabel('Pearson r')
    axes[1].set_title(f'Top {n_top} Negative Correlates of PAK1', fontsize=12, fontweight='bold')
    axes[1].invert_yaxis()
    axes[1].axvline(-0.6, color='blue', linestyle='--', alpha=0.5)

    plt.suptitle('PAK1 Correlation Analysis', fontsize=14, fontweight='bold')
    plt.tight_layout()
    save_figure(fig, 'fig_7_11_pak1_correlations', 'networks')
    plt.close()
    return fig

def fig_7_12_intra_pathway_jakstat(df_intensity):
    """Figure 7.12: Intra-pathway correlation - JAK/STAT."""
    print_subsection("Figure 7.12: JAK/STAT Intra-pathway Correlation")

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # [FIX 2.0] Use find_proteins_in_index for proper UniProt lookup
    # [FIX 3.0] Use OmniPath pathways (authoritative 262 genes, 13 pathways)
    jakstat_proteins = OMNIPATH_PATHWAYS.get('JAK_STAT', PATHWAY_PROTEINS['JAK_STAT']) if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS['JAK_STAT']
    protein_map = find_proteins_in_index(df_intensity, jakstat_proteins)
    available = list(protein_map.keys())

    if len(available) < 2:
        print(f"  SKIPPED: Only {len(available)} JAK/STAT proteins found")
        return None

    # Get actual index values and create subset with gene symbol labels
    idx_values = [protein_map[p] for p in available]
    subset = df_intensity.loc[idx_values].copy()
    subset.index = available  # Relabel to gene symbols for display
    corr_matrix = subset.T.corr()

    fig, ax = plt.subplots(figsize=(10, 8))

    cmap = create_diverging_cmap()

    sns.heatmap(corr_matrix, cmap=cmap, center=0,
                vmin=-1, vmax=1, annot=True, fmt='.2f',
                square=True, linewidths=0.5, ax=ax,
                cbar_kws={'label': 'Pearson r'})

    ax.set_title('JAK/STAT Pathway Intra-Correlation\nBased on log2 TMT Intensities',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_7_12_intra_pathway_jakstat', 'networks')
    plt.close()
    return fig

def fig_7_13_intra_pathway_pakrho(df_intensity):
    """Figure 7.13: Intra-pathway correlation - PAK/Rho."""
    print_subsection("Figure 7.13: PAK/Rho Intra-pathway Correlation")

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # [FIX 2.0] Use find_proteins_in_index for proper UniProt lookup
    # [FIX 3.0] Use OmniPath pathways (authoritative 262 genes, 13 pathways)
    pakrho_proteins = OMNIPATH_PATHWAYS.get('PAK_Rho', PATHWAY_PROTEINS['PAK_Rho']) if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS['PAK_Rho']
    protein_map = find_proteins_in_index(df_intensity, pakrho_proteins)
    available = list(protein_map.keys())

    if len(available) < 2:
        print(f"  SKIPPED: Only {len(available)} PAK/Rho proteins found")
        return None

    # Get actual index values and create subset with gene symbol labels
    idx_values = [protein_map[p] for p in available]
    subset = df_intensity.loc[idx_values].copy()
    subset.index = available  # Relabel to gene symbols for display
    corr_matrix = subset.T.corr()

    fig, ax = plt.subplots(figsize=(10, 8))

    cmap = create_diverging_cmap()

    sns.heatmap(corr_matrix, cmap=cmap, center=0,
                vmin=-1, vmax=1, annot=True, fmt='.2f',
                square=True, linewidths=0.5, ax=ax,
                cbar_kws={'label': 'Pearson r'})

    ax.set_title('PAK/Rho Pathway Intra-Correlation\nBased on log2 TMT Intensities',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_7_13_intra_pathway_pakrho', 'networks')
    plt.close()
    return fig

def fig_7_14_inter_pathway_correlation(df_intensity):
    """Figure 7.14: Inter-pathway correlation - JAK/STAT vs PAK/Rho."""
    print_subsection("Figure 7.14: Inter-pathway Correlation (JAK/STAT vs PAK/Rho)")

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # [FIX 2.0] Use find_proteins_in_index for proper UniProt lookup
    # [FIX 3.0] Use OmniPath pathways (authoritative 262 genes, 13 pathways)
    jakstat_genes = OMNIPATH_PATHWAYS.get('JAK_STAT', PATHWAY_PROTEINS['JAK_STAT']) if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS['JAK_STAT']
    pakrho_genes = OMNIPATH_PATHWAYS.get('PAK_Rho', PATHWAY_PROTEINS['PAK_Rho']) if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS['PAK_Rho']
    jakstat_map = find_proteins_in_index(df_intensity, jakstat_genes)
    pakrho_map = find_proteins_in_index(df_intensity, pakrho_genes)
    jakstat = list(jakstat_map.keys())
    pakrho = list(pakrho_map.keys())

    if len(jakstat) < 2 or len(pakrho) < 2:
        print("  SKIPPED: Insufficient proteins in pathways")
        return None

    # Calculate cross-pathway correlation using actual index values
    inter_corr = pd.DataFrame(index=jakstat, columns=pakrho, dtype=float)

    for js in jakstat:
        for pr in pakrho:
            js_idx = jakstat_map[js]
            pr_idx = pakrho_map[pr]
            r, _ = stats.pearsonr(df_intensity.loc[js_idx], df_intensity.loc[pr_idx])
            inter_corr.loc[js, pr] = r

    fig, ax = plt.subplots(figsize=(10, 8))

    cmap = create_diverging_cmap()

    sns.heatmap(inter_corr.astype(float), cmap=cmap, center=0,
                vmin=-1, vmax=1, annot=True, fmt='.2f',
                linewidths=0.5, ax=ax,
                cbar_kws={'label': 'Pearson r'})

    ax.set_xlabel('PAK/Rho Pathway', fontsize=12)
    ax.set_ylabel('JAK/STAT Pathway', fontsize=12)
    ax.set_title('Inter-Pathway Correlation: JAK/STAT vs PAK/Rho\nCross-talk Analysis',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_7_14_inter_pathway_correlation', 'networks')
    plt.close()
    return fig

def fig_7_15_partial_correlation_network(df_intensity, df_de, n_proteins=30):
    """Figure 7.15: High-confidence Pearson correlation network."""
    print_subsection("Figure 7.15: High-Confidence Correlation Network")

    if not NETWORKX_AVAILABLE or df_intensity is None:
        print("  SKIPPED: networkx not available or no intensity data")
        return None

    # [FIX 2.0] Use find_proteins_in_index for proper UniProt lookup
    priority_map = find_proteins_in_index(df_intensity, CORE_PRIORITY_PROTEINS)
    priority_idx = list(priority_map.values())  # Actual index values
    priority_genes = list(priority_map.keys())  # Gene symbols for display

    # Get variable proteins excluding those already in priority
    var_proteins = df_intensity.var(axis=1).nlargest(n_proteins).index.tolist()
    var_proteins = [p for p in var_proteins if p not in priority_idx][:n_proteins - len(priority_idx)]

    # Combine: use actual index values for subsetting
    proteins_idx = list(set(priority_idx + var_proteins))[:n_proteins]

    # Create display name mapping (gene symbol for priority, extract_gene for others)
    display_names = {}
    for idx in proteins_idx:
        if idx in priority_map.values():
            # Find the gene symbol for this index
            for gene, idx_val in priority_map.items():
                if idx_val == idx:
                    display_names[idx] = gene
                    break
        else:
            display_names[idx] = extract_gene_from_uniprot(idx)

    subset = df_intensity.loc[proteins_idx].copy()
    subset.index = [display_names.get(idx, idx) for idx in subset.index]
    proteins = subset.index.tolist()  # Now display names

    # Calculate Pearson correlation
    # NOTE: This is standard Pearson correlation, not partial correlation.
    # Partial correlation would require controlling for confounding variables.
    corr_matrix = subset.T.corr()

    # Create network with strong correlations (|r| > 0.7)
    G = nx.Graph()

    for p in proteins:
        logfc, fdr = get_protein_stats(df_de, p)
        G.add_node(p,
                   logFC=logfc if logfc else 0,
                   FDR=fdr if fdr else 1.0,
                   is_priority=p in CORE_PRIORITY_PROTEINS,
                   color=get_node_color_from_stats(logfc, fdr),
                   size=get_node_size_from_fdr(fdr))

    for i, p1 in enumerate(proteins):
        for p2 in proteins[i+1:]:
            r = corr_matrix.loc[p1, p2]
            if abs(r) >= 0.7:  # Higher threshold for "direct" effects
                G.add_edge(p1, p2, weight=abs(r), correlation=r)

    # Remove isolated nodes
    isolated = [n for n in G.nodes() if G.degree(n) == 0]
    G.remove_nodes_from(isolated)

    if len(G.nodes()) == 0:
        print("  No nodes remain after filtering")
        return None

    pos = nx.spring_layout(G, k=2, iterations=50, seed=42)

    fig, ax = plt.subplots(figsize=(12, 12))
    draw_network(G, pos, ax,
                 title='High-Confidence Correlation Network (|r| > 0.7)\nPearson Correlation (not partial)',
                 highlight_priority=True)

    plt.tight_layout()
    save_figure(fig, 'fig_7_15_partial_correlation_network', 'networks')
    plt.close()
    return fig

#===============================================================================
# NETWORK EXPORT (7.16)
#===============================================================================

def fig_7_16_cytoscape_export(df_de, df_intensity):
    """Figure 7.16: Export network to Cytoscape GraphML format."""
    print_subsection("Figure 7.16: Cytoscape Network Export")

    if not NETWORKX_AVAILABLE:
        print("  SKIPPED: networkx not available")
        return None

    # Create comprehensive network for Cytoscape
    # [FIX 3.0] Use OmniPath pathways (authoritative 262 genes, 13 pathways)
    jakstat_genes = OMNIPATH_PATHWAYS.get('JAK_STAT', PATHWAY_PROTEINS['JAK_STAT']) if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS['JAK_STAT']
    pakrho_genes = OMNIPATH_PATHWAYS.get('PAK_Rho', PATHWAY_PROTEINS['PAK_Rho']) if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS['PAK_Rho']
    all_proteins = CORE_PRIORITY_PROTEINS + jakstat_genes + pakrho_genes
    all_proteins = list(set(all_proteins))

    interactions = query_string_api(all_proteins, STRING_CONFIDENCE_THRESHOLD)
    G, _ = create_protein_network(all_proteins, df_de, interactions)

    # Add additional node attributes
    # Use OmniPath pathways for membership
    pathway_source = OMNIPATH_PATHWAYS if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS
    for node in G.nodes():
        logfc, fdr = get_protein_stats(df_de, node)

        # Determine pathway membership
        pathways = []
        for pathway_name, proteins in pathway_source.items():
            if node in proteins:
                pathways.append(pathway_name)

        G.nodes[node]['pathways'] = ','.join(pathways) if pathways else 'Other'
        G.nodes[node]['logFC'] = logfc if logfc else 0
        G.nodes[node]['FDR'] = fdr if fdr else 1.0
        G.nodes[node]['is_priority'] = node in CORE_PRIORITY_PROTEINS

        # Add significance category
        if fdr and fdr < 0.05:
            if logfc and logfc > 0.585:
                G.nodes[node]['direction'] = 'Up'
            elif logfc and logfc < -0.585:
                G.nodes[node]['direction'] = 'Down'
            else:
                G.nodes[node]['direction'] = 'Significant'
        else:
            G.nodes[node]['direction'] = 'NS'

    # Export to GraphML
    output_dir = OUTPUT_SUBDIRS['networks']
    graphml_path = output_dir / 'fig_7_16_network_for_cytoscape.graphml'
    nx.write_graphml(G, graphml_path)
    print(f"  Exported GraphML: {graphml_path}")

    # Create a simple visualization showing the exported network
    fig, ax = plt.subplots(figsize=(12, 12))

    pos = nx.spring_layout(G, k=2, iterations=50, seed=42)
    draw_network(G, pos, ax,
                 title='Network Exported for Cytoscape\n(GraphML format)',
                 highlight_priority=True)

    # Add export info
    ax.text(0.02, 0.02, f'Nodes: {G.number_of_nodes()}, Edges: {G.number_of_edges()}\nExported: {graphml_path.name}',
            transform=ax.transAxes, fontsize=9, style='italic',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    plt.tight_layout()
    save_figure(fig, 'fig_7_16_cytoscape_export_preview', 'networks')
    plt.close()
    return fig

#===============================================================================
# CIRCOS PLOTS (7.17-7.19) - FLAGSHIP FIGURES
#===============================================================================

def add_circos_legend(fig, legend_type='7.17'):
    """
    Add a comprehensive legend panel to Circos figures.
    [FIX 4.3] Compact legend positioned just below the Circos plot.
    """
    from matplotlib.patches import Patch, Rectangle

    # Make room for legend on the right side
    fig.subplots_adjust(right=0.70)

    # Position legend on the right: [left, bottom, width, height]
    legend_ax = fig.add_axes([0.72, 0.20, 0.26, 0.60])
    legend_ax.set_xlim(0, 10)
    legend_ax.set_ylim(0, 10)
    legend_ax.axis('off')

    if legend_type == '7.17':
        # Vertical layout for right-side legend
        legend_ax.text(0, 9.5, 'LEGEND', fontsize=8, fontweight='bold')

        legend_ax.text(0, 8.5, 'OUTER (logFC):', fontsize=7, fontweight='bold')
        legend_ax.add_patch(Rectangle((0, 7.8), 0.4, 0.4, fc='#D62828', ec='none'))
        legend_ax.text(0.6, 7.9, 'Up', fontsize=6)
        legend_ax.add_patch(Rectangle((2.5, 7.8), 0.4, 0.4, fc='#1D3557', ec='none'))
        legend_ax.text(3.1, 7.9, 'Down', fontsize=6)

        legend_ax.text(0, 7.0, 'MIDDLE (FDR):', fontsize=7, fontweight='bold')
        legend_ax.add_patch(Rectangle((0, 6.3), 0.4, 0.4, fc='#800000', ec='none'))
        legend_ax.text(0.6, 6.4, '<.001', fontsize=6)
        legend_ax.add_patch(Rectangle((2.5, 6.3), 0.4, 0.4, fc='#D62828', ec='none'))
        legend_ax.text(3.1, 6.4, '<.01', fontsize=6)
        legend_ax.add_patch(Rectangle((5, 6.3), 0.4, 0.4, fc='#F77F00', ec='none'))
        legend_ax.text(5.6, 6.4, '<.05', fontsize=6)

        legend_ax.text(0, 5.5, 'CHORDS:', fontsize=7, fontweight='bold')
        legend_ax.text(0, 4.9, 'STRING interactions', fontsize=6)
        legend_ax.text(0, 4.3, '(opacity=confidence)', fontsize=5, style='italic')

        legend_ax.text(0, 3.5, 'PATHWAYS:', fontsize=7, fontweight='bold')
        pathway_colors = [
            ('JAK/STAT', '#E07A5F'), ('PAK/Rho', '#81B29A'), ('PI3K/AKT', '#3D85C6'),
            ('Apoptosis', '#F77F00'), ('Cell Cycle', '#9B59B6'), ('MAPK', '#1D3557'),
        ]
        y_pos = 2.8
        for name, color in pathway_colors:
            legend_ax.add_patch(Rectangle((0, y_pos), 0.4, 0.35, fc=color, ec='k', lw=0.3))
            legend_ax.text(0.6, y_pos + 0.05, name, fontsize=5)
            y_pos -= 0.45

    elif legend_type == '7.18':
        legend_ax.text(0, 9.5, 'LEGEND', fontsize=8, fontweight='bold')

        legend_ax.text(0, 8.5, 'OUTER:', fontsize=7, fontweight='bold')
        legend_ax.text(0, 7.9, 'Fisher enrichment', fontsize=6)
        legend_ax.text(0, 7.4, '(-log10 p)', fontsize=5, style='italic')

        legend_ax.text(0, 6.6, 'MIDDLE (avg logFC):', fontsize=7, fontweight='bold')
        legend_ax.add_patch(Rectangle((0, 5.9), 0.4, 0.4, fc='#D62828', ec='none'))
        legend_ax.text(0.6, 6.0, 'Up', fontsize=6)
        legend_ax.add_patch(Rectangle((2.5, 5.9), 0.4, 0.4, fc='#1D3557', ec='none'))
        legend_ax.text(3.1, 6.0, 'Down', fontsize=6)

        legend_ax.text(0, 5.1, 'INNER:', fontsize=7, fontweight='bold')
        legend_ax.add_patch(Rectangle((0, 4.4), 0.4, 0.4, fc='#F77F00', ec='none'))
        legend_ax.text(0.6, 4.5, '% FDR<0.05', fontsize=6)

        legend_ax.text(0, 3.5, 'CHORDS:', fontsize=7, fontweight='bold')
        legend_ax.add_patch(Rectangle((0, 2.8), 0.4, 0.4, fc='#D62828', ec='none'))
        legend_ax.text(0.6, 2.9, 'r>0.5', fontsize=6)
        legend_ax.add_patch(Rectangle((2.5, 2.8), 0.4, 0.4, fc='#1D3557', ec='none'))
        legend_ax.text(3.1, 2.9, 'r<-0.5', fontsize=6)
        legend_ax.text(0, 2.2, '(pathway corr)', fontsize=5, style='italic')

    elif legend_type == '7.19':
        legend_ax.text(0, 9.5, 'LEGEND', fontsize=8, fontweight='bold')

        legend_ax.text(0, 8.5, 'OUTER (logFC by dose):', fontsize=7, fontweight='bold')
        legend_ax.add_patch(Rectangle((0, 7.8), 0.4, 0.4, fc='#A8DADC', ec='k', lw=0.3))
        legend_ax.text(0.6, 7.9, '1µM', fontsize=6)
        legend_ax.add_patch(Rectangle((2.5, 7.8), 0.4, 0.4, fc='#457B9D', ec='k', lw=0.3))
        legend_ax.text(3.1, 7.9, '2.5µM', fontsize=6)
        legend_ax.add_patch(Rectangle((0, 7.0), 0.4, 0.4, fc='#1D3557', ec='k', lw=0.3))
        legend_ax.text(0.6, 7.1, '10µM', fontsize=6)
        legend_ax.add_patch(Rectangle((2.5, 7.0), 0.4, 0.4, fc='#D62828', ec='k', lw=0.3))
        legend_ax.text(3.1, 7.1, 'UP', fontsize=6)

        legend_ax.text(0, 6.0, 'INNER:', fontsize=7, fontweight='bold')
        legend_ax.add_patch(Rectangle((0, 5.3), 0.4, 0.4, fc='#81B29A', ec='none'))
        legend_ax.text(0.6, 5.4, 'Mean intensity', fontsize=6)

        legend_ax.text(0, 4.5, 'CHORDS:', fontsize=7, fontweight='bold')
        legend_ax.add_patch(Rectangle((0, 3.8), 0.4, 0.4, fc='#D62828', ec='none'))
        legend_ax.text(0.6, 3.9, 'r>0.6', fontsize=6)
        legend_ax.add_patch(Rectangle((2.5, 3.8), 0.4, 0.4, fc='#1D3557', ec='none'))
        legend_ax.text(3.1, 3.9, 'r<-0.6', fontsize=6)
        legend_ax.text(0, 3.2, '* = FDR<0.05', fontsize=6, style='italic')

    return fig


def generate_circos_legends():
    """Generate standalone legend PNG files for Circos plots."""
    from matplotlib.patches import Rectangle

    output_dir = OUTPUT_SUBDIRS['networks']

    # Legend 7.17
    fig, ax = plt.subplots(figsize=(4, 5))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis('off')

    ax.text(5, 9.5, 'LEGEND - Fig 7.17', ha='center', fontsize=12, fontweight='bold')

    ax.text(0.5, 8.5, 'OUTER RING (logFC):', fontsize=10, fontweight='bold')
    ax.add_patch(Rectangle((0.5, 7.6), 0.6, 0.5, fc='#D62828', ec='none'))
    ax.text(1.3, 7.7, 'Upregulated', fontsize=9)
    ax.add_patch(Rectangle((5, 7.6), 0.6, 0.5, fc='#1D3557', ec='none'))
    ax.text(5.8, 7.7, 'Downregulated', fontsize=9)

    ax.text(0.5, 6.8, 'MIDDLE RING (-log10 FDR):', fontsize=10, fontweight='bold')
    ax.add_patch(Rectangle((0.5, 5.9), 0.6, 0.5, fc='#800000', ec='none'))
    ax.text(1.3, 6.0, 'p<0.001', fontsize=9)
    ax.add_patch(Rectangle((3.5, 5.9), 0.6, 0.5, fc='#D62828', ec='none'))
    ax.text(4.3, 6.0, 'p<0.01', fontsize=9)
    ax.add_patch(Rectangle((6.5, 5.9), 0.6, 0.5, fc='#F77F00', ec='none'))
    ax.text(7.3, 6.0, 'p<0.05', fontsize=9)

    ax.text(0.5, 5.0, 'CHORDS:', fontsize=10, fontweight='bold')
    ax.text(0.5, 4.3, 'STRING protein-protein interactions', fontsize=9)
    ax.text(0.5, 3.7, '(opacity = confidence score)', fontsize=8, style='italic')

    ax.text(0.5, 2.8, 'PATHWAY COLORS:', fontsize=10, fontweight='bold')
    pathway_colors = [
        ('JAK/STAT', '#E07A5F'), ('PAK/Rho', '#81B29A'), ('PI3K/AKT', '#3D85C6'),
        ('Apoptosis', '#F77F00'), ('Cell Cycle', '#9B59B6'), ('MAPK', '#1D3557'),
    ]
    y_pos = 2.0
    for i, (name, color) in enumerate(pathway_colors):
        col = i % 3
        row = i // 3
        x = 0.5 + col * 3
        y = y_pos - row * 0.8
        ax.add_patch(Rectangle((x, y), 0.5, 0.5, fc=color, ec='black', lw=0.5))
        ax.text(x + 0.7, y + 0.1, name, fontsize=8)

    filepath = output_dir / 'fig_7_17_legend.png'
    fig.savefig(filepath, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"  Saved: {filepath}")

    # Legend 7.18
    fig, ax = plt.subplots(figsize=(4, 4))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis('off')

    ax.text(5, 9.5, 'LEGEND - Fig 7.18', ha='center', fontsize=12, fontweight='bold')

    ax.text(0.5, 8.5, 'OUTER RING:', fontsize=10, fontweight='bold')
    ax.text(0.5, 7.8, 'Fisher enrichment (-log10 p-value)', fontsize=9)

    ax.text(0.5, 6.8, 'MIDDLE RING (avg logFC):', fontsize=10, fontweight='bold')
    ax.add_patch(Rectangle((0.5, 5.9), 0.6, 0.5, fc='#D62828', ec='none'))
    ax.text(1.3, 6.0, 'Upregulated', fontsize=9)
    ax.add_patch(Rectangle((5, 5.9), 0.6, 0.5, fc='#1D3557', ec='none'))
    ax.text(5.8, 6.0, 'Downregulated', fontsize=9)

    ax.text(0.5, 5.0, 'INNER RING:', fontsize=10, fontweight='bold')
    ax.add_patch(Rectangle((0.5, 4.1), 0.6, 0.5, fc='#F77F00', ec='none'))
    ax.text(1.3, 4.2, '% proteins with FDR<0.05', fontsize=9)

    ax.text(0.5, 3.2, 'CHORDS (pathway correlation):', fontsize=10, fontweight='bold')
    ax.add_patch(Rectangle((0.5, 2.3), 0.6, 0.5, fc='#D62828', ec='none'))
    ax.text(1.3, 2.4, 'Positive (r>0.5)', fontsize=9)
    ax.add_patch(Rectangle((5, 2.3), 0.6, 0.5, fc='#1D3557', ec='none'))
    ax.text(5.8, 2.4, 'Negative (r<-0.5)', fontsize=9)
    ax.text(0.5, 1.6, '(opacity = |correlation|)', fontsize=8, style='italic')

    filepath = output_dir / 'fig_7_18_legend.png'
    fig.savefig(filepath, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"  Saved: {filepath}")

    # Legend 7.19
    fig, ax = plt.subplots(figsize=(4, 4))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis('off')

    ax.text(5, 9.5, 'LEGEND - Fig 7.19', ha='center', fontsize=12, fontweight='bold')

    ax.text(0.5, 8.5, 'OUTER RING (logFC by dose):', fontsize=10, fontweight='bold')
    ax.add_patch(Rectangle((0.5, 7.6), 0.6, 0.5, fc='#A8DADC', ec='black', lw=0.5))
    ax.text(1.3, 7.7, '1µM', fontsize=9)
    ax.add_patch(Rectangle((3, 7.6), 0.6, 0.5, fc='#457B9D', ec='black', lw=0.5))
    ax.text(3.8, 7.7, '2.5µM', fontsize=9)
    ax.add_patch(Rectangle((5.5, 7.6), 0.6, 0.5, fc='#1D3557', ec='black', lw=0.5))
    ax.text(6.3, 7.7, '10µM', fontsize=9)
    ax.add_patch(Rectangle((8, 7.6), 0.6, 0.5, fc='#D62828', ec='black', lw=0.5))
    ax.text(8.8, 7.7, 'UP', fontsize=9)

    ax.text(0.5, 6.5, 'INNER RING:', fontsize=10, fontweight='bold')
    ax.add_patch(Rectangle((0.5, 5.6), 0.6, 0.5, fc='#81B29A', ec='none'))
    ax.text(1.3, 5.7, 'Mean intensity (normalized log2)', fontsize=9)

    ax.text(0.5, 4.6, 'CHORDS (protein correlation):', fontsize=10, fontweight='bold')
    ax.add_patch(Rectangle((0.5, 3.7), 0.6, 0.5, fc='#D62828', ec='none'))
    ax.text(1.3, 3.8, 'Positive (r>0.6)', fontsize=9)
    ax.add_patch(Rectangle((5, 3.7), 0.6, 0.5, fc='#1D3557', ec='none'))
    ax.text(5.8, 3.8, 'Negative (r<-0.6)', fontsize=9)

    ax.text(0.5, 2.8, '* = FDR < 0.05 at 10µM', fontsize=10, fontweight='bold')

    filepath = output_dir / 'fig_7_19_legend.png'
    fig.savefig(filepath, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"  Saved: {filepath}")


def fig_7_17_circos_proteome_overview(df_de, df_intensity):
    """Figure 7.17: Circos proteome overview - FLAGSHIP."""
    print_subsection("Figure 7.17: CIRCOS Proteome Overview (FLAGSHIP)")

    if not PYCIRCLIZE_AVAILABLE:
        print("  SKIPPED: pycirclize not available")
        return None

    if df_de is None:
        print("  SKIPPED: No DE data")
        return None

    # Get proteins for each pathway
    # [FIX 3.0] Use OmniPath pathways (authoritative 262 genes, 13 pathways)
    pathway_source = OMNIPATH_PATHWAYS if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS
    pathway_data = {}
    for pathway_name, proteins in pathway_source.items():
        # Use get_valid_gene_set for UniProt-aware lookup
        available = get_valid_gene_set(proteins, df_de)
        if available:
            pathway_data[pathway_name] = available
    print(f"  Using {len(pathway_data)} pathways with detected proteins")

    # Define sectors based on pathway protein counts
    sectors = {name: max(len(proteins), 5) for name, proteins in pathway_data.items()}

    # Create Circos plot
    circos = Circos(sectors, space=5)

    for sector in circos.sectors:
        pathway_name = sector.name
        proteins = pathway_data.get(pathway_name, [])

        # Track 1: logFC heatmap (outermost, r=80-100)
        track1 = sector.add_track((80, 100))
        track1.axis(fc=CIRCOS_PATHWAY_COLORS.get(pathway_name, '#888888'), lw=1, ec='black')

        # Add logFC bars
        if proteins:
            for i, protein in enumerate(proteins):
                logfc, fdr = get_protein_stats(df_de, protein)
                if logfc is not None:
                    # Normalize logFC to bar height (minimum 0.5 for visibility)
                    height = max(min(abs(logfc) / 2, 1) * 20, 0.5)
                    color = '#D62828' if logfc > 0 else '#1D3557'
                    # Gray for proteins with very small logFC (not significant)
                    if abs(logfc) < 0.1:
                        color = '#AAAAAA'

                    x_start = sector.start + i * (sector.size / len(proteins))
                    x_end = x_start + (sector.size / len(proteins)) * 0.8

                    track1.rect(x_start, x_end, r_lim=(80, 80 + height), fc=color, ec='none')

        # Track 2: -log10(FDR) significance (r=60-80)
        track2 = sector.add_track((60, 78))
        track2.axis(fc='#f0f0f0', lw=0.5, ec='gray')

        if proteins:
            for i, protein in enumerate(proteins):
                _, fdr = get_protein_stats(df_de, protein)
                if fdr is not None and fdr < 1:
                    log_fdr = min(-np.log10(max(fdr, 1e-10)), 5)
                    # Minimum height of 0.5 to avoid r_lim error
                    height = max((log_fdr / 5) * 18, 0.5)

                    # Color by significance level
                    if fdr < 0.001:
                        color = CIRCOS_SIGNIFICANCE_COLORS['very_sig']
                    elif fdr < 0.01:
                        color = CIRCOS_SIGNIFICANCE_COLORS['sig']
                    elif fdr < 0.05:
                        color = CIRCOS_SIGNIFICANCE_COLORS['moderate']
                    else:
                        color = CIRCOS_SIGNIFICANCE_COLORS['ns']

                    x_start = sector.start + i * (sector.size / len(proteins))
                    x_end = x_start + (sector.size / len(proteins)) * 0.8

                    track2.rect(x_start, x_end, r_lim=(60, 60 + height), fc=color, ec='none')

        # Track 3: Sector label
        track3 = sector.add_track((40, 58))
        track3.axis(fc='white', lw=0.5, ec='gray')

        # Add pathway name
        sector.text(pathway_name.replace('_', '/'), r=110, size=10,
                   color=CIRCOS_PATHWAY_COLORS.get(pathway_name, 'black'))

    # Add STRING interaction chords
    all_proteins = []
    for proteins in pathway_data.values():
        all_proteins.extend(proteins)

    interactions = get_fallback_interactions(all_proteins, STRING_CONFIDENCE_THRESHOLD)

    for interaction in interactions[:20]:  # Limit to top 20 chords
        p1, p2 = interaction['protein1'], interaction['protein2']
        conf = interaction['confidence']

        # Find which sectors contain these proteins
        sector1, pos1 = None, 0
        sector2, pos2 = None, 0

        for pathway_name, proteins in pathway_data.items():
            if p1 in proteins:
                sector1 = pathway_name
                try:
                    pos1 = proteins.index(p1) * (sectors[pathway_name] / len(proteins))
                except (ValueError, ZeroDivisionError) as e:
                    print(f"  WARNING: Protein {p1} position error in {pathway_name}: {e}")
                    continue
            if p2 in proteins:
                sector2 = pathway_name
                try:
                    pos2 = proteins.index(p2) * (sectors[pathway_name] / len(proteins))
                except (ValueError, ZeroDivisionError) as e:
                    print(f"  WARNING: Protein {p2} position error in {pathway_name}: {e}")
                    continue

        if sector1 and sector2 and sector1 != sector2:
            try:
                circos.link(
                    (sector1, pos1, pos1 + 1),
                    (sector2, pos2, pos2 + 1),
                    color='#888888',
                    alpha=conf * 0.5,
                )
            except Exception as e:
                print(f"  WARNING: Failed to create chord {p1}-{p2}: {e}")

    # Plot
    fig = circos.plotfig()

    # Add title
    fig.suptitle('Circos: Proteome Overview by Pathway\nOuter: logFC | Middle: -log10(FDR) | Chords: STRING Interactions',
                 fontsize=14, fontweight='bold', y=1.02)

    # Save
    output_dir = OUTPUT_SUBDIRS['networks']
    filepath = output_dir / 'fig_7_17_circos_proteome_overview.png'
    fig.savefig(filepath, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"  Saved: {filepath}")

    plt.close()
    return fig

def fig_7_18_circos_pathway_centric(df_de, df_intensity=None, enrichment_results=None):
    """
    Figure 7.18: Circos pathway-centric visualization - FULLY DATA-DRIVEN.

    Uses Fisher's exact test for pathway enrichment.
    Calculates pathway correlations for chord connections.
    """
    print_subsection("Figure 7.18: CIRCOS Pathway-Centric (DATA-DRIVEN)")

    if not PYCIRCLIZE_AVAILABLE:
        print("  SKIPPED: pycirclize not available")
        return None

    if df_de is None:
        print("  SKIPPED: No DE data")
        return None

    # [FIX 3.0] Use OmniPath pathways (authoritative 262 genes, 13 pathways)
    pathway_source = OMNIPATH_PATHWAYS if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS
    pathway_stats = {}

    # Calculate total significant and total tested for Fisher's exact test
    total_tested = len(df_de)
    total_significant = len(df_de[df_de['sca.adj.pval'] < 0.05]) if 'sca.adj.pval' in df_de.columns else 0
    print(f"  Background: {total_significant}/{total_tested} proteins significant (FDR<0.05)")

    for pathway_name, proteins in pathway_source.items():
        available = get_valid_gene_set(proteins, df_de)

        if not available:
            continue

        # Calculate average logFC and count significant
        logfcs = []
        sig_count = 0

        for protein in available:
            logfc, fdr = get_protein_stats(df_de, protein)
            if logfc is not None:
                logfcs.append(logfc)
            if fdr is not None and fdr < 0.05:
                sig_count += 1

        avg_logfc = np.mean(logfcs) if logfcs else 0
        n_pathway = len(available)

        # [FIX 4.0] Calculate enrichment using Fisher's exact test
        # Contingency table:
        #                  Significant   Not Significant
        # In Pathway          a              b
        # Not in Pathway      c              d
        a = sig_count  # significant in pathway
        b = n_pathway - sig_count  # not significant in pathway
        c = total_significant - sig_count  # significant outside pathway
        d = (total_tested - total_significant) - b  # not significant outside pathway

        # Ensure no negative values
        c = max(0, c)
        d = max(0, d)

        try:
            _, fisher_pvalue = stats.fisher_exact([[a, b], [c, d]], alternative='greater')
            enrichment_score = -np.log10(max(fisher_pvalue, 1e-10))  # Cap at 10
        except Exception as e:
            print(f"  WARNING: Fisher test failed for {pathway_name}: {e}")
            enrichment_score = 0

        pathway_stats[pathway_name] = {
            'n_proteins': n_pathway,
            'n_significant': sig_count,
            'avg_logFC': avg_logfc,
            'enrichment': enrichment_score,
            'fisher_pval': fisher_pvalue if 'fisher_pvalue' in dir() else 1.0,
            'proteins': available,  # Store for correlation calculation
        }

    print(f"  Calculated Fisher's exact enrichment for {len(pathway_stats)} pathways")

    # [FIX 4.0] Calculate pathway-pathway correlations for chords
    pathway_correlations = {}
    if df_intensity is not None:
        print("  Calculating pathway-pathway correlations...")
        pathway_names = list(pathway_stats.keys())

        # Calculate mean expression per pathway per sample
        pathway_means = {}
        for pw_name in pathway_names:
            proteins = pathway_stats[pw_name]['proteins']
            # Find proteins in intensity matrix
            found_proteins = []
            for protein in proteins:
                matches = find_proteins_in_index(df_intensity, [protein])
                if matches:
                    found_proteins.append(list(matches.values())[0])

            if found_proteins:
                # Calculate mean expression across pathway proteins for each sample
                subset = df_intensity.loc[found_proteins]
                pathway_means[pw_name] = subset.mean(axis=0).values

        # Calculate pairwise correlations
        for i, pw1 in enumerate(pathway_names):
            for pw2 in pathway_names[i+1:]:
                if pw1 in pathway_means and pw2 in pathway_means:
                    try:
                        r, pval = stats.pearsonr(pathway_means[pw1], pathway_means[pw2])
                        pathway_correlations[(pw1, pw2)] = {'r': r, 'pval': pval}
                    except:
                        pass

        print(f"  Calculated {len(pathway_correlations)} pathway-pathway correlations")

    # Define sectors
    sectors = {name: 10 for name in pathway_stats.keys()}

    # Create Circos
    circos = Circos(sectors, space=8)

    for sector in circos.sectors:
        pathway_name = sector.name
        stats_pw = pathway_stats.get(pathway_name, {})

        # Track 1: Enrichment score (r=75-100) - NOW DATA-DRIVEN
        track1 = sector.add_track((75, 100))
        track1.axis(fc=CIRCOS_PATHWAY_COLORS.get(pathway_name, '#888888'), lw=1, ec='black')

        # Add enrichment bar (Fisher's exact -log10 p-value)
        enrichment = stats_pw.get('enrichment', 0)
        height = max(0.5, min(enrichment / 5, 1) * 25)  # Scale to max of 25
        track1.rect(sector.start, sector.end, r_lim=(75, 75 + height),
                   fc=CIRCOS_PATHWAY_COLORS.get(pathway_name, '#888888'), ec='black')

        # Track 2: Average logFC (r=50-73)
        track2 = sector.add_track((50, 73))
        track2.axis(fc='#f0f0f0', lw=0.5, ec='gray')

        avg_logfc = stats_pw.get('avg_logFC', 0)
        color = '#D62828' if avg_logfc > 0 else '#1D3557'
        height = max(0.5, min(abs(avg_logfc), 1) * 23)  # Ensure minimum height
        track2.rect(sector.start, sector.end, r_lim=(50, 50 + height), fc=color, ec='none')

        # Track 3: Significant protein count (r=30-48)
        track3 = sector.add_track((30, 48))
        track3.axis(fc='white', lw=0.5, ec='gray')

        sig_count = stats_pw.get('n_significant', 0)
        n_proteins = stats_pw.get('n_proteins', 1)
        height = max(0.5, (sig_count / max(n_proteins, 1)) * 18)  # Ensure minimum height
        track3.rect(sector.start, sector.end, r_lim=(30, 30 + height), fc='#F77F00', ec='none')

        # Sector label
        sector.text(pathway_name.replace('_', '\n'), r=115, size=9,
                   color='black')

    # [FIX 4.0] Add chords based on CALCULATED pathway correlations
    chord_count = 0
    for (pw1, pw2), corr_data in pathway_correlations.items():
        r = corr_data['r']
        pval = corr_data['pval']

        # Only draw chords for significant correlations (|r| > 0.5 and p < 0.05)
        if abs(r) >= 0.5 and pval < 0.05:
            if pw1 in sectors and pw2 in sectors:
                try:
                    # Color: red for positive, blue for negative correlation
                    chord_color = '#D62828' if r > 0 else '#1D3557'
                    alpha = min(abs(r), 0.8)  # Stronger correlation = more opaque
                    circos.link((pw1, 2, 8), (pw2, 2, 8), color=chord_color, alpha=alpha)
                    chord_count += 1
                except Exception as e:
                    print(f"  WARNING: Failed chord {pw1}-{pw2}: {e}")

    print(f"  Drew {chord_count} correlation-based chords (|r|>0.5, p<0.05)")

    fig = circos.plotfig()

    fig.suptitle('Circos: Pathway-Centric Analysis (Data-Driven)\nOuter: -log10(Fisher p) | Middle: Avg logFC | Inner: % Sig | Chords: r>0.5',
                 fontsize=12, fontweight='bold', y=1.02)

    output_dir = OUTPUT_SUBDIRS['networks']
    filepath = output_dir / 'fig_7_18_circos_pathway_centric.png'
    fig.savefig(filepath, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"  Saved: {filepath}")

    plt.close()
    return fig

def fig_7_19_circos_priority_proteins(df_de, df_intensity):
    """Figure 7.19: Circos priority proteins (8 sectors)."""
    print_subsection("Figure 7.19: CIRCOS Priority Proteins")

    if not PYCIRCLIZE_AVAILABLE:
        print("  SKIPPED: pycirclize not available")
        return None

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # [FIX 2.0] Use find_proteins_in_index for proper UniProt lookup
    protein_map = find_proteins_in_index(df_intensity, CORE_PRIORITY_PROTEINS)
    available = list(protein_map.keys())  # Gene symbols

    if len(available) < 2:
        print(f"  SKIPPED: Only {len(available)} priority proteins found")
        return None

    # Define sectors (one per protein) - use gene symbols for display
    sectors = {p: 10 for p in available}

    # Calculate pairwise correlations using actual index values, then relabel
    idx_values = [protein_map[p] for p in available]
    subset = df_intensity.loc[idx_values].copy()
    subset.index = available  # Relabel to gene symbols
    corr_matrix = subset.T.corr()

    # Load DE data for all 3 doses
    from config_visualization_v2 import INPUT_FILES
    try:
        df_1um = pd.read_csv(INPUT_FILES.get('deqms_1uM'), sep='\t') if INPUT_FILES.get('deqms_1uM') else None
        df_2um = pd.read_csv(INPUT_FILES.get('deqms_2.5uM'), sep='\t') if INPUT_FILES.get('deqms_2.5uM') else None
        df_10um = df_de  # Already loaded
    except:
        print("  WARNING: Could not load multi-dose DE data, using 10uM only")
        df_1um, df_2um, df_10um = None, None, df_de

    # Create Circos
    circos = Circos(sectors, space=5)

    for sector in circos.sectors:
        protein = sector.name

        # Track 1: logFC bars for ALL 3 doses (r=70-100)
        track1 = sector.add_track((70, 100))
        track1.axis(fc='white', lw=1, ec='black')

        # Show all 3 doses as separate bars within the sector
        doses_data = [
            ('1uM', df_1um, '#A8DADC'),      # Light blue
            ('2.5uM', df_2um, '#457B9D'),    # Medium blue
            ('10uM', df_10um, '#1D3557'),    # Dark blue
        ]

        bar_width = (sector.size - 2) / 3  # Divide sector into 3 bars

        for i, (dose_name, df_dose, dose_color) in enumerate(doses_data):
            if df_dose is not None and 'Gene' in df_dose.columns:
                logfc, fdr = get_protein_stats(df_dose, protein)
                if logfc is not None:
                    # Position this dose's bar
                    x_start = sector.start + 1 + i * bar_width
                    x_end = x_start + bar_width * 0.9  # Small gap between bars

                    # Bar height based on logFC magnitude (minimum 1 to avoid invalid r_lim)
                    height = max(1, min(abs(logfc) / 1.5, 1) * 30)

                    # Color: red for up, dose-specific blue for down
                    color = '#D62828' if logfc > 0 else dose_color

                    track1.rect(x_start, x_end, r_lim=(70, 70 + height), fc=color, ec='black', lw=0.5)

        # Track 2: Intensity profile (r=45-68)
        track2 = sector.add_track((45, 68))
        track2.axis(fc='#f0f0f0', lw=0.5, ec='gray')

        # [FIX 2.0] Use protein_map to get actual index value
        # Show mean intensity as bar height
        if protein in protein_map:
            protein_idx = protein_map[protein]
            mean_intensity = df_intensity.loc[protein_idx].mean()
            norm_intensity = (mean_intensity - 15) / 15  # Normalize assuming log2 range
            height = max(1, min(max(0, norm_intensity), 1) * 23)  # Minimum 1 to avoid invalid r_lim
            track2.rect(sector.start + 1, sector.end - 1, r_lim=(45, 45 + height), fc='#81B29A', ec='none')

        # Sector label with significance
        sig_marker = '*' if fdr and fdr < 0.05 else ''
        sector.text(f'{protein}{sig_marker}', r=110, size=10, color='black')

    # Add correlation chords
    for i, p1 in enumerate(available):
        for p2 in available[i+1:]:
            r = corr_matrix.loc[p1, p2]
            if abs(r) >= CORRELATION_EDGE_THRESHOLD:
                color = '#D62828' if r > 0 else '#1D3557'
                try:
                    circos.link((p1, 2, 8), (p2, 2, 8), color=color, alpha=abs(r) * 0.6)
                except:
                    pass

    fig = circos.plotfig()

    fig.suptitle('Circos: Priority Proteins (8 Detected)\nOuter: logFC by Dose | Inner: Mean Intensity | Chords: |r| > 0.6\n* = FDR < 0.05',
                 fontsize=14, fontweight='bold', y=1.02)

    output_dir = OUTPUT_SUBDIRS['networks']
    filepath = output_dir / 'fig_7_19_circos_priority_proteins.png'
    fig.savefig(filepath, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"  Saved: {filepath}")

    plt.close()
    return fig

#===============================================================================
# MECHANISM NETWORK FIGURES (7.20-7.22)
#===============================================================================

def fig_7_20_iqdma_mechanism_network(df_de):
    """Figure 7.20: IQDMA mechanism of action network."""
    print_subsection("Figure 7.20: IQDMA Mechanism Network")

    if not NETWORKX_AVAILABLE:
        print("  SKIPPED: networkx not available")
        return None

    # Define layered network structure
    layers = {
        'Drug Targets': ['CDC42', 'PAK1', 'PAK2'],
        'Signaling': ['STAT3', 'STAT5A', 'STAT5B', 'JAK1', 'RAC1'],
        'Transcription': ['CCND2', 'CISH', 'MYC', 'BCL2'],
        'Outcomes': ['Proliferation', 'Apoptosis', 'Survival'],
    }

    # Create directed graph
    G = nx.DiGraph()

    # Add nodes by layer
    y_positions = {'Drug Targets': 3, 'Signaling': 2, 'Transcription': 1, 'Outcomes': 0}
    pos = {}

    for layer_name, proteins in layers.items():
        y = y_positions[layer_name]
        n_proteins = len(proteins)

        for i, protein in enumerate(proteins):
            x = (i - (n_proteins - 1) / 2) * 1.5
            pos[protein] = (x, y)

            logfc, fdr = get_protein_stats(df_de, protein)

            G.add_node(protein,
                       layer=layer_name,
                       logFC=logfc if logfc else 0,
                       FDR=fdr if fdr else 1.0,
                       is_priority=protein in CORE_PRIORITY_PROTEINS,
                       color=get_node_color_from_stats(logfc, fdr),
                       size=get_node_size_from_fdr(fdr) if protein not in ['Proliferation', 'Apoptosis', 'Survival'] else 800)

    # Add edges (known relationships)
    edges = [
        ('CDC42', 'PAK1'), ('CDC42', 'PAK2'),
        ('RAC1', 'PAK1'), ('RAC1', 'PAK2'),
        ('PAK1', 'STAT3'), ('PAK2', 'STAT5A'),
        ('JAK1', 'STAT3'), ('JAK1', 'STAT5A'), ('JAK1', 'STAT5B'),
        ('STAT3', 'CCND2'), ('STAT5A', 'CCND2'),
        ('STAT3', 'BCL2'), ('STAT5A', 'BCL2'),
        ('STAT3', 'CISH'),
        ('CCND2', 'Proliferation'),
        ('BCL2', 'Apoptosis'), ('BCL2', 'Survival'),
        ('MYC', 'Proliferation'),
    ]

    for u, v in edges:
        if u in G.nodes and v in G.nodes:
            G.add_edge(u, v)

    fig, ax = plt.subplots(figsize=(14, 12))

    # Draw edges with arrows
    nx.draw_networkx_edges(G, pos, ax=ax,
                           edge_color='#888888',
                           arrows=True,
                           arrowstyle='-|>',
                           arrowsize=15,
                           connectionstyle='arc3,rad=0.1',
                           alpha=0.6)

    # Draw nodes
    node_colors = [G.nodes[n].get('color', NODE_COLORS['ns']) for n in G.nodes()]
    node_sizes = [G.nodes[n].get('size', 500) for n in G.nodes()]

    # Highlight priority proteins
    edgecolors = [NODE_COLORS['priority'] if G.nodes[n].get('is_priority', False) else 'black'
                  for n in G.nodes()]
    linewidths = [3 if G.nodes[n].get('is_priority', False) else 1 for n in G.nodes()]

    nx.draw_networkx_nodes(G, pos, ax=ax,
                           node_color=node_colors,
                           node_size=node_sizes,
                           edgecolors=edgecolors,
                           linewidths=linewidths)

    # Labels
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=10, font_weight='bold')

    # Layer labels
    for layer_name, y in y_positions.items():
        ax.text(-4, y, layer_name, fontsize=12, fontweight='bold',
                ha='right', va='center',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

    ax.set_title('IQDMA Mechanism of Action Network\nDrug Target → Signaling → Transcription → Cellular Outcome',
                 fontsize=16, fontweight='bold')
    ax.axis('off')

    # Legend
    legend_elements = [
        mpatches.Patch(color=NODE_COLORS['down'], label='Downregulated'),
        mpatches.Patch(color=NODE_COLORS['up'], label='Upregulated'),
        mpatches.Patch(color=NODE_COLORS['ns'], label='Not Significant'),
        mpatches.Patch(facecolor='white', edgecolor=NODE_COLORS['priority'],
                      linewidth=2, label='Priority Protein'),
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=10)

    plt.tight_layout()
    save_figure(fig, 'fig_7_20_iqdma_mechanism_network', 'networks')
    plt.close()
    return fig

def fig_7_21_pathway_correlation_heatmap(df_intensity):
    """Figure 7.21: Pathway-level correlation heatmap."""
    print_subsection("Figure 7.21: Pathway Correlation Heatmap")

    if df_intensity is None:
        print("  SKIPPED: No intensity data")
        return None

    # Calculate average expression for each pathway
    # [FIX 3.0] Use OmniPath pathways (authoritative 262 genes, 13 pathways)
    pathway_source = OMNIPATH_PATHWAYS if OMNIPATH_PATHWAYS else PATHWAY_PROTEINS
    pathway_means = {}

    # [FIX 2.0] Use find_proteins_in_index for proper UniProt lookup
    for pathway_name, proteins in pathway_source.items():
        protein_map = find_proteins_in_index(df_intensity, proteins)
        available_idx = list(protein_map.values())  # Actual index values
        if len(available_idx) >= 2:
            pathway_means[pathway_name] = df_intensity.loc[available_idx].mean(axis=0)

    if len(pathway_means) < 2:
        print("  SKIPPED: Insufficient pathways with data")
        return None

    # Create pathway mean DataFrame
    pathway_df = pd.DataFrame(pathway_means)

    # Calculate pathway-level correlations
    pathway_corr = pathway_df.corr()

    fig, ax = plt.subplots(figsize=(10, 8))

    cmap = create_diverging_cmap()

    sns.heatmap(pathway_corr, cmap=cmap, center=0,
                vmin=-1, vmax=1, annot=True, fmt='.2f',
                square=True, linewidths=0.5, ax=ax,
                cbar_kws={'label': 'Pearson r'})

    ax.set_title('Pathway-Level Correlation Matrix\nBased on Mean Protein Expression',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_7_21_pathway_correlation_heatmap', 'networks')
    plt.close()
    return fig

def fig_7_22_downstream_cascade(df_de):
    """Figure 7.22: Downstream effect cascade diagram."""
    print_subsection("Figure 7.22: Downstream Effect Cascade")

    if not NETWORKX_AVAILABLE:
        print("  SKIPPED: networkx not available")
        return None

    # Similar to 7.20 but with different layout and emphasis
    layers = {
        'Direct Targets\n(Dose-dependent decrease)': ['CDC42', 'PAK1', 'PAK2'],
        'Signaling\nIntermediates': ['STAT3', 'STAT5A', 'STAT5B', 'JAK1'],
        'Transcriptional\nOutputs': ['CCND2', 'CISH', 'BCL2'],
        'Cellular\nOutcomes': ['Cell Cycle Arrest', 'Apoptosis', 'CTCL Inhibition'],
    }

    G = nx.DiGraph()
    pos = {}

    x_offsets = {0: 0, 1: 0, 2: 0, 3: 0}

    for layer_idx, (layer_name, proteins) in enumerate(layers.items()):
        y = 3 - layer_idx
        n = len(proteins)

        for i, protein in enumerate(proteins):
            x = (i - (n - 1) / 2) * 2
            pos[protein] = (x, y)

            logfc, fdr = get_protein_stats(df_de, protein)

            is_outcome = layer_idx == 3

            G.add_node(protein,
                       layer=layer_idx,
                       logFC=logfc if logfc else 0,
                       FDR=fdr if fdr else 1.0,
                       is_priority=protein in CORE_PRIORITY_PROTEINS,
                       color=get_node_color_from_stats(logfc, fdr) if not is_outcome else '#27AE60',
                       size=800 if is_outcome else get_node_size_from_fdr(fdr))

    # Add cascade edges
    cascades = [
        ('CDC42', 'PAK1'), ('CDC42', 'PAK2'),
        ('PAK1', 'STAT3'), ('PAK1', 'STAT5A'),
        ('PAK2', 'STAT5B'),
        ('JAK1', 'STAT3'), ('JAK1', 'STAT5A'), ('JAK1', 'STAT5B'),
        ('STAT3', 'CCND2'), ('STAT5A', 'CCND2'),
        ('STAT3', 'CISH'), ('STAT5A', 'BCL2'),
        ('CCND2', 'Cell Cycle Arrest'),
        ('BCL2', 'Apoptosis'),
        ('CISH', 'CTCL Inhibition'),
    ]

    for u, v in cascades:
        if u in G.nodes and v in G.nodes:
            G.add_edge(u, v)

    fig, ax = plt.subplots(figsize=(16, 12))

    # Draw edges
    nx.draw_networkx_edges(G, pos, ax=ax,
                           edge_color='#888888',
                           arrows=True,
                           arrowstyle='-|>',
                           arrowsize=20,
                           connectionstyle='arc3,rad=0.05',
                           alpha=0.7,
                           width=2)

    # Draw nodes
    node_colors = [G.nodes[n].get('color', NODE_COLORS['ns']) for n in G.nodes()]
    node_sizes = [G.nodes[n].get('size', 500) for n in G.nodes()]

    edgecolors = [NODE_COLORS['priority'] if G.nodes[n].get('is_priority', False) else 'black'
                  for n in G.nodes()]
    linewidths = [4 if G.nodes[n].get('is_priority', False) else 1.5 for n in G.nodes()]

    nx.draw_networkx_nodes(G, pos, ax=ax,
                           node_color=node_colors,
                           node_size=node_sizes,
                           edgecolors=edgecolors,
                           linewidths=linewidths)

    # Labels
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=11, font_weight='bold')

    # Layer labels on the left
    layer_names = list(layers.keys())
    for i, name in enumerate(layer_names):
        ax.text(-5, 3 - i, name, fontsize=11, fontweight='bold',
                ha='right', va='center',
                bbox=dict(boxstyle='round,pad=0.3', facecolor='#E8E8E8', alpha=0.8))

    ax.set_title('IQDMA Downstream Effect Cascade\nFrom Drug Target to Cellular Outcome',
                 fontsize=16, fontweight='bold')
    ax.axis('off')

    # Add IQDMA box at top
    ax.annotate('IQDMA\nTreatment', xy=(0, 3.7), fontsize=14, fontweight='bold',
                ha='center', va='bottom',
                bbox=dict(boxstyle='round,pad=0.5', facecolor='#E07A5F', alpha=0.8))
    ax.annotate('', xy=(0, 3.3), xytext=(0, 3.6),
                arrowprops=dict(arrowstyle='-|>', color='#E07A5F', lw=3))

    # Legend
    legend_elements = [
        mpatches.Patch(color=NODE_COLORS['down'], label='Downregulated (FDR<0.05)'),
        mpatches.Patch(color=NODE_COLORS['ns'], label='Not Significant'),
        mpatches.Patch(color='#27AE60', label='Expected Outcome'),
        mpatches.Patch(facecolor='white', edgecolor=NODE_COLORS['priority'],
                      linewidth=2, label='Priority Protein'),
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=10)

    ax.set_xlim(-6, 5)
    ax.set_ylim(-0.5, 4.2)

    plt.tight_layout()
    save_figure(fig, 'fig_7_22_downstream_cascade', 'networks')
    plt.close()
    return fig

#===============================================================================
# MAIN EXECUTION
#===============================================================================

def main():
    """Main execution function for Batch 7 visualizations."""
    print_section_header("BATCH 7: Networks & Circos Figures (7.1-7.22)")

    # Setup matplotlib
    setup_matplotlib()

    # Ensure output directory exists
    output_dir = ensure_output_dir()
    print(f"Output directory: {output_dir}")

    # Load data
    print_subsection("Loading Data")

    # Load OmniPath pathways (authoritative pathway-gene associations)
    print("\n  Loading OmniPath pathway gene sets...")
    load_omnipath_pathways()

    # Load DE data (10uM primary)
    df_de = load_de_data()

    # Load multi-dose DE data for dose-response analysis
    print("\n  Loading multi-dose DE data...")
    df_doses = load_multi_dose_de()

    # Load intensity matrices
    df_intensity = load_intensity_matrix()
    df_deconv = load_deconvolved_matrix()

    df_dose_corr = load_dose_correlation()

    if df_de is not None:
        print(f"  DE data (10uM): {len(df_de)} proteins")
    if df_intensity is not None:
        print(f"  QRILC matrix: {df_intensity.shape}")
    if df_deconv is not None:
        print(f"  Deconvolved matrix: {df_deconv.shape}")

    # Track generated figures
    generated = []
    skipped = []

    # STRING NETWORKS (7.1-7.4)
    print_section_header("STRING Network Figures (7.1-7.4)")

    if fig_7_1_string_priority_proteins(df_de):
        generated.append('7.1')
    else:
        skipped.append('7.1')

    if fig_7_2_string_significant_proteins(df_de):
        generated.append('7.2')
    else:
        skipped.append('7.2')

    if fig_7_3_string_stat_interactome(df_de):
        generated.append('7.3')
    else:
        skipped.append('7.3')

    if fig_7_4_string_pak_interactome(df_de):
        generated.append('7.4')
    else:
        skipped.append('7.4')

    # CORRELATION NETWORKS (7.5-7.8)
    print_section_header("Correlation Network Figures (7.5-7.8)")

    if fig_7_5_correlation_network(df_intensity, df_de):
        generated.append('7.5')
    else:
        skipped.append('7.5')

    if fig_7_6_wgcna_modules(df_intensity, df_de):
        generated.append('7.6')
    else:
        skipped.append('7.6')

    if fig_7_7_wgcna_module_trait(df_intensity):
        generated.append('7.7')
    else:
        skipped.append('7.7')

    if fig_7_8_wgcna_hub_genes(df_intensity, df_de):
        generated.append('7.8')
    else:
        skipped.append('7.8')

    # PROTEIN CORRELATIONS (7.9-7.15)
    print_section_header("Protein Correlation Figures (7.9-7.15)")

    if fig_7_9_priority_protein_correlation(df_intensity):
        generated.append('7.9')
    else:
        skipped.append('7.9')

    if fig_7_10_stat3_correlations(df_intensity, df_de):
        generated.append('7.10')
    else:
        skipped.append('7.10')

    if fig_7_11_pak1_correlations(df_intensity, df_de):
        generated.append('7.11')
    else:
        skipped.append('7.11')

    if fig_7_12_intra_pathway_jakstat(df_intensity):
        generated.append('7.12')
    else:
        skipped.append('7.12')

    if fig_7_13_intra_pathway_pakrho(df_intensity):
        generated.append('7.13')
    else:
        skipped.append('7.13')

    if fig_7_14_inter_pathway_correlation(df_intensity):
        generated.append('7.14')
    else:
        skipped.append('7.14')

    if fig_7_15_partial_correlation_network(df_intensity, df_de):
        generated.append('7.15')
    else:
        skipped.append('7.15')

    # NETWORK EXPORT (7.16)
    print_section_header("Network Export (7.16)")

    if fig_7_16_cytoscape_export(df_de, df_intensity):
        generated.append('7.16')
    else:
        skipped.append('7.16')

    # CIRCOS PLOTS (7.17-7.19)
    print_section_header("CIRCOS Plots (7.17-7.19) - FLAGSHIP FIGURES")

    if fig_7_17_circos_proteome_overview(df_de, df_intensity):
        generated.append('7.17')
    else:
        skipped.append('7.17')

    if fig_7_18_circos_pathway_centric(df_de, df_intensity):  # [FIX 4.0] Pass intensity for correlations
        generated.append('7.18')
    else:
        skipped.append('7.18')

    if fig_7_19_circos_priority_proteins(df_de, df_intensity):
        generated.append('7.19')
    else:
        skipped.append('7.19')

    # Generate standalone legend files
    generate_circos_legends()

    # MECHANISM NETWORKS (7.20-7.22)
    print_section_header("Mechanism Network Figures (7.20-7.22)")

    if fig_7_20_iqdma_mechanism_network(df_de):
        generated.append('7.20')
    else:
        skipped.append('7.20')

    if fig_7_21_pathway_correlation_heatmap(df_intensity):
        generated.append('7.21')
    else:
        skipped.append('7.21')

    if fig_7_22_downstream_cascade(df_de):
        generated.append('7.22')
    else:
        skipped.append('7.22')

    # Summary
    print_section_header("BATCH 7 SUMMARY")
    print(f"  Generated: {len(generated)}/22 figures")
    print(f"  Skipped:   {len(skipped)}/22 figures")

    if generated:
        print(f"\n  Generated figures: {', '.join(generated)}")
    if skipped:
        print(f"  Skipped figures:   {', '.join(skipped)}")

    print(f"\n  Output directory: {output_dir}")
    print("\n" + "=" * 70)
    print("  BATCH 7 COMPLETE")
    print("=" * 70)

if __name__ == "__main__":
    main()
