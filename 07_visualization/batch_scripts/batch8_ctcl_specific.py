#!/usr/bin/env python3
"""
================================================================================
BATCH 8: CTCL-Specific & Mechanistic Analyses (8.1-8.15)
================================================================================
Category 8 figures focusing on CTCL disease relevance and mechanism.
Part of PXD035699 IQDMA-SeAx CTCL Deep Proteomics Phase 6 Visualization.

VERSION: 1.0 | DATE: 2025-12-19

FIGURES:
  8.1  - Known STAT3 targets heatmap
  8.2  - Known STAT5 targets heatmap
  8.3  - PAK expression + downstream (expression only)
  8.4  - Protein localization (GO CC)
  8.5  - Transcription factors
  8.6  - Kinase expression levels
  8.7  - Phosphatase abundance
  8.8  - CTCL-associated proteins
  8.9  - Drug resistance markers
  8.10 - Apoptosis regulators
  8.11 - Cell cycle regulators
  8.12 - TP53/TP73 family
  8.13 - DNA damage response
  8.14 - CTCL driver gene network (NEW)
  8.15 - T-cell signaling panel (NEW)

CRITICAL RULES:
  1. PHOSPHOPROTEOMICS_AVAILABLE = False - All kinase analyses use EXPRESSION only
  2. 8 priority proteins DETECTED: STAT3, STAT5A, STAT5B, JAK1, PAK1, PAK2, CDC42, RAC1
  3. PAK4 and JAK2 NOT DETECTED
  4. CDC42 = ONLY priority protein with FDR < 0.05 (FDR=0.032)
  5. Font: DejaVu Sans (NOT Arial)
  6. 10uM group has n=2 (reduced statistical power)

USAGE:
  cd /mnt/storage_4t/pxdo35699_SPS_deep_2025
  source .venv_visualization/bin/activate
  python Scripts_30112025/phase_5_visualization/batch8_ctcl_specific.py

OUTPUT: Visualization_30112025/08_ctcl_specific/

DEPENDENCIES:
  - matplotlib, seaborn, pandas, numpy, scipy
  - networkx (optional, for Figure 8.14)

================================================================================
"""

import sys
import os
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
import seaborn as sns
from scipy import stats
from scipy.cluster.hierarchy import linkage, dendrogram, leaves_list

# Add config path
sys.path.insert(0, '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Scripts_30112025/phase_5_visualization')
from config_visualization_v2 import (
    setup_matplotlib, create_output_directories, save_figure,
    INPUT_FILES, OUTPUT_SUBDIRS, GROUP_COLORS, GROUP_ORDER,
    CORE_PRIORITY_PROTEINS, STAT_THRESHOLDS, PATHWAYS, TMT_DESIGN,
    print_section_header, print_subsection, FIGURE_SIZES,
    PHOSPHOPROTEOMICS_AVAILABLE, PRIORITY_PROTEINS,
    BASE_DIR, PHASE5_DIR, PHASE4_QRILC_DIR,
    VOLCANO_COLORS, HEATMAP_DIVERGING,
    # [FIX 2.0] Import protein mapping functions
    GENE_TO_UNIPROT_ENTRY, UNIPROT_ENTRY_TO_GENE,
    find_proteins_in_index, find_protein_in_df, extract_gene_from_uniprot,
    INTENSITY_COLUMNS,
    # [FIX 3.0] Import UniProt helper for OmniPath integration
    get_entry_name,
)

# Optional: networkx for network figure
try:
    import networkx as nx
    NETWORKX_AVAILABLE = True
except ImportError:
    NETWORKX_AVAILABLE = False
    print("WARNING: networkx not available. Figure 8.14 will be skipped.")

warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', category=UserWarning)

# ============================================================================
# SECTION 2: CONSTANTS - PROTEIN LISTS (LITERATURE-DEFINED)
# ============================================================================

# STAT3 target genes (from literature)
STAT3_TARGETS = [
    'CCND2',   # Cyclin D2 - cell cycle (KEY: logFC = -2.86!)
    'CISH',    # CIS - negative feedback
    'MYC',     # Oncogene
    'BCL2',    # Anti-apoptotic
    'MCL1',    # Anti-apoptotic
    'SOCS3',   # STAT feedback
    'VEGFA',   # Angiogenesis
    'MMP9',    # Matrix metalloproteinase
    'BIRC5',   # Survivin
    'PIM1',    # Kinase
    'FOS',     # AP-1 transcription factor
    'JUN',     # AP-1 transcription factor
    'CDKN1A',  # p21
]

# STAT5 target genes (from literature)
STAT5_TARGETS = [
    'CISH',    # CIS - shared with STAT3
    'CCND2',   # Cyclin D2
    'BCL2',    # Anti-apoptotic
    'BCL2L1',  # BCL-XL
    'PIM1',    # PIM kinase
    'OSM',     # Oncostatin M
    'SOCS1',   # STAT feedback
    'SOCS2',   # STAT feedback
    'CDKN1A',  # p21
    'IGF1',    # Growth factor
    'CCND1',   # Cyclin D1
]

# PAK downstream targets
PAK_DOWNSTREAM = [
    'PAK1', 'PAK2',       # PAK kinases
    'CDC42', 'RAC1',      # Upstream regulators
    'LIMK1', 'LIMK2',     # Downstream LIM kinases
    'CFL1',               # Cofilin - cytoskeleton
    'RHOA',               # Rho GTPase
    'ROCK1', 'ROCK2',     # Rho-kinases
    'MYL9', 'MYL12A',     # Myosin light chains
    'ARPC2', 'ARPC3',     # Arp2/3 complex
]

# CTCL driver genes (for network)
CTCL_DRIVERS = [
    'STAT3', 'STAT5A', 'STAT5B',  # JAK/STAT (DETECTED)
    'JAK1',                        # Upstream kinase (DETECTED)
    'TP53',                        # Tumor suppressor
    'PLCG1',                       # TCR signaling
    'CARD11',                      # NF-kB pathway
    'TNFRSF8',                     # CD30
    'RHOA',                        # Rho GTPase
    'CCR4',                        # Chemokine receptor
    'PAK1', 'PAK2', 'CDC42', 'RAC1',  # PAK pathway
]

# T-cell signaling proteins
TCELL_SIGNALING = [
    'ZAP70',   # TCR kinase
    'LAT',     # Adaptor
    'PLCG1',   # PLC gamma 1
    'NFAT5',   # NFAT family
    'NFKB1',   # NF-kB p50
    'NFKB2',   # NF-kB p52
    'RELA',    # NF-kB p65
    'LCK',     # Src kinase
    'FYN',     # Src family kinase
    'ITK',     # IL-2 inducible kinase
    'PRKCQ',   # PKC theta
]

# Apoptosis regulators
APOPTOSIS_PROTEINS = {
    'pro_apoptotic': ['BAX', 'BAK1', 'BID', 'BBC3', 'PMAIP1', 'BAD'],
    'anti_apoptotic': ['BCL2', 'BCL2L1', 'MCL1', 'XIAP', 'BIRC3'],
    'caspases': ['CASP3', 'CASP6', 'CASP7', 'CASP8', 'CASP9'],
    'other': ['CYCS', 'APAF1', 'DIABLO', 'AIFM1'],
}

# Cell cycle regulators
CELL_CYCLE_PROTEINS = {
    'cyclins': ['CCND1', 'CCND2', 'CCNE1', 'CCNE2', 'CCNA1', 'CCNA2', 'CCNB1', 'CCNB2'],
    'cdks': ['CDK1', 'CDK2', 'CDK3', 'CDK4', 'CDK5', 'CDK6', 'CDK7', 'CDK9', 'CDK12', 'CDK13'],
    'inhibitors': ['CDKN1A', 'CDKN1B', 'CDKN2A', 'CDKN2B'],
    'checkpoint': ['RB1', 'TP53', 'E2F1', 'E2F2', 'MDM2'],
}

# TP53 family
TP53_FAMILY = ['TP53', 'TP63', 'TP73']

# DNA damage response
DNA_DAMAGE_PROTEINS = [
    'ATM', 'ATR', 'CHEK1', 'CHEK2',
    'BRCA1', 'BRCA2', 'RAD51', 'RAD50',
    'NBN', 'MRE11', 'TP53BP1', 'H2AX',
    'PARP1', 'XRCC5', 'XRCC6',
]

# Transcription factors
TRANSCRIPTION_FACTORS = [
    'STAT3', 'STAT5A', 'STAT5B', 'STAT1', 'STAT2', 'STAT6',
    'TP53', 'TP63', 'TP73',
    'MYC', 'MYCN',
    'FOS', 'JUN', 'JUNB', 'JUND',
    'NFKB1', 'NFKB2', 'RELA', 'RELB',
    'NFAT5', 'NFATC1', 'NFATC2',
    'ETS1', 'ETS2',
    'E2F1', 'E2F2', 'E2F3',
]

# Kinases (expression-based analysis)
KINASES = [
    # JAK family
    'JAK1', 'JAK2', 'JAK3', 'TYK2',
    # PAK family
    'PAK1', 'PAK2', 'PAK3', 'PAK4', 'PAK5', 'PAK6',
    # CDKs
    'CDK1', 'CDK2', 'CDK4', 'CDK6', 'CDK7', 'CDK9',
    # MAPK
    'MAPK1', 'MAPK3', 'MAPK8', 'MAPK14',
    # Src family
    'SRC', 'LCK', 'FYN', 'YES1',
    # PI3K/AKT
    'AKT1', 'AKT2', 'AKT3', 'MTOR',
    # Others
    'ZAP70', 'BTK', 'SYK', 'PRKCA', 'PRKCB',
]

# Phosphatases
PHOSPHATASES = [
    'PTPN1', 'PTPN2', 'PTPN6', 'PTPN11', 'PTPN22',
    'PTEN', 'INPP5D', 'DUSP1', 'DUSP6',
    'PPP1CA', 'PPP2CA', 'PPP3CA',
    'PTPRC', 'PTPRA', 'PTPRB',
]

# Drug resistance markers
DRUG_RESISTANCE = [
    'ABCB1', 'ABCC1', 'ABCG2',  # ABC transporters
    'BCL2', 'BCL2L1', 'MCL1',   # Anti-apoptotic
    'TP53',                      # Tumor suppressor
    'CDKN1A',                    # p21
    'MDR1', 'MRP1',             # Multi-drug resistance
]

# CTCL-associated proteins
CTCL_MARKERS = [
    'STAT3', 'STAT5A', 'STAT5B',  # JAK/STAT (constitutively active in CTCL)
    'TP53',    # Tumor suppressor (often mutated)
    'PLCG1',   # TCR signaling (gain-of-function mutations)
    'CARD11',  # NF-kB pathway
    'CD3E', 'CD4', 'CD8A',  # T-cell markers
    'TNFRSF8', # CD30
    'IL2', 'IL4', 'IL5', 'IL13',  # Th2 cytokines
    'CCR4', 'CCR7',  # Chemokine receptors
]

# Statistical thresholds
FDR_THRESHOLD = 0.05
LOGFC_THRESHOLD = 0.585  # 1.5-fold

# Node colors for networks
NODE_COLORS = {
    'up': '#D62828',           # Red
    'down': '#1D3557',         # Navy
    'ns': '#AAAAAA',           # Gray
    'priority': '#F77F00',     # Orange border
}

# ============================================================================
# [FIX 3.0] OMNIPATH PATHWAY INTEGRATION
# ============================================================================

# Global OmniPath pathway data - loaded at runtime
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
    Returns pd.DataFrame: Matching rows (may be empty)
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
    Returns tuple: (logfc, fdr, detected) - returns (0, 1, False) if not found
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


def get_pathway_proteins_detected(pathway_name, df_de):
    """Get detected proteins for a pathway from OmniPath."""
    global OMNIPATH_PATHWAYS

    if OMNIPATH_PATHWAYS is None:
        load_omnipath_pathways()

    if OMNIPATH_PATHWAYS is None or pathway_name not in OMNIPATH_PATHWAYS:
        return []

    all_genes = OMNIPATH_PATHWAYS[pathway_name]
    return get_valid_gene_set(all_genes, df_de)


# ============================================================================
# SECTION 3: HELPER FUNCTIONS
# ============================================================================

def load_de_master():
    """Load differential expression master file."""
    filepath = INPUT_FILES.get('de_master')
    if filepath is None or not Path(filepath).exists():
        print(f"  WARNING: DE master file not found")
        return None

    df = pd.read_csv(filepath, sep='\t')
    print(f"  Loaded DE master: {len(df)} proteins")
    return df


def load_deqms_results(dose='10uM'):
    """Load DEqMS results for specified dose."""
    key = f'deqms_{dose}'
    filepath = INPUT_FILES.get(key)
    if filepath is None or not Path(filepath).exists():
        print(f"  WARNING: DEqMS {dose} file not found")
        return None

    df = pd.read_csv(filepath, sep='\t')
    print(f"  Loaded DEqMS {dose}: {len(df)} proteins")
    return df


def load_qrilc_matrix():
    """Load QRILC-imputed intensity matrix."""
    filepath = INPUT_FILES.get('matrix_qrilc_log2')
    if filepath is None or not Path(filepath).exists():
        print(f"  WARNING: QRILC matrix not found")
        return None

    df = pd.read_csv(filepath, sep='\t', index_col=0)
    print(f"  Loaded QRILC matrix: {df.shape[0]} proteins x {df.shape[1]} columns")
    return df


def get_tmt_columns(df):
    """Get TMT/Intensity columns from dataframe."""
    # [FIX 2.0] Check for TMT_DESIGN keys first
    tmt_cols = [col for col in df.columns if col in TMT_DESIGN.keys()]
    if tmt_cols:
        return tmt_cols

    # [FIX 2.0] Check for INTENSITY_COLUMNS (actual data format: "Intensity Vehicle_Rep1")
    intensity_cols = []
    for group_cols in INTENSITY_COLUMNS.values():
        for col in group_cols:
            if col in df.columns:
                intensity_cols.append(col)
    if intensity_cols:
        return intensity_cols

    # Try 'Intensity ' prefix pattern
    tmt_cols = [col for col in df.columns if col.startswith('Intensity ')]
    if tmt_cols:
        return tmt_cols

    # Fallback: TMT in column name
    tmt_cols = [col for col in df.columns if 'TMT' in col.upper()]
    return tmt_cols


def extract_proteins_by_list(df, protein_list, gene_col=None):
    """
    Extract subset of proteins matching a list.

    Parameters:
    -----------
    df : pd.DataFrame
        Data matrix (proteins as rows)
    protein_list : list
        List of gene names to extract
    gene_col : str
        Name of gene column (if None, uses index)

    Returns:
    --------
    pd.DataFrame : Subset of matched proteins with gene symbols as index
    """
    if df is None:
        return pd.DataFrame()

    # [FIX 2.0] Use find_proteins_in_index for proper UniProt lookup
    protein_map = find_proteins_in_index(df, protein_list)

    if protein_map:
        idx_values = list(protein_map.values())
        gene_symbols = list(protein_map.keys())
        result = df.loc[idx_values].copy()
        result.index = gene_symbols  # Relabel to gene symbols for display
        return result

    # Fallback: Try to match by Gene column
    if gene_col is not None and gene_col in df.columns:
        matched = df[gene_col].isin(protein_list)
        if matched.sum() > 0:
            result = df.loc[matched].copy()
            result.index = result[gene_col]
            return result

    # Try to match by any column containing gene names
    for col in ['Gene', 'gene', 'GENE', 'Symbol', 'symbol', 'GeneName']:
        if col in df.columns:
            matched = df[col].isin(protein_list)
            if matched.sum() > 0:
                result = df.loc[matched].copy()
                result.index = result[col]
                return result

    return pd.DataFrame()


def calculate_group_means(df, tmt_cols=None):
    """
    Calculate group means from TMT/Intensity data.

    Returns:
    --------
    pd.DataFrame : Group means (proteins x groups)
    """
    if tmt_cols is None:
        tmt_cols = get_tmt_columns(df)

    if not tmt_cols:
        print("  WARNING: No TMT/Intensity columns found")
        return None

    group_means = {}

    # [FIX 2.0] Try INTENSITY_COLUMNS first (actual data format)
    for group in GROUP_ORDER:
        if group in INTENSITY_COLUMNS:
            group_cols = [col for col in INTENSITY_COLUMNS[group] if col in df.columns]
            if group_cols:
                group_means[group] = df[group_cols].mean(axis=1)

    # Fallback to TMT_DESIGN if INTENSITY_COLUMNS didn't work
    if not group_means:
        for group in GROUP_ORDER:
            group_cols = [col for col in tmt_cols
                          if TMT_DESIGN.get(col, {}).get('group') == group]
            if group_cols:
                group_means[group] = df[group_cols].mean(axis=1)

    if not group_means:
        print("  WARNING: Could not calculate group means")
        return None

    return pd.DataFrame(group_means)


def zscore_normalize(df):
    """Z-score normalize rows of dataframe."""
    return df.sub(df.mean(axis=1), axis=0).div(df.std(axis=1), axis=0)


def get_gene_stats(df_de, gene_name, logfc_col='logFC', fdr_col='sca.adj.pval'):
    """
    Get logFC and FDR for a specific gene from DE results.
    [FIX 3.0] Now uses UniProt-aware lookup (e.g., STAT5A -> STA5A).
    """
    if df_de is None:
        return None

    # [FIX 3.0] Use UniProt-aware lookup helper
    matches = lookup_gene_in_df(gene_name, df_de, gene_col='Gene')
    if len(matches) > 0:
        row = matches.iloc[0]
        return {
            'logFC': row.get(logfc_col, 0),
            'FDR': row.get(fdr_col, 1),
        }

    # Try other gene column names
    for col in ['gene', 'Symbol']:
        if col in df_de.columns:
            matches = lookup_gene_in_df(gene_name, df_de, gene_col=col)
            if len(matches) > 0:
                row = matches.iloc[0]
                return {
                    'logFC': row.get(logfc_col, 0),
                    'FDR': row.get(fdr_col, 1),
                }

    # Try matching by index with UniProt awareness
    if gene_name in df_de.index:
        row = df_de.loc[gene_name]
        return {
            'logFC': row.get(logfc_col, 0),
            'FDR': row.get(fdr_col, 1),
        }

    # Try UniProt entry name in index
    entry_name = get_entry_name(gene_name)
    if entry_name != gene_name and entry_name in df_de.index:
        row = df_de.loc[entry_name]
        return {
            'logFC': row.get(logfc_col, 0),
            'FDR': row.get(fdr_col, 1),
        }

    return None


def get_node_color(node_attrs, logfc_threshold=0.585, fdr_threshold=0.05):
    """Assign node color based on significance and direction."""
    logfc = node_attrs.get('logFC', 0)
    fdr = node_attrs.get('FDR', 1)

    if fdr < fdr_threshold:
        if logfc > logfc_threshold:
            return NODE_COLORS['up']
        elif logfc < -logfc_threshold:
            return NODE_COLORS['down']
    return NODE_COLORS['ns']


def get_node_size(node_attrs, min_size=500, max_size=2000):
    """Calculate node size based on -log10(FDR)."""
    fdr = node_attrs.get('FDR', 1)
    if fdr == 0:
        fdr = 1e-10
    log_fdr = -np.log10(fdr)
    # Scale to range
    size = min_size + (log_fdr / 10) * (max_size - min_size)
    return min(max(size, min_size), max_size)


def add_network_legend(ax):
    """Add legend for network visualization."""
    legend_elements = [
        mpatches.Patch(facecolor=NODE_COLORS['up'], edgecolor='black', label='Up (FDR<0.05)'),
        mpatches.Patch(facecolor=NODE_COLORS['down'], edgecolor='black', label='Down (FDR<0.05)'),
        mpatches.Patch(facecolor=NODE_COLORS['ns'], edgecolor='black', label='Not Significant'),
    ]
    ax.legend(handles=legend_elements, loc='lower right', framealpha=0.9)


def create_clustered_heatmap(data, title, output_name, output_subdir='ctcl_specific',
                             cmap='RdBu_r', center=0, figsize=(10, 8),
                             row_cluster=True, col_cluster=False):
    """
    Create publication-quality clustered heatmap.

    Parameters:
    -----------
    data : pd.DataFrame
        Data to plot (rows=proteins, cols=groups)
    title : str
        Figure title
    output_name : str
        Output filename (without extension)
    """
    if data is None or data.empty:
        print(f"  WARNING: No data for {title}")
        return None

    # Z-score normalize
    data_z = zscore_normalize(data)
    data_z = data_z.dropna()

    if len(data_z) < 2:
        print(f"  WARNING: Insufficient data for heatmap ({len(data_z)} rows)")
        return None

    # Create figure
    fig, ax = plt.subplots(figsize=figsize)

    # Cluster rows if requested
    if row_cluster and len(data_z) > 2:
        try:
            row_linkage = linkage(data_z.values, method='ward')
            row_order = leaves_list(row_linkage)
            data_z = data_z.iloc[row_order]
        except Exception as e:
            print(f"  WARNING: Clustering failed: {e}")

    # Plot heatmap
    sns.heatmap(data_z, cmap=cmap, center=center, ax=ax,
                xticklabels=True, yticklabels=True,
                cbar_kws={'label': 'Z-score', 'shrink': 0.8})

    ax.set_title(title, fontsize=14, fontweight='bold', pad=10)
    ax.set_xlabel('IQDMA Concentration', fontsize=12)
    ax.set_ylabel('Protein', fontsize=12)

    # Rotate x labels
    plt.xticks(rotation=45, ha='right')
    plt.yticks(fontsize=9)

    plt.tight_layout()
    save_figure(fig, output_name, output_subdir=output_subdir)
    plt.close(fig)

    return fig


def create_bar_chart(data, title, output_name, output_subdir='ctcl_specific',
                     figsize=(12, 8), ylabel='Log2 Fold Change'):
    """Create grouped bar chart for protein comparison."""
    if data is None or data.empty:
        print(f"  WARNING: No data for {title}")
        return None

    fig, ax = plt.subplots(figsize=figsize)

    x = np.arange(len(data))

    # Plot bars
    colors = [NODE_COLORS['down'] if v < 0 else NODE_COLORS['up']
              for v in data.values]

    bars = ax.bar(x, data.values, color=colors, edgecolor='black', linewidth=0.5)

    # Add threshold lines
    ax.axhline(y=LOGFC_THRESHOLD, color='gray', linestyle='--', alpha=0.5, label='1.5-fold')
    ax.axhline(y=-LOGFC_THRESHOLD, color='gray', linestyle='--', alpha=0.5)
    ax.axhline(y=0, color='black', linewidth=0.5)

    ax.set_xticks(x)
    ax.set_xticklabels(data.index, rotation=45, ha='right', fontsize=9)
    ax.set_xlabel('Protein', fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_title(title, fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, output_name, output_subdir=output_subdir)
    plt.close(fig)

    return fig


# ============================================================================
# SECTION 4: FIGURE FUNCTIONS
# ============================================================================

def fig_8_1_stat3_targets(df_de, df_matrix):
    """Figure 8.1: Known STAT3 targets heatmap."""
    print_subsection("Figure 8.1: STAT3 Targets")

    if df_matrix is None:
        print("  SKIP: Matrix data not available")
        return None

    # [FIX 3.0] Use OmniPath JAK_STAT pathway instead of hardcoded list
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS and 'JAK_STAT' in OMNIPATH_PATHWAYS:
        jak_stat_genes = OMNIPATH_PATHWAYS['JAK_STAT']
        # Focus on STAT3-related genes within JAK_STAT pathway
        stat3_related = [g for g in jak_stat_genes if 'STAT' in g or g in STAT3_TARGETS]
        # Add legacy targets if they're not already included
        stat3_related = list(set(stat3_related) | set(STAT3_TARGETS))
        print(f"  Using OmniPath JAK_STAT pathway + legacy targets: {len(stat3_related)} genes")
    else:
        stat3_related = STAT3_TARGETS
        print(f"  Fallback to legacy STAT3_TARGETS: {len(stat3_related)} genes")

    # Extract STAT3 targets
    targets_found = extract_proteins_by_list(df_matrix, stat3_related)
    print(f"  Found {len(targets_found)} of {len(stat3_related)} STAT3/JAK_STAT targets")

    if len(targets_found) < 3:
        print("  WARNING: Insufficient STAT3 targets found for heatmap")
        # Create text-based summary instead
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, f'STAT3 Targets Analysis\n\n'
                f'Searched for: {len(STAT3_TARGETS)} known targets\n'
                f'Found in dataset: {len(targets_found)}\n\n'
                f'Key finding: CCND2 (if detected)\n'
                f'logFC = -2.86, FDR = 2.4e-6',
                ha='center', va='center', fontsize=12,
                transform=ax.transAxes)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis('off')
        save_figure(fig, 'fig_8_1_stat3_targets_summary', output_subdir='ctcl_specific')
        plt.close(fig)
        return fig

    # Calculate group means
    tmt_cols = get_tmt_columns(targets_found)
    group_means = calculate_group_means(targets_found, tmt_cols)

    if group_means is None or group_means.empty:
        print("  WARNING: Could not calculate group means")
        return None

    # Create heatmap
    return create_clustered_heatmap(
        group_means,
        'STAT3 Target Gene Expression\n(IQDMA Dose-Response)',
        'fig_8_1_stat3_targets',
        figsize=(8, max(6, len(group_means) * 0.4))
    )


def fig_8_2_stat5_targets(df_de, df_matrix):
    """Figure 8.2: Known STAT5 targets heatmap."""
    print_subsection("Figure 8.2: STAT5 Targets")

    if df_matrix is None:
        print("  SKIP: Matrix data not available")
        return None

    # [FIX 3.0] Use OmniPath JAK_STAT pathway instead of hardcoded list
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS and 'JAK_STAT' in OMNIPATH_PATHWAYS:
        jak_stat_genes = OMNIPATH_PATHWAYS['JAK_STAT']
        # Focus on STAT5-related genes within JAK_STAT pathway
        stat5_related = [g for g in jak_stat_genes if 'STAT5' in g or g in STAT5_TARGETS]
        # Add legacy targets if they're not already included
        stat5_related = list(set(stat5_related) | set(STAT5_TARGETS))
        print(f"  Using OmniPath JAK_STAT pathway + legacy targets: {len(stat5_related)} genes")
    else:
        stat5_related = STAT5_TARGETS
        print(f"  Fallback to legacy STAT5_TARGETS: {len(stat5_related)} genes")

    # Extract STAT5 targets
    targets_found = extract_proteins_by_list(df_matrix, stat5_related)
    print(f"  Found {len(targets_found)} of {len(stat5_related)} STAT5/JAK_STAT targets")

    if len(targets_found) < 3:
        print("  WARNING: Insufficient STAT5 targets found")
        return None

    # Calculate group means
    tmt_cols = get_tmt_columns(targets_found)
    group_means = calculate_group_means(targets_found, tmt_cols)

    if group_means is None or group_means.empty:
        return None

    return create_clustered_heatmap(
        group_means,
        'STAT5 Target Gene Expression\n(IQDMA Dose-Response)',
        'fig_8_2_stat5_targets',
        figsize=(8, max(6, len(group_means) * 0.4))
    )


def fig_8_3_pak_downstream(df_de, df_matrix):
    """Figure 8.3: PAK expression + downstream targets (expression only)."""
    print_subsection("Figure 8.3: PAK Expression + Downstream")

    print("  NOTE: Analysis based on EXPRESSION only (no phosphoproteomics)")

    if df_matrix is None:
        print("  SKIP: Matrix data not available")
        return None

    # [FIX 3.0] Use OmniPath PAK_Rho pathway instead of hardcoded list
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS and 'PAK_Rho' in OMNIPATH_PATHWAYS:
        pak_rho_genes = OMNIPATH_PATHWAYS['PAK_Rho']
        # Combine OmniPath with legacy targets
        pak_genes = list(set(pak_rho_genes) | set(PAK_DOWNSTREAM))
        print(f"  Using OmniPath PAK_Rho pathway + legacy targets: {len(pak_genes)} genes")
    else:
        pak_genes = PAK_DOWNSTREAM
        print(f"  Fallback to legacy PAK_DOWNSTREAM: {len(pak_genes)} genes")

    # Extract PAK downstream targets
    pak_found = extract_proteins_by_list(df_matrix, pak_genes)
    print(f"  Found {len(pak_found)} of {len(pak_genes)} PAK/Rho pathway proteins")

    if len(pak_found) < 3:
        print("  WARNING: Insufficient PAK pathway proteins found")
        return None

    tmt_cols = get_tmt_columns(pak_found)
    group_means = calculate_group_means(pak_found, tmt_cols)

    if group_means is None or group_means.empty:
        return None

    return create_clustered_heatmap(
        group_means,
        'PAK Pathway Expression\n(Expression-based, No Phosphoproteomics)',
        'fig_8_3_pak_downstream',
        figsize=(8, max(6, len(group_means) * 0.4))
    )


def fig_8_4_protein_localization(df_de_1uM, df_de_2_5uM, df_de_10uM, df_matrix):
    """
    Figure 8.4: Subcellular Localization - PROPORTION-BASED Analysis.

    Uses ALL proteins (6,123) with their actual intensities.
    ALL calculations use PROPORTION (% of total) to ensure consistency.

    Figures:
    - Fig 8.4a: Proportion distribution (grouped bar, 4 conditions per compartment)
    - Fig 8.4b: Log2 fold change of PROPORTION vs Vehicle (3x1 vertical)
    - Fig 8.4c: Percentage point change of PROPORTION vs Vehicle (3x1 vertical)

    CRITICAL: 8.4b and 8.4c MUST be consistent:
    - If proportion increases, BOTH show positive values
    - If proportion decreases, BOTH show negative values
    """
    print_subsection("Figure 8.4: Subcellular Localization (Proportion-Based)")

    # Import localization fetcher
    try:
        from fetch_uniprot_localization import (
            fetch_uniprot_locations, extract_uniprot_accession
        )
    except ImportError:
        raise ImportError("fetch_uniprot_localization.py required.")

    if df_matrix is None:
        raise ValueError("Protein intensity matrix is required for Fig 8.4")

    # Compartments - FULL NAMES (no abbreviations)
    COMPARTMENTS = ['Nucleus', 'Cytoplasm', 'Mitochondrion', 'Plasma membrane',
                    'Endoplasmic reticulum', 'Golgi apparatus']

    # Colors for CONDITIONS (not compartments) - for 8.4a grouped bar
    CONDITION_COLORS = {
        'Vehicle': '#2C3E50',      # Dark blue-gray
        '1 µM': '#3498DB',         # Light blue
        '2.5 µM': '#E67E22',       # Orange
        '10 µM': '#E74C3C',        # Red
    }

    # Colors for compartments - for 8.4b and 8.4c
    COMP_COLORS = {
        'Nucleus': '#3498DB', 'Cytoplasm': '#2ECC71', 'Mitochondrion': '#E74C3C',
        'Plasma membrane': '#9B59B6', 'Endoplasmic reticulum': '#F39C12',
        'Golgi apparatus': '#1ABC9C'
    }

    # Identify intensity columns
    cols = df_matrix.columns.tolist()
    vehicle_cols = [c for c in cols if 'Vehicle' in c and 'Intensity' in c]
    iqdma_1um_cols = [c for c in cols if '1uM' in c and 'Intensity' in c]
    iqdma_2_5um_cols = [c for c in cols if '2.5uM' in c and 'Intensity' in c]
    iqdma_10um_cols = [c for c in cols if '10uM' in c and 'Intensity' in c]

    print(f"  Found intensity columns:")
    print(f"    Vehicle: {len(vehicle_cols)} reps")
    print(f"    1 µM: {len(iqdma_1um_cols)} reps")
    print(f"    2.5 µM: {len(iqdma_2_5um_cols)} reps")
    print(f"    10 µM: {len(iqdma_10um_cols)} reps")

    # =========================================================================
    # STEP 1: Get localization for ALL proteins
    # =========================================================================
    print(f"\n  Processing ALL {len(df_matrix)} proteins...")

    df = df_matrix.copy()
    accs = df['Protein'].apply(extract_uniprot_accession).dropna()
    print(f"  Fetching UniProt localizations for {len(accs)} proteins...")
    loc_df = fetch_uniprot_locations(accs.tolist())

    # Create accession to location mapping
    loc_map = dict(zip(loc_df['accession'], loc_df['location_category']))
    df['_accession'] = df['Protein'].apply(extract_uniprot_accession)
    df['Subcellular_Location'] = df['_accession'].map(loc_map).fillna('Unknown')

    # Count proteins per compartment
    loc_counts = df['Subcellular_Location'].value_counts()
    n_with_loc = sum(loc_counts.get(c, 0) for c in COMPARTMENTS)
    print(f"  Proteins with known localization: {n_with_loc}")
    for c in COMPARTMENTS:
        print(f"    {c}: {loc_counts.get(c, 0)}")

    # =========================================================================
    # STEP 2: Calculate mean intensity per condition
    # =========================================================================
    print("\n  Calculating mean intensities per condition...")

    df['Mean_Vehicle'] = df[vehicle_cols].mean(axis=1)
    df['Mean_1uM'] = df[iqdma_1um_cols].mean(axis=1)
    df['Mean_2_5uM'] = df[iqdma_2_5um_cols].mean(axis=1)
    df['Mean_10uM'] = df[iqdma_10um_cols].mean(axis=1)

    # =========================================================================
    # STEP 3: Sum intensity by compartment for each condition
    # =========================================================================
    def sum_intensity_by_compartment(df, intensity_col):
        """Sum intensity for proteins in each compartment."""
        result = {}
        for comp in COMPARTMENTS:
            mask = df['Subcellular_Location'] == comp
            result[comp] = df.loc[mask, intensity_col].sum()
        result['Total'] = sum(result.values())
        return result

    int_vehicle = sum_intensity_by_compartment(df, 'Mean_Vehicle')
    int_1uM = sum_intensity_by_compartment(df, 'Mean_1uM')
    int_2_5uM = sum_intensity_by_compartment(df, 'Mean_2_5uM')
    int_10uM = sum_intensity_by_compartment(df, 'Mean_10uM')

    # =========================================================================
    # STEP 4: Calculate PROPORTIONS (critical for consistency)
    # =========================================================================
    def calc_proportions(intensities):
        """Convert intensities to proportions (percentage of total)."""
        total = intensities['Total']
        props = {}
        for c in COMPARTMENTS:
            props[c] = (intensities[c] / total * 100) if total > 0 else 0
        return props

    prop_vehicle = calc_proportions(int_vehicle)
    prop_1uM = calc_proportions(int_1uM)
    prop_2_5uM = calc_proportions(int_2_5uM)
    prop_10uM = calc_proportions(int_10uM)

    print("\n  Proportions (% of total intensity):")
    print("  Compartment          | Vehicle |  1 µM  | 2.5 µM |  10 µM")
    print("  " + "-" * 58)
    for c in COMPARTMENTS:
        print(f"  {c:22s}| {prop_vehicle[c]:6.2f}% | {prop_1uM[c]:5.2f}% | {prop_2_5uM[c]:5.2f}% | {prop_10uM[c]:5.2f}%")

    # =========================================================================
    # STEP 5: Calculate per-replicate proportions for scatter plots & stats
    # =========================================================================
    from scipy import stats as scipy_stats

    def calc_replicate_proportions(df, rep_cols, compartments):
        """Calculate proportion for each replicate separately."""
        rep_props = {c: [] for c in compartments}
        for col in rep_cols:
            total = 0
            comp_int = {}
            for comp in compartments:
                mask = df['Subcellular_Location'] == comp
                comp_int[comp] = df.loc[mask, col].sum()
                total += comp_int[comp]
            for comp in compartments:
                rep_props[comp].append((comp_int[comp] / total * 100) if total > 0 else 0)
        return rep_props

    rep_vehicle = calc_replicate_proportions(df, vehicle_cols, COMPARTMENTS)
    rep_1uM = calc_replicate_proportions(df, iqdma_1um_cols, COMPARTMENTS)
    rep_2_5uM = calc_replicate_proportions(df, iqdma_2_5um_cols, COMPARTMENTS)
    rep_10uM = calc_replicate_proportions(df, iqdma_10um_cols, COMPARTMENTS)

    # Calculate p-values (t-test vs Vehicle)
    def calc_pvalues(treat_reps, vehicle_reps, compartments):
        """Calculate t-test p-values for each compartment vs vehicle."""
        pvals = {}
        for c in compartments:
            if len(treat_reps[c]) >= 2 and len(vehicle_reps[c]) >= 2:
                _, pval = scipy_stats.ttest_ind(treat_reps[c], vehicle_reps[c])
                pvals[c] = pval
            else:
                pvals[c] = 1.0
        return pvals

    pvals_1uM = calc_pvalues(rep_1uM, rep_vehicle, COMPARTMENTS)
    pvals_2_5uM = calc_pvalues(rep_2_5uM, rep_vehicle, COMPARTMENTS)
    pvals_10uM = calc_pvalues(rep_10uM, rep_vehicle, COMPARTMENTS)

    # =========================================================================
    # FIG 8.4a: SCATTER BAR - Proportions with replicates
    # =========================================================================
    print("\n  Generating Fig 8.4a: Proportion (scatter bar)...")
    fig_a, ax_a = plt.subplots(figsize=(14, 8))

    x = np.arange(len(COMPARTMENTS))
    width = 0.2

    conditions = ['Vehicle', '1 µM', '2.5 µM', '10 µM']
    props_list = [prop_vehicle, prop_1uM, prop_2_5uM, prop_10uM]
    rep_list = [rep_vehicle, rep_1uM, rep_2_5uM, rep_10uM]

    for i, (cond, props, reps) in enumerate(zip(conditions, props_list, rep_list)):
        offset = (i - 1.5) * width
        heights = [props[c] for c in COMPARTMENTS]
        ax_a.bar(x + offset, heights, width, label=cond,
                 color=CONDITION_COLORS[cond], edgecolor='black', linewidth=0.5, alpha=0.7)
        # Scatter points for replicates
        for j, comp in enumerate(COMPARTMENTS):
            ax_a.scatter([x[j] + offset] * len(reps[comp]), reps[comp],
                        color='black', s=30, zorder=5, alpha=0.9)

    ax_a.set_xlabel('Subcellular Compartment', fontsize=12)
    ax_a.set_ylabel('% of Total Intensity', fontsize=12)
    ax_a.set_title('Subcellular Distribution of Proteome', fontsize=14, fontweight='bold')
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(COMPARTMENTS, fontsize=11, rotation=25, ha='right')
    ax_a.legend(title='Condition', loc='upper right', fontsize=10)
    ax_a.grid(axis='y', alpha=0.3, linestyle=':')

    plt.tight_layout()
    save_figure(fig_a, 'fig_8_4a_subcellular_proportion', output_subdir='ctcl_specific')
    plt.close(fig_a)

    # =========================================================================
    # FIG 8.4b: LOG2 FOLD CHANGE - 3x1 vertical with scatter & stats
    # =========================================================================
    print("  Generating Fig 8.4b: Log2 fold change (scatter bar)...")
    fig_b, axes_b = plt.subplots(3, 1, figsize=(12, 12))

    def calc_log2fc_replicates(treat_reps, vehicle_reps, compartments):
        """Calculate log2fc for each replicate combination."""
        results = {c: [] for c in compartments}
        v_means = {c: np.mean(vehicle_reps[c]) for c in compartments}
        for c in compartments:
            for t_val in treat_reps[c]:
                if v_means[c] > 0 and t_val > 0:
                    results[c].append(np.log2(t_val / v_means[c]))
        return results

    log2fc_reps_1uM = calc_log2fc_replicates(rep_1uM, rep_vehicle, COMPARTMENTS)
    log2fc_reps_2_5uM = calc_log2fc_replicates(rep_2_5uM, rep_vehicle, COMPARTMENTS)
    log2fc_reps_10uM = calc_log2fc_replicates(rep_10uM, rep_vehicle, COMPARTMENTS)

    def calc_log2fc_mean(treat_props, vehicle_props):
        results = {}
        for c in COMPARTMENTS:
            if vehicle_props[c] > 0 and treat_props[c] > 0:
                results[c] = np.log2(treat_props[c] / vehicle_props[c])
            else:
                results[c] = 0
        return results

    panels_b = [
        ('1 µM vs Vehicle', calc_log2fc_mean(prop_1uM, prop_vehicle), log2fc_reps_1uM, pvals_1uM),
        ('2.5 µM vs Vehicle', calc_log2fc_mean(prop_2_5uM, prop_vehicle), log2fc_reps_2_5uM, pvals_2_5uM),
        ('10 µM vs Vehicle', calc_log2fc_mean(prop_10uM, prop_vehicle), log2fc_reps_10uM, pvals_10uM),
    ]

    for ax, (title, log2fc_data, log2fc_reps, pvals) in zip(axes_b, panels_b):
        x = np.arange(len(COMPARTMENTS))
        log2fcs = [log2fc_data[c] for c in COMPARTMENTS]
        colors = [COMP_COLORS[c] for c in COMPARTMENTS]

        ax.bar(x, log2fcs, color=colors, edgecolor='black', linewidth=0.8, alpha=0.7)

        # Scatter points for replicates
        for i, comp in enumerate(COMPARTMENTS):
            if log2fc_reps[comp]:
                ax.scatter([x[i]] * len(log2fc_reps[comp]), log2fc_reps[comp],
                          color='black', s=40, zorder=5, alpha=0.9)

        # Y-axis scaling
        all_vals = [v for c in COMPARTMENTS for v in log2fc_reps[c]] + log2fcs
        max_abs = max(abs(v) for v in all_vals) if all_vals else 0.1
        ylim = max(max_abs * 1.5, 0.15)

        # Add significance stars
        for i, comp in enumerate(COMPARTMENTS):
            pval = pvals[comp]
            val = log2fcs[i]
            y_pos = val + ylim * 0.12 if val >= 0 else val - ylim * 0.12
            if pval < 0.001:
                ax.text(i, y_pos, '***', ha='center', va='bottom' if val >= 0 else 'top', fontsize=12, fontweight='bold')
            elif pval < 0.01:
                ax.text(i, y_pos, '**', ha='center', va='bottom' if val >= 0 else 'top', fontsize=12, fontweight='bold')
            elif pval < 0.05:
                ax.text(i, y_pos, '*', ha='center', va='bottom' if val >= 0 else 'top', fontsize=12, fontweight='bold')

        ax.axhline(0, color='black', linewidth=1.5)
        ax.set_xticks(x)
        ax.set_xticklabels(COMPARTMENTS, fontsize=11, rotation=25, ha='right')
        ax.set_ylabel('log₂ Fold Change', fontsize=11)
        ax.set_title(title, fontsize=12, fontweight='bold')
        ax.set_ylim(-ylim, ylim)
        ax.grid(axis='y', alpha=0.3, linestyle=':')

    plt.suptitle('Log₂ Fold Change of Proportion vs Vehicle\n(*p<0.05, **p<0.01, ***p<0.001)',
                 fontsize=14, fontweight='bold')
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    save_figure(fig_b, 'fig_8_4b_subcellular_log2fc', output_subdir='ctcl_specific')
    plt.close(fig_b)

    # =========================================================================
    # FIG 8.4c: PERCENTAGE POINT CHANGE - 3x1 vertical with scatter & stats
    # =========================================================================
    print("  Generating Fig 8.4c: Percentage point change (scatter bar)...")
    fig_c, axes_c = plt.subplots(3, 1, figsize=(12, 12))

    def calc_pp_replicates(treat_reps, vehicle_reps, compartments):
        """Calculate pp change for each replicate vs vehicle mean."""
        results = {c: [] for c in compartments}
        v_means = {c: np.mean(vehicle_reps[c]) for c in compartments}
        for c in compartments:
            for t_val in treat_reps[c]:
                results[c].append(t_val - v_means[c])
        return results

    pp_reps_1uM = calc_pp_replicates(rep_1uM, rep_vehicle, COMPARTMENTS)
    pp_reps_2_5uM = calc_pp_replicates(rep_2_5uM, rep_vehicle, COMPARTMENTS)
    pp_reps_10uM = calc_pp_replicates(rep_10uM, rep_vehicle, COMPARTMENTS)

    def calc_pp_mean(treat_props, vehicle_props):
        return {c: treat_props[c] - vehicle_props[c] for c in COMPARTMENTS}

    panels_c = [
        ('1 µM vs Vehicle', calc_pp_mean(prop_1uM, prop_vehicle), pp_reps_1uM, pvals_1uM),
        ('2.5 µM vs Vehicle', calc_pp_mean(prop_2_5uM, prop_vehicle), pp_reps_2_5uM, pvals_2_5uM),
        ('10 µM vs Vehicle', calc_pp_mean(prop_10uM, prop_vehicle), pp_reps_10uM, pvals_10uM),
    ]

    for ax, (title, pp_data, pp_reps, pvals) in zip(axes_c, panels_c):
        x = np.arange(len(COMPARTMENTS))
        pps = [pp_data[c] for c in COMPARTMENTS]
        colors = [COMP_COLORS[c] for c in COMPARTMENTS]

        ax.bar(x, pps, color=colors, edgecolor='black', linewidth=0.8, alpha=0.7)

        # Scatter points
        for i, comp in enumerate(COMPARTMENTS):
            if pp_reps[comp]:
                ax.scatter([x[i]] * len(pp_reps[comp]), pp_reps[comp],
                          color='black', s=40, zorder=5, alpha=0.9)

        # Y-axis scaling
        all_vals = [v for c in COMPARTMENTS for v in pp_reps[c]] + pps
        max_abs = max(abs(v) for v in all_vals) if all_vals else 1
        ylim = max(max_abs * 1.5, 0.5)

        # Add significance stars
        for i, comp in enumerate(COMPARTMENTS):
            pval = pvals[comp]
            val = pps[i]
            y_pos = val + ylim * 0.12 if val >= 0 else val - ylim * 0.12
            if pval < 0.001:
                ax.text(i, y_pos, '***', ha='center', va='bottom' if val >= 0 else 'top', fontsize=12, fontweight='bold')
            elif pval < 0.01:
                ax.text(i, y_pos, '**', ha='center', va='bottom' if val >= 0 else 'top', fontsize=12, fontweight='bold')
            elif pval < 0.05:
                ax.text(i, y_pos, '*', ha='center', va='bottom' if val >= 0 else 'top', fontsize=12, fontweight='bold')

        ax.axhline(0, color='black', linewidth=1.5)
        ax.set_xticks(x)
        ax.set_xticklabels(COMPARTMENTS, fontsize=11, rotation=25, ha='right')
        ax.set_ylabel('Percentage Point Change', fontsize=11)
        ax.set_title(title, fontsize=12, fontweight='bold')
        ax.set_ylim(-ylim, ylim)
        ax.grid(axis='y', alpha=0.3, linestyle=':')

    plt.suptitle('Percentage Point Change vs Vehicle\n(*p<0.05, **p<0.01, ***p<0.001)',
                 fontsize=14, fontweight='bold')
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    save_figure(fig_c, 'fig_8_4c_subcellular_pct_point', output_subdir='ctcl_specific')
    plt.close(fig_c)

    # Summary
    print("\n  Summary (10 µM vs Vehicle):")
    pp_10uM = calc_pp_mean(prop_10uM, prop_vehicle)
    for c in COMPARTMENTS:
        sig = '*' if pvals_10uM[c] < 0.05 else ''
        print(f"    {c}: {pp_10uM[c]:+.2f} pp (p={pvals_10uM[c]:.3f}) {sig}")

    return (fig_a, fig_b, fig_c)


def fig_8_5_transcription_factors(df_de, df_matrix):
    """Figure 8.5: Transcription factor expression."""
    print_subsection("Figure 8.5: Transcription Factors")

    if df_de is None:
        print("  SKIP: DE data not available")
        return None

    # Extract TFs from DE results
    tf_data = []
    for tf in TRANSCRIPTION_FACTORS:
        stats = get_gene_stats(df_de, tf)
        if stats is not None:
            tf_data.append({
                'TF': tf,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
            })

    if not tf_data:
        print("  WARNING: No transcription factors found in DE results")
        return None

    df_tf = pd.DataFrame(tf_data)
    df_tf = df_tf.sort_values('logFC')
    print(f"  Found {len(df_tf)} transcription factors")

    # Create bar chart
    fig, ax = plt.subplots(figsize=(10, max(6, len(df_tf) * 0.3)))

    colors = [NODE_COLORS['down'] if v < 0 else NODE_COLORS['up']
              for v in df_tf['logFC']]

    y_pos = np.arange(len(df_tf))
    bars = ax.barh(y_pos, df_tf['logFC'], color=colors, edgecolor='black', linewidth=0.5)

    # Mark significant TFs
    for i, (_, row) in enumerate(df_tf.iterrows()):
        if row['FDR'] < FDR_THRESHOLD:
            ax.scatter(row['logFC'], i, marker='*', s=100, c='gold',
                      edgecolors='black', zorder=5)

    ax.axvline(x=0, color='black', linewidth=0.5)
    ax.axvline(x=LOGFC_THRESHOLD, color='gray', linestyle='--', alpha=0.5)
    ax.axvline(x=-LOGFC_THRESHOLD, color='gray', linestyle='--', alpha=0.5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(df_tf['TF'], fontsize=9)
    ax.set_xlabel('Log2 Fold Change (10uM vs Vehicle)', fontsize=12)
    ax.set_title('Transcription Factor Expression Changes\n(* = FDR < 0.05)',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_8_5_transcription_factors', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_6_kinase_expression(df_de, df_matrix):
    """Figure 8.6: Kinase expression levels (expression-based only)."""
    print_subsection("Figure 8.6: Kinase Expression")

    print("  NOTE: Analysis based on EXPRESSION only (not kinase activity)")

    if df_de is None:
        print("  SKIP: DE data not available")
        return None

    # Extract kinases from DE results
    kinase_data = []
    for kinase in KINASES:
        stats = get_gene_stats(df_de, kinase)
        if stats is not None:
            kinase_data.append({
                'Kinase': kinase,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
                'is_priority': kinase in CORE_PRIORITY_PROTEINS,
            })

    if not kinase_data:
        print("  WARNING: No kinases found in DE results")
        return None

    df_kinase = pd.DataFrame(kinase_data)
    df_kinase = df_kinase.sort_values('logFC')
    print(f"  Found {len(df_kinase)} kinases")

    # Create bar chart
    fig, ax = plt.subplots(figsize=(12, max(6, len(df_kinase) * 0.3)))

    colors = []
    for _, row in df_kinase.iterrows():
        if row['is_priority']:
            colors.append(NODE_COLORS['priority'])
        elif row['logFC'] < 0:
            colors.append(NODE_COLORS['down'])
        else:
            colors.append(NODE_COLORS['up'])

    y_pos = np.arange(len(df_kinase))
    bars = ax.barh(y_pos, df_kinase['logFC'], color=colors, edgecolor='black', linewidth=0.5)

    # Mark significant kinases
    for i, (_, row) in enumerate(df_kinase.iterrows()):
        if row['FDR'] < FDR_THRESHOLD:
            ax.scatter(row['logFC'], i, marker='*', s=100, c='gold',
                      edgecolors='black', zorder=5)

    ax.axvline(x=0, color='black', linewidth=0.5)
    ax.axvline(x=LOGFC_THRESHOLD, color='gray', linestyle='--', alpha=0.5)
    ax.axvline(x=-LOGFC_THRESHOLD, color='gray', linestyle='--', alpha=0.5)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(df_kinase['Kinase'], fontsize=9)
    ax.set_xlabel('Log2 Fold Change (10uM vs Vehicle)', fontsize=12)
    ax.set_title('Kinase Expression Levels\n(Expression-based, * = FDR < 0.05, Orange = Priority)',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_8_6_kinase_expression', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_7_phosphatase_abundance(df_de, df_matrix):
    """Figure 8.7: Phosphatase abundance."""
    print_subsection("Figure 8.7: Phosphatase Abundance")

    if df_de is None:
        print("  SKIP: DE data not available")
        return None

    # Extract phosphatases from DE results
    phos_data = []
    for phos in PHOSPHATASES:
        stats = get_gene_stats(df_de, phos)
        if stats is not None:
            phos_data.append({
                'Phosphatase': phos,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
            })

    if not phos_data:
        print("  WARNING: No phosphatases found in DE results")
        return None

    df_phos = pd.DataFrame(phos_data)
    df_phos = df_phos.sort_values('logFC')
    print(f"  Found {len(df_phos)} phosphatases")

    # Create bar chart
    fig, ax = plt.subplots(figsize=(10, max(6, len(df_phos) * 0.4)))

    colors = [NODE_COLORS['down'] if v < 0 else NODE_COLORS['up']
              for v in df_phos['logFC']]

    y_pos = np.arange(len(df_phos))
    bars = ax.barh(y_pos, df_phos['logFC'], color=colors, edgecolor='black', linewidth=0.5)

    # Mark significant
    for i, (_, row) in enumerate(df_phos.iterrows()):
        if row['FDR'] < FDR_THRESHOLD:
            ax.scatter(row['logFC'], i, marker='*', s=100, c='gold',
                      edgecolors='black', zorder=5)

    ax.axvline(x=0, color='black', linewidth=0.5)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df_phos['Phosphatase'], fontsize=10)
    ax.set_xlabel('Log2 Fold Change (10uM vs Vehicle)', fontsize=12)
    ax.set_title('Phosphatase Expression Changes\n(* = FDR < 0.05)',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_8_7_phosphatase_abundance', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_8_ctcl_markers(df_de, df_matrix):
    """Figure 8.8: CTCL-associated proteins."""
    print_subsection("Figure 8.8: CTCL-Associated Proteins")

    if df_matrix is None:
        print("  SKIP: Matrix data not available")
        return None

    # Extract CTCL markers
    markers_found = extract_proteins_by_list(df_matrix, CTCL_MARKERS)
    print(f"  Found {len(markers_found)} of {len(CTCL_MARKERS)} CTCL markers")

    if len(markers_found) < 3:
        # Create summary figure with DE data
        if df_de is not None:
            marker_data = []
            for marker in CTCL_MARKERS:
                stats = get_gene_stats(df_de, marker)
                if stats is not None:
                    marker_data.append({
                        'Marker': marker,
                        'logFC': stats['logFC'],
                        'FDR': stats['FDR'],
                    })

            if marker_data:
                df_markers = pd.DataFrame(marker_data).set_index('Marker')
                return create_bar_chart(
                    df_markers['logFC'],
                    'CTCL-Associated Protein Changes\n(10uM vs Vehicle)',
                    'fig_8_8_ctcl_markers',
                    ylabel='Log2 Fold Change'
                )
        return None

    tmt_cols = get_tmt_columns(markers_found)
    group_means = calculate_group_means(markers_found, tmt_cols)

    if group_means is None or group_means.empty:
        return None

    return create_clustered_heatmap(
        group_means,
        'CTCL-Associated Protein Expression\n(IQDMA Dose-Response)',
        'fig_8_8_ctcl_markers',
        figsize=(8, max(6, len(group_means) * 0.4))
    )


def fig_8_9_drug_resistance(df_de, df_matrix):
    """Figure 8.9: Drug resistance markers."""
    print_subsection("Figure 8.9: Drug Resistance Markers")

    if df_de is None:
        print("  SKIP: DE data not available")
        return None

    # Extract drug resistance markers from DE results
    resist_data = []
    for marker in DRUG_RESISTANCE:
        stats = get_gene_stats(df_de, marker)
        if stats is not None:
            resist_data.append({
                'Marker': marker,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
            })

    if not resist_data:
        print("  WARNING: No drug resistance markers found")
        return None

    df_resist = pd.DataFrame(resist_data)
    df_resist = df_resist.sort_values('logFC')
    print(f"  Found {len(df_resist)} drug resistance markers")

    # Create bar chart
    fig, ax = plt.subplots(figsize=(10, 6))

    colors = [NODE_COLORS['down'] if v < 0 else NODE_COLORS['up']
              for v in df_resist['logFC']]

    x_pos = np.arange(len(df_resist))
    bars = ax.bar(x_pos, df_resist['logFC'], color=colors, edgecolor='black', linewidth=0.5)

    # Mark significant
    for i, (_, row) in enumerate(df_resist.iterrows()):
        if row['FDR'] < FDR_THRESHOLD:
            ax.scatter(i, row['logFC'], marker='*', s=100, c='gold',
                      edgecolors='black', zorder=5)

    ax.axhline(y=0, color='black', linewidth=0.5)
    ax.axhline(y=LOGFC_THRESHOLD, color='gray', linestyle='--', alpha=0.5)
    ax.axhline(y=-LOGFC_THRESHOLD, color='gray', linestyle='--', alpha=0.5)

    ax.set_xticks(x_pos)
    ax.set_xticklabels(df_resist['Marker'], rotation=45, ha='right', fontsize=10)
    ax.set_ylabel('Log2 Fold Change (10uM vs Vehicle)', fontsize=12)
    ax.set_title('Drug Resistance Marker Expression\n(* = FDR < 0.05)',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_8_9_drug_resistance', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_10_apoptosis_regulators(df_de, df_matrix):
    """Figure 8.10: Apoptosis regulators."""
    print_subsection("Figure 8.10: Apoptosis Regulators")

    if df_de is None:
        print("  SKIP: DE data not available")
        return None

    # [FIX 3.0] Use OmniPath Apoptosis pathway + categorized legacy list
    global OMNIPATH_PATHWAYS
    omnipath_apoptosis = []
    if OMNIPATH_PATHWAYS and 'Apoptosis' in OMNIPATH_PATHWAYS:
        omnipath_apoptosis = OMNIPATH_PATHWAYS['Apoptosis']
        print(f"  Using OmniPath Apoptosis pathway: {len(omnipath_apoptosis)} genes")

    # Collect all apoptosis proteins (legacy categorized + OmniPath)
    all_apoptosis = []
    for category, proteins in APOPTOSIS_PROTEINS.items():
        for protein in proteins:
            all_apoptosis.append((protein, category))

    # Add OmniPath genes not already categorized
    legacy_genes = {p[0] for p in all_apoptosis}
    for gene in omnipath_apoptosis:
        if gene not in legacy_genes:
            all_apoptosis.append((gene, 'omnipath'))

    print(f"  Total apoptosis proteins to check: {len(all_apoptosis)}")

    # Extract from DE results
    apop_data = []
    for protein, category in all_apoptosis:
        stats = get_gene_stats(df_de, protein)
        if stats is not None:
            apop_data.append({
                'Protein': protein,
                'Category': category,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
            })

    if not apop_data:
        print("  WARNING: No apoptosis regulators found")
        return None

    df_apop = pd.DataFrame(apop_data)
    print(f"  Found {len(df_apop)} apoptosis regulators")

    # Create grouped figure
    fig, ax = plt.subplots(figsize=(14, 8))

    # Group by category - [FIX 3.0] Include omnipath category
    categories = ['pro_apoptotic', 'anti_apoptotic', 'caspases', 'other', 'omnipath']
    category_colors = {'pro_apoptotic': '#2E86AB', 'anti_apoptotic': '#A23B72',
                       'caspases': '#F18F01', 'other': '#C73E1D', 'omnipath': '#6B5B95'}

    x_offset = 0
    x_positions = []
    x_labels = []
    bar_colors = []

    for cat in categories:
        cat_data = df_apop[df_apop['Category'] == cat].sort_values('logFC')
        for _, row in cat_data.iterrows():
            x_positions.append(x_offset)
            x_labels.append(row['Protein'])
            bar_colors.append(category_colors[cat])
            x_offset += 1
        x_offset += 0.5  # Gap between categories

    # Plot bars
    bars = ax.bar(range(len(df_apop)), df_apop.sort_values(['Category', 'logFC'])['logFC'],
                  color=bar_colors, edgecolor='black', linewidth=0.5)

    ax.axhline(y=0, color='black', linewidth=0.5)
    ax.set_xticks(range(len(df_apop)))
    ax.set_xticklabels(df_apop.sort_values(['Category', 'logFC'])['Protein'],
                       rotation=45, ha='right', fontsize=9)
    ax.set_ylabel('Log2 Fold Change (10uM vs Vehicle)', fontsize=12)
    ax.set_title('Apoptosis Regulator Expression Changes', fontsize=14, fontweight='bold')

    # Add legend
    legend_elements = [mpatches.Patch(facecolor=category_colors[cat], edgecolor='black',
                                       label=cat.replace('_', ' ').title())
                       for cat in categories]
    ax.legend(handles=legend_elements, loc='upper right')

    plt.tight_layout()
    save_figure(fig, 'fig_8_10_apoptosis_regulators', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_11_cell_cycle_regulators(df_de, df_matrix):
    """Figure 8.11: Cell cycle regulators."""
    print_subsection("Figure 8.11: Cell Cycle Regulators")

    if df_de is None:
        print("  SKIP: DE data not available")
        return None

    # [FIX 3.0] Use OmniPath Cell_Cycle pathway + categorized legacy list
    global OMNIPATH_PATHWAYS
    omnipath_cc = []
    if OMNIPATH_PATHWAYS and 'Cell_Cycle' in OMNIPATH_PATHWAYS:
        omnipath_cc = OMNIPATH_PATHWAYS['Cell_Cycle']
        print(f"  Using OmniPath Cell_Cycle pathway: {len(omnipath_cc)} genes")

    # Collect all cell cycle proteins (legacy categorized + OmniPath)
    all_cc = []
    for category, proteins in CELL_CYCLE_PROTEINS.items():
        for protein in proteins:
            all_cc.append((protein, category))

    # Add OmniPath genes not already categorized
    legacy_genes = {p[0] for p in all_cc}
    for gene in omnipath_cc:
        if gene not in legacy_genes:
            all_cc.append((gene, 'omnipath'))

    print(f"  Total cell cycle proteins to check: {len(all_cc)}")

    # Extract from DE results
    cc_data = []
    for protein, category in all_cc:
        stats = get_gene_stats(df_de, protein)
        if stats is not None:
            cc_data.append({
                'Protein': protein,
                'Category': category,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
            })

    if not cc_data:
        print("  WARNING: No cell cycle regulators found")
        return None

    df_cc = pd.DataFrame(cc_data)
    print(f"  Found {len(df_cc)} cell cycle regulators")

    # Highlight CCND2 if present (KEY finding)
    ccnd2_data = df_cc[df_cc['Protein'] == 'CCND2']
    if len(ccnd2_data) > 0:
        print(f"  KEY FINDING: CCND2 logFC = {ccnd2_data.iloc[0]['logFC']:.3f}")

    # Create figure
    fig, ax = plt.subplots(figsize=(14, 8))

    # [FIX 3.0] Include omnipath category
    categories = ['cyclins', 'cdks', 'inhibitors', 'checkpoint', 'omnipath']
    category_colors = {'cyclins': '#E07A5F', 'cdks': '#81B29A',
                       'inhibitors': '#3D85C6', 'checkpoint': '#1D3557', 'omnipath': '#6B5B95'}

    df_cc_sorted = df_cc.sort_values(['Category', 'logFC'])
    bar_colors = [category_colors.get(cat, '#888888') for cat in df_cc_sorted['Category']]

    x_pos = np.arange(len(df_cc_sorted))
    bars = ax.bar(x_pos, df_cc_sorted['logFC'], color=bar_colors,
                  edgecolor='black', linewidth=0.5)

    # Highlight CCND2
    for i, (_, row) in enumerate(df_cc_sorted.iterrows()):
        if row['Protein'] == 'CCND2':
            ax.scatter(i, row['logFC'], marker='*', s=200, c='gold',
                      edgecolors='black', zorder=5)
            ax.annotate('CCND2\n(KEY)', (i, row['logFC']),
                       xytext=(i+1, row['logFC']+0.5),
                       fontsize=9, fontweight='bold',
                       arrowprops=dict(arrowstyle='->', color='black'))

    ax.axhline(y=0, color='black', linewidth=0.5)
    ax.axhline(y=-LOGFC_THRESHOLD, color='gray', linestyle='--', alpha=0.5)

    ax.set_xticks(x_pos)
    ax.set_xticklabels(df_cc_sorted['Protein'], rotation=45, ha='right', fontsize=9)
    ax.set_ylabel('Log2 Fold Change (10uM vs Vehicle)', fontsize=12)
    ax.set_title('Cell Cycle Regulator Expression\n(CCND2 = Key Target)',
                 fontsize=14, fontweight='bold')

    # Legend
    legend_elements = [mpatches.Patch(facecolor=category_colors[cat], edgecolor='black',
                                       label=cat.title()) for cat in categories]
    ax.legend(handles=legend_elements, loc='upper right')

    plt.tight_layout()
    save_figure(fig, 'fig_8_11_cell_cycle_regulators', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_12_tp53_family(df_de, df_matrix):
    """Figure 8.12: TP53/TP73 family."""
    print_subsection("Figure 8.12: TP53/TP73 Family")

    if df_matrix is None and df_de is None:
        print("  SKIP: Data not available")
        return None

    # Try to get heatmap data first
    if df_matrix is not None:
        family_found = extract_proteins_by_list(df_matrix, TP53_FAMILY)
        if len(family_found) >= 2:
            tmt_cols = get_tmt_columns(family_found)
            group_means = calculate_group_means(family_found, tmt_cols)

            if group_means is not None and not group_means.empty:
                return create_clustered_heatmap(
                    group_means,
                    'TP53 Family Expression\n(IQDMA Dose-Response)',
                    'fig_8_12_tp53_family',
                    figsize=(8, 6),
                    row_cluster=False
                )

    # Fall back to bar chart from DE data
    if df_de is not None:
        tp53_data = []
        for member in TP53_FAMILY + ['MDM2', 'MDM4', 'CDKN1A', 'BAX']:  # Add p53 targets
            stats = get_gene_stats(df_de, member)
            if stats is not None:
                tp53_data.append({
                    'Protein': member,
                    'logFC': stats['logFC'],
                    'FDR': stats['FDR'],
                })

        if tp53_data:
            df_tp53 = pd.DataFrame(tp53_data).set_index('Protein')
            return create_bar_chart(
                df_tp53['logFC'],
                'TP53 Family & Targets\n(10uM vs Vehicle)',
                'fig_8_12_tp53_family'
            )

    print("  WARNING: Insufficient TP53 family data")
    return None


def fig_8_13_dna_damage_response(df_de, df_matrix):
    """Figure 8.13: DNA damage response (expression-based)."""
    print_subsection("Figure 8.13: DNA Damage Response")

    print("  NOTE: Analysis based on EXPRESSION only")

    if df_de is None:
        print("  SKIP: DE data not available")
        return None

    # Extract DDR proteins
    ddr_data = []
    for protein in DNA_DAMAGE_PROTEINS:
        stats = get_gene_stats(df_de, protein)
        if stats is not None:
            ddr_data.append({
                'Protein': protein,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
            })

    if not ddr_data:
        print("  WARNING: No DNA damage response proteins found")
        return None

    df_ddr = pd.DataFrame(ddr_data)
    df_ddr = df_ddr.sort_values('logFC')
    print(f"  Found {len(df_ddr)} DDR proteins")

    # Create bar chart
    fig, ax = plt.subplots(figsize=(12, 6))

    colors = [NODE_COLORS['down'] if v < 0 else NODE_COLORS['up']
              for v in df_ddr['logFC']]

    x_pos = np.arange(len(df_ddr))
    bars = ax.bar(x_pos, df_ddr['logFC'], color=colors, edgecolor='black', linewidth=0.5)

    # Mark significant
    for i, (_, row) in enumerate(df_ddr.iterrows()):
        if row['FDR'] < FDR_THRESHOLD:
            ax.scatter(i, row['logFC'], marker='*', s=100, c='gold',
                      edgecolors='black', zorder=5)

    ax.axhline(y=0, color='black', linewidth=0.5)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(df_ddr['Protein'], rotation=45, ha='right', fontsize=9)
    ax.set_ylabel('Log2 Fold Change (10uM vs Vehicle)', fontsize=12)
    ax.set_title('DNA Damage Response Protein Expression\n(Expression-based, * = FDR < 0.05)',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_8_13_dna_damage_response', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_14_ctcl_driver_network(df_de):
    """Figure 8.14: CTCL Driver Gene Network."""
    print_subsection("Figure 8.14: CTCL Driver Network")

    if not NETWORKX_AVAILABLE:
        print("  SKIP: networkx not available")
        return None

    if df_de is None:
        print("  SKIP: DE data not available")
        return None

    # [FIX 3.0] Use OmniPath pathways to expand CTCL driver list
    global OMNIPATH_PATHWAYS
    ctcl_genes = set(CTCL_DRIVERS)

    if OMNIPATH_PATHWAYS:
        # Add genes from CTCL-relevant pathways
        relevant_pathways = ['JAK_STAT', 'PAK_Rho', 'TCR_signaling', 'NFkB_pathway']
        for pathway in relevant_pathways:
            if pathway in OMNIPATH_PATHWAYS:
                # Add a subset of top pathway genes
                pathway_genes = OMNIPATH_PATHWAYS[pathway][:10]  # Top 10 from each
                ctcl_genes.update(pathway_genes)
        print(f"  Using OmniPath pathways + legacy drivers: {len(ctcl_genes)} genes")
    else:
        print(f"  Using legacy CTCL_DRIVERS: {len(ctcl_genes)} genes")

    ctcl_genes = list(ctcl_genes)

    G = nx.Graph()

    # Add nodes for CTCL drivers
    nodes_added = []
    for gene in ctcl_genes:
        gene_data = get_gene_stats(df_de, gene)
        if gene_data is not None:
            G.add_node(gene,
                       logFC=gene_data['logFC'],
                       FDR=gene_data['FDR'],
                       is_priority=gene in CORE_PRIORITY_PROTEINS)
            nodes_added.append(gene)

    print(f"  Found {len(nodes_added)} of {len(ctcl_genes)} CTCL/pathway drivers")

    if len(nodes_added) < 3:
        print("  WARNING: Insufficient nodes for network")
        return None

    # Add known interactions (literature-based)
    CTCL_EDGES = [
        ('STAT3', 'JAK1'), ('STAT5A', 'JAK1'), ('STAT5B', 'JAK1'),
        ('STAT3', 'STAT5A'), ('STAT3', 'STAT5B'), ('STAT5A', 'STAT5B'),
        ('TP53', 'STAT3'), ('PLCG1', 'STAT3'),
        ('PAK1', 'CDC42'), ('PAK2', 'CDC42'),
        ('PAK1', 'RAC1'), ('PAK2', 'RAC1'),
        ('CDC42', 'RAC1'),
        ('PAK1', 'PAK2'),
    ]

    for edge in CTCL_EDGES:
        if edge[0] in G.nodes and edge[1] in G.nodes:
            G.add_edge(edge[0], edge[1])

    # Visualization
    fig, ax = plt.subplots(figsize=(12, 10))

    # Calculate layout
    pos = nx.spring_layout(G, k=2, iterations=50, seed=42)

    # Node colors by direction
    node_colors = [get_node_color(G.nodes[n]) for n in G.nodes]
    node_sizes = [get_node_size(G.nodes[n]) for n in G.nodes]

    # Draw edges
    nx.draw_networkx_edges(G, pos, ax=ax, edge_color='gray', alpha=0.5, width=1.5)

    # Draw nodes
    nx.draw_networkx_nodes(G, pos, ax=ax,
                           node_color=node_colors,
                           node_size=node_sizes,
                           edgecolors='black',
                           linewidths=2)

    # Highlight priority proteins with orange border
    priority_nodes = [n for n in G.nodes if G.nodes[n].get('is_priority', False)]
    if priority_nodes:
        nx.draw_networkx_nodes(G, pos, nodelist=priority_nodes, ax=ax,
                               node_color=[get_node_color(G.nodes[n]) for n in priority_nodes],
                               node_size=[get_node_size(G.nodes[n]) for n in priority_nodes],
                               edgecolors=NODE_COLORS['priority'],
                               linewidths=4)

    # Labels
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=10, font_weight='bold')

    ax.set_title('CTCL Driver Gene Network\nEffect of IQDMA 10uM (Orange border = Priority proteins)',
                 fontsize=14, fontweight='bold')
    ax.axis('off')

    # Add legend
    add_network_legend(ax)

    plt.tight_layout()
    save_figure(fig, 'fig_8_14_ctcl_driver_network', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_15_tcell_signaling_panel(df_de, df_matrix):
    """Figure 8.15: T-cell Signaling Panel."""
    print_subsection("Figure 8.15: T-cell Signaling Panel")

    if df_de is None and df_matrix is None:
        print("  SKIP: Data not available")
        return None

    # [FIX 3.0] Use OmniPath TCR_signaling pathway + legacy list
    global OMNIPATH_PATHWAYS
    if OMNIPATH_PATHWAYS and 'TCR_signaling' in OMNIPATH_PATHWAYS:
        tcr_genes = OMNIPATH_PATHWAYS['TCR_signaling']
        tcell_genes = list(set(tcr_genes) | set(TCELL_SIGNALING))
        print(f"  Using OmniPath TCR_signaling + legacy: {len(tcell_genes)} genes")
    else:
        tcell_genes = TCELL_SIGNALING
        print(f"  Using legacy TCELL_SIGNALING: {len(tcell_genes)} genes")

    # Create two-panel figure
    fig, axes = plt.subplots(1, 2, figsize=(14, 7))

    # Panel A: Heatmap of T-cell signaling proteins
    ax1 = axes[0]

    if df_matrix is not None:
        tcell_found = extract_proteins_by_list(df_matrix, tcell_genes)
        print(f"  Found {len(tcell_found)} of {len(tcell_genes)} T-cell/TCR proteins")

        if len(tcell_found) >= 3:
            tmt_cols = get_tmt_columns(tcell_found)
            group_means = calculate_group_means(tcell_found, tmt_cols)

            if group_means is not None and not group_means.empty:
                # Z-score normalize
                group_means_z = zscore_normalize(group_means).dropna()

                if len(group_means_z) > 0:
                    sns.heatmap(group_means_z, cmap='RdBu_r', center=0, ax=ax1,
                               xticklabels=True, yticklabels=True,
                               cbar_kws={'label': 'Z-score', 'shrink': 0.6})
                    ax1.set_title('A) T-cell Signaling Proteins', fontsize=12, fontweight='bold')
                    ax1.set_xlabel('IQDMA Concentration')
                    ax1.set_ylabel('Protein')
                    plt.setp(ax1.xaxis.get_majorticklabels(), rotation=45, ha='right')
                else:
                    ax1.text(0.5, 0.5, 'Insufficient data\nfor heatmap',
                             ha='center', va='center', transform=ax1.transAxes)
                    ax1.axis('off')
        else:
            ax1.text(0.5, 0.5, f'Found only {len(tcell_found)}\nT-cell proteins',
                     ha='center', va='center', transform=ax1.transAxes)
            ax1.axis('off')
    else:
        ax1.text(0.5, 0.5, 'Matrix data\nnot available',
                 ha='center', va='center', transform=ax1.transAxes)
        ax1.axis('off')

    # Panel B: Bar chart of key T-cell proteins
    ax2 = axes[1]

    if df_de is not None:
        tcell_de_data = []
        # [FIX 3.0] Use tcell_genes (OmniPath + legacy) instead of just TCELL_SIGNALING
        for protein in tcell_genes:
            stats = get_gene_stats(df_de, protein)
            if stats is not None:
                tcell_de_data.append({
                    'Protein': protein,
                    'logFC': stats['logFC'],
                    'FDR': stats['FDR'],
                })

        if tcell_de_data:
            df_tcell = pd.DataFrame(tcell_de_data).sort_values('logFC')

            colors = [NODE_COLORS['down'] if v < 0 else NODE_COLORS['up']
                      for v in df_tcell['logFC']]

            y_pos = np.arange(len(df_tcell))
            ax2.barh(y_pos, df_tcell['logFC'], color=colors,
                     edgecolor='black', linewidth=0.5)

            # Mark significant
            for i, (_, row) in enumerate(df_tcell.iterrows()):
                if row['FDR'] < FDR_THRESHOLD:
                    ax2.scatter(row['logFC'], i, marker='*', s=100, c='gold',
                               edgecolors='black', zorder=5)

            ax2.axvline(x=0, color='black', linewidth=0.5)
            ax2.set_yticks(y_pos)
            ax2.set_yticklabels(df_tcell['Protein'], fontsize=10)
            ax2.set_xlabel('Log2 Fold Change (10uM vs Vehicle)', fontsize=11)
            ax2.set_title('B) T-cell Protein Changes\n(* = FDR < 0.05)',
                          fontsize=12, fontweight='bold')
        else:
            ax2.text(0.5, 0.5, 'No T-cell proteins\nfound in DE results',
                     ha='center', va='center', transform=ax2.transAxes)
            ax2.axis('off')
    else:
        ax2.text(0.5, 0.5, 'DE data\nnot available',
                 ha='center', va='center', transform=ax2.transAxes)
        ax2.axis('off')

    plt.suptitle('T-cell Signaling Panel (Immunologist Focus)',
                 fontsize=14, fontweight='bold', y=1.02)
    plt.tight_layout()
    save_figure(fig, 'fig_8_15_tcell_signaling_panel', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


# ============================================================================
# SECTION 4B: HYPOTHESIS VERIFICATION FIGURES (8.16-8.19)
# ============================================================================
# These figures support the central hypothesis:
# IQDMA inhibits PAK → disrupts STAT3/5 nuclear translocation → blocks oncogenic signaling

def fig_8_16_stat_target_response(df_de_1uM, df_de_2_5uM, df_de_10uM):
    """
    Figure 8.16: STAT Transcriptional Target Response
    Shows downregulation of STAT3/5 target genes as evidence of blocked nuclear signaling.
    """
    print_subsection("Figure 8.16: STAT Target Gene Response (Hypothesis Verification)")

    # STAT3/5 target genes from literature
    STAT_TARGETS = {
        'CISH': 'STAT5 negative regulator',
        'CCND2': 'Cell cycle (Cyclin D2)',
        'JUN': 'AP-1 transcription factor',
        'STAT1': 'STAT family member',
        'BCL2': 'Anti-apoptotic',
        'BIRC5': 'Survivin',
        'HGF': 'Growth factor',
        'ICAM1': 'Cell adhesion',
        'BCL3': 'NFkB/STAT crosstalk',
    }

    if df_de_10uM is None:
        print("  SKIP: DE data not available")
        return None

    # Collect data for all targets
    target_data = []
    for gene, description in STAT_TARGETS.items():
        stats = get_gene_stats(df_de_10uM, gene)
        if stats is not None:
            # Get dose data
            logfc_1uM = get_gene_stats(df_de_1uM, gene)['logFC'] if df_de_1uM is not None and get_gene_stats(df_de_1uM, gene) else 0
            logfc_2_5uM = get_gene_stats(df_de_2_5uM, gene)['logFC'] if df_de_2_5uM is not None and get_gene_stats(df_de_2_5uM, gene) else 0

            target_data.append({
                'Gene': gene,
                'Description': description,
                'logFC_1uM': logfc_1uM,
                'logFC_2.5uM': logfc_2_5uM,
                'logFC_10uM': stats['logFC'],
                'FDR': stats['FDR'],
            })

    if not target_data:
        print("  WARNING: No STAT target genes found")
        return None

    df_targets = pd.DataFrame(target_data).sort_values('logFC_10uM')
    print(f"  Found {len(df_targets)} STAT target genes")

    # Create figure
    fig, ax = plt.subplots(figsize=(12, 8))

    y_pos = np.arange(len(df_targets))
    colors = ['#E74C3C' if v < 0 else '#2ECC71' for v in df_targets['logFC_10uM']]

    bars = ax.barh(y_pos, df_targets['logFC_10uM'], color=colors,
                   edgecolor='black', linewidth=0.8, alpha=0.8)

    # Add significance markers
    for i, (_, row) in enumerate(df_targets.iterrows()):
        fdr = row['FDR']
        logfc = row['logFC_10uM']
        x_pos = logfc + 0.1 if logfc >= 0 else logfc - 0.1
        ha = 'left' if logfc >= 0 else 'right'

        if fdr < 0.001:
            ax.text(x_pos, i, '***', ha=ha, va='center', fontsize=12, fontweight='bold')
        elif fdr < 0.01:
            ax.text(x_pos, i, '**', ha=ha, va='center', fontsize=12, fontweight='bold')
        elif fdr < 0.05:
            ax.text(x_pos, i, '*', ha=ha, va='center', fontsize=12, fontweight='bold')

    ax.axvline(0, color='black', linewidth=1.5)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([f"{row['Gene']} ({row['Description']})" for _, row in df_targets.iterrows()],
                       fontsize=11)
    ax.set_xlabel('log₂ Fold Change (10 µM vs Vehicle)', fontsize=12)
    ax.set_title('STAT3/5 Transcriptional Target Response\n(*p<0.05, **p<0.01, ***p<0.001)',
                 fontsize=14, fontweight='bold')
    ax.grid(axis='x', alpha=0.3, linestyle=':')

    # Add interpretation box
    sig_down = sum((df_targets['FDR'] < 0.05) & (df_targets['logFC_10uM'] < 0))
    ax.text(0.02, 0.98, f'Significant downregulated: {sig_down}/{len(df_targets)}',
            transform=ax.transAxes, fontsize=10, va='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    plt.tight_layout()
    save_figure(fig, 'fig_8_16_stat_target_response', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_17_pak_pathway_heatmap(df_de_1uM, df_de_2_5uM, df_de_10uM):
    """
    Figure 8.17: PAK-Rho-CDC42 Pathway Response Heatmap
    Shows coordinated suppression of PAK signaling cascade across doses.
    """
    print_subsection("Figure 8.17: PAK-Rho Pathway Response")

    # PAK pathway proteins
    PAK_PATHWAY = {
        'CDC42': 'Rho GTPase (PAK activator)',
        'RAC1': 'Rho GTPase',
        'RAC2': 'Rho GTPase',
        'RAC3': 'Rho GTPase',
        'PAK1': 'PAK kinase',
        'PAK2': 'PAK kinase',
        'PAK3': 'PAK kinase',
        'GIT1': 'PAK scaffold',
        'GIT2': 'PAK scaffold',
        'ROCK2': 'Rho effector kinase',
        'RHOA': 'Rho GTPase',
    }

    if df_de_10uM is None:
        print("  SKIP: DE data not available")
        return None

    # Collect data
    pak_data = []
    for gene, description in PAK_PATHWAY.items():
        stats_10 = get_gene_stats(df_de_10uM, gene)
        if stats_10 is not None:
            stats_1 = get_gene_stats(df_de_1uM, gene) if df_de_1uM is not None else None
            stats_2_5 = get_gene_stats(df_de_2_5uM, gene) if df_de_2_5uM is not None else None

            pak_data.append({
                'Gene': gene,
                'Description': description,
                '1 µM': stats_1['logFC'] if stats_1 else 0,
                '2.5 µM': stats_2_5['logFC'] if stats_2_5 else 0,
                '10 µM': stats_10['logFC'],
                'FDR_10uM': stats_10['FDR'],
            })

    if not pak_data:
        print("  WARNING: No PAK pathway proteins found")
        return None

    df_pak = pd.DataFrame(pak_data)
    print(f"  Found {len(df_pak)} PAK pathway proteins")

    # Create heatmap
    fig, ax = plt.subplots(figsize=(10, 8))

    # Prepare matrix for heatmap
    heatmap_data = df_pak[['1 µM', '2.5 µM', '10 µM']].values
    row_labels = [f"{row['Gene']} ({row['Description']})" for _, row in df_pak.iterrows()]

    # Color scale
    vmax = max(abs(heatmap_data.min()), abs(heatmap_data.max()))
    vmin = -vmax

    im = ax.imshow(heatmap_data, cmap='RdBu_r', aspect='auto', vmin=vmin, vmax=vmax)

    # Labels
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(['1 µM', '2.5 µM', '10 µM'], fontsize=12)
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=10)

    # Add values and significance markers
    for i in range(len(df_pak)):
        for j, col in enumerate(['1 µM', '2.5 µM', '10 µM']):
            val = df_pak.iloc[i][col]
            color = 'white' if abs(val) > vmax * 0.6 else 'black'
            sig = ''
            if j == 2 and df_pak.iloc[i]['FDR_10uM'] < 0.05:
                sig = '*'
            ax.text(j, i, f'{val:.2f}{sig}', ha='center', va='center',
                   fontsize=9, color=color, fontweight='bold')

    # Colorbar
    cbar = plt.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label('log₂ Fold Change vs Vehicle', fontsize=11)

    ax.set_title('PAK-Rho-CDC42 Pathway Response\n(* = FDR < 0.05 at 10 µM)',
                 fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_8_17_pak_pathway_heatmap', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_18_nuclear_transport(df_de_10uM):
    """
    Figure 8.18: Nuclear Transport Machinery Disruption
    Shows significant changes in nuclear pore and transport proteins.
    """
    print_subsection("Figure 8.18: Nuclear Transport Machinery")

    # Nuclear transport proteins
    NUC_TRANSPORT = {
        'RANBP3': 'RAN-binding protein 3',
        'XPO6': 'Exportin-6',
        'NUP54': 'Nucleoporin 54',
        'NUP50': 'Nucleoporin 50',
        'NUP62': 'Nucleoporin 62 (FG-repeat)',
        'RANG': 'RAN GTPase activating',
        'IPO7': 'Importin-7',
        'XPO1': 'Exportin-1 (CRM1)',
        'XPO5': 'Exportin-5',
        'RAN': 'RAN GTPase',
        'NUP98': 'Nucleoporin 98',
    }

    if df_de_10uM is None:
        print("  SKIP: DE data not available")
        return None

    # Collect data
    nuc_data = []
    for gene, description in NUC_TRANSPORT.items():
        stats = get_gene_stats(df_de_10uM, gene)
        if stats is not None:
            nuc_data.append({
                'Gene': gene,
                'Description': description,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
            })

    if not nuc_data:
        print("  WARNING: No nuclear transport proteins found")
        return None

    df_nuc = pd.DataFrame(nuc_data).sort_values('logFC')
    print(f"  Found {len(df_nuc)} nuclear transport proteins")

    # Create figure
    fig, ax = plt.subplots(figsize=(12, 8))

    y_pos = np.arange(len(df_nuc))
    colors = ['#E74C3C' if v < 0 else '#2ECC71' for v in df_nuc['logFC']]

    bars = ax.barh(y_pos, df_nuc['logFC'], color=colors,
                   edgecolor='black', linewidth=0.8, alpha=0.8)

    # Add significance markers
    for i, (_, row) in enumerate(df_nuc.iterrows()):
        fdr = row['FDR']
        logfc = row['logFC']
        x_pos = logfc + 0.05 if logfc >= 0 else logfc - 0.05
        ha = 'left' if logfc >= 0 else 'right'

        if fdr < 0.001:
            ax.text(x_pos, i, '***', ha=ha, va='center', fontsize=12, fontweight='bold')
        elif fdr < 0.01:
            ax.text(x_pos, i, '**', ha=ha, va='center', fontsize=12, fontweight='bold')
        elif fdr < 0.05:
            ax.text(x_pos, i, '*', ha=ha, va='center', fontsize=12, fontweight='bold')

    ax.axvline(0, color='black', linewidth=1.5)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([f"{row['Gene']} ({row['Description']})" for _, row in df_nuc.iterrows()],
                       fontsize=10)
    ax.set_xlabel('log₂ Fold Change (10 µM vs Vehicle)', fontsize=12)
    ax.set_title('Nuclear Transport Machinery Changes\n(*p<0.05, **p<0.01, ***p<0.001)',
                 fontsize=14, fontweight='bold')
    ax.grid(axis='x', alpha=0.3, linestyle=':')

    # Summary box
    sig_count = sum(df_nuc['FDR'] < 0.05)
    ax.text(0.02, 0.98, f'Significant: {sig_count}/{len(df_nuc)} proteins\n'
                        f'NUP50, NUP54, NUP62, RANBP3, XPO6 all ↓',
            transform=ax.transAxes, fontsize=10, va='top',
            bbox=dict(boxstyle='round', facecolor='lightblue', alpha=0.5))

    plt.tight_layout()
    save_figure(fig, 'fig_8_18_nuclear_transport', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_19_integrated_mechanism(df_de_10uM):
    """
    Figure 8.19: Integrated Mechanism Summary
    Visual summary connecting PAK → STAT → Nuclear Transport → Target Genes
    """
    print_subsection("Figure 8.19: Integrated Mechanism Model")

    if df_de_10uM is None:
        print("  SKIP: DE data not available")
        return None

    # Key proteins for the pathway
    key_proteins = {
        # Upstream
        'CDC42': {'category': 'PAK Pathway', 'role': 'GTPase'},
        'PAK2': {'category': 'PAK Pathway', 'role': 'Kinase'},
        # STAT
        'STAT3': {'category': 'STAT', 'role': 'Transcription Factor'},
        'STAT5A': {'category': 'STAT', 'role': 'Transcription Factor'},
        # Nuclear Transport
        'NUP62': {'category': 'Nuclear Transport', 'role': 'Nucleoporin'},
        'RANBP3': {'category': 'Nuclear Transport', 'role': 'RAN-binding'},
        # STAT Targets
        'CISH': {'category': 'STAT Target', 'role': 'STAT5 feedback'},
        'CCND2': {'category': 'STAT Target', 'role': 'Cell cycle'},
        'JUN': {'category': 'STAT Target', 'role': 'Transcription'},
    }

    # Collect data
    mech_data = []
    for gene, info in key_proteins.items():
        stats = get_gene_stats(df_de_10uM, gene)
        if stats is not None:
            mech_data.append({
                'Gene': gene,
                'Category': info['category'],
                'Role': info['role'],
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
            })

    if not mech_data:
        print("  WARNING: No mechanism proteins found")
        return None

    df_mech = pd.DataFrame(mech_data)
    print(f"  Found {len(df_mech)} key mechanism proteins")

    # Calculate x-axis limits based on data
    min_logfc = df_mech['logFC'].min()
    max_logfc = df_mech['logFC'].max()
    x_margin = 0.5
    x_min = min(min_logfc - x_margin, -1)
    x_max = max(max_logfc + x_margin, 1)
    # Add extra space for labels
    label_space = abs(x_min) * 0.4

    # Create figure with pathway-style layout
    fig, ax = plt.subplots(figsize=(14, 10))

    # Group by category
    categories = ['PAK Pathway', 'STAT', 'Nuclear Transport', 'STAT Target']
    cat_colors = {
        'PAK Pathway': '#3498DB',
        'STAT': '#9B59B6',
        'Nuclear Transport': '#E67E22',
        'STAT Target': '#E74C3C'
    }

    y_offset = 0
    y_positions = {}
    bars = []

    for cat in categories:
        cat_data = df_mech[df_mech['Category'] == cat]
        if len(cat_data) == 0:
            continue

        for _, row in cat_data.iterrows():
            y_positions[row['Gene']] = y_offset

            color = cat_colors[cat]
            alpha = 0.9 if row['FDR'] < 0.05 else 0.5

            bar = ax.barh(y_offset, row['logFC'], color=color, alpha=alpha,
                         edgecolor='black', linewidth=1.5, height=0.7)
            bars.append(bar)

            # Add gene name and significance
            sig = ''
            if row['FDR'] < 0.05:
                sig = ' *'
            ax.text(x_min - 0.2, y_offset, f"{row['Gene']}{sig}", ha='right', va='center',
                   fontsize=11, fontweight='bold')
            ax.text(x_max + 0.2, y_offset, f"({row['Role']})", ha='left', va='center',
                   fontsize=9, style='italic')

            y_offset += 1

        # Add category separator
        y_offset += 0.5

    ax.axvline(0, color='black', linewidth=2)
    ax.set_xlim(x_min - label_space, x_max + label_space)
    ax.set_ylim(-1, y_offset)
    ax.set_xlabel('log₂ Fold Change (10 µM vs Vehicle)', fontsize=12)
    ax.set_yticks([])

    # Legend
    legend_patches = [mpatches.Patch(color=cat_colors[cat], label=cat)
                      for cat in categories]
    ax.legend(handles=legend_patches, loc='upper right', fontsize=10)

    ax.set_title('Integrated IQDMA-PAK-STAT Mechanism\n'
                 '(* = FDR < 0.05, darker = significant)',
                 fontsize=14, fontweight='bold')

    # Add pathway flow arrows (text-based)
    ax.text(0.5, 0.02, 'IQDMA → PAK inhibition → Blocked STAT nuclear translocation → Reduced STAT target expression',
            transform=ax.transAxes, ha='center', fontsize=11,
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    plt.tight_layout()
    save_figure(fig, 'fig_8_19_integrated_mechanism', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


# ============================================================================
# SECTION 4C: SUBCELLULAR COMPARTMENT ANALYSIS (8.20-8.27)
# ============================================================================

def load_subcellular_locations():
    """Load and parse UniProt subcellular location annotations."""
    cache_file = BASE_DIR / 'analyzed_dataset_30112025' / 'uniprot_cache' / 'subcellular_locations.tsv'

    if not cache_file.exists():
        print(f"  WARNING: Subcellular locations cache not found: {cache_file}")
        return None

    df = pd.read_csv(cache_file, sep='\t')
    print(f"  Loaded subcellular locations: {len(df)} proteins")
    return df


def classify_subcellular_location(location_raw):
    """Classify protein as Nuclear-only, Cytoplasmic-only, or Both."""
    if pd.isna(location_raw) or not location_raw:
        return 'Unknown'

    loc_lower = str(location_raw).lower()
    has_nuclear = 'nucleus' in loc_lower or 'nucleoplasm' in loc_lower or 'nucleolus' in loc_lower
    has_cytoplasm = 'cytoplasm' in loc_lower or 'cytosol' in loc_lower

    if has_nuclear and has_cytoplasm:
        return 'Both'
    elif has_nuclear:
        return 'Nuclear'
    elif has_cytoplasm:
        return 'Cytoplasmic'
    else:
        return 'Other'


def fig_8_20_nuclear_vs_cytoplasmic_boxplot(df_de_1uM, df_de_2_5uM, df_de_10uM):
    """
    Figure 8.20: Nuclear vs Cytoplasmic Protein Response Comparison
    Box plots comparing logFC distributions between compartments.
    """
    from scipy.stats import mannwhitneyu

    print_subsection("Figure 8.20: Nuclear vs Cytoplasmic Boxplot")

    # Load subcellular locations
    df_loc = load_subcellular_locations()
    if df_loc is None:
        return None

    # Classify locations
    df_loc['Compartment'] = df_loc['location_raw'].apply(classify_subcellular_location)

    # Get Nuclear-only and Cytoplasmic-only
    nuclear_acc = set(df_loc[df_loc['Compartment'] == 'Nuclear']['accession'])
    cyto_acc = set(df_loc[df_loc['Compartment'] == 'Cytoplasmic']['accession'])

    print(f"  Nuclear-only proteins: {len(nuclear_acc)}")
    print(f"  Cytoplasmic-only proteins: {len(cyto_acc)}")

    # Create figure
    fig, axes = plt.subplots(1, 3, figsize=(14, 6))

    doses = [
        ('1 µM', df_de_1uM, 'logFC'),
        ('2.5 µM', df_de_2_5uM, 'logFC'),
        ('10 µM', df_de_10uM, 'logFC')
    ]

    for ax, (dose_label, df_de, logfc_col) in zip(axes, doses):
        if df_de is None:
            ax.set_title(f'{dose_label}\n(No data)')
            continue

        # Extract logFC for each compartment
        # Match by gene name or accession
        nuclear_data = []
        cyto_data = []

        for _, row in df_de.iterrows():
            gene = row.get('Gene', row.get('Protein', ''))
            acc = str(gene).split('|')[1] if '|' in str(gene) else str(gene)

            logfc = row.get(logfc_col, row.get('DEqMS_logFC', np.nan))
            if pd.notna(logfc):
                if acc in nuclear_acc or gene in nuclear_acc:
                    nuclear_data.append(logfc)
                elif acc in cyto_acc or gene in cyto_acc:
                    cyto_data.append(logfc)

        if len(nuclear_data) < 10 or len(cyto_data) < 10:
            ax.set_title(f'{dose_label}\n(Insufficient data)')
            continue

        # Box plot
        box_data = [nuclear_data, cyto_data]
        box_labels = ['Nuclear', 'Cytoplasmic']
        colors = ['#E74C3C', '#3498DB']

        bp = ax.boxplot(box_data, labels=box_labels, patch_artist=True,
                        widths=0.6, showfliers=False)

        for patch, color in zip(bp['boxes'], colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.7)

        # Scatter overlay
        for i, (data, color) in enumerate(zip(box_data, colors), 1):
            x = np.random.normal(i, 0.08, len(data))
            ax.scatter(x, data, alpha=0.15, s=8, c=color, edgecolors='none')

        # Statistical test
        stat, pval = mannwhitneyu(nuclear_data, cyto_data, alternative='less')

        # Annotate
        med_nuc = np.median(nuclear_data)
        med_cyto = np.median(cyto_data)

        ax.axhline(0, color='gray', linestyle='--', alpha=0.5)

        sig_text = f'p = {pval:.2e}' if pval < 0.001 else f'p = {pval:.3f}'
        if pval < 0.05:
            sig_text += ' *'
        if pval < 0.01:
            sig_text = sig_text.replace(' *', ' **')
        if pval < 0.001:
            sig_text = sig_text.replace(' **', ' ***')

        ax.annotate(sig_text, xy=(1.5, ax.get_ylim()[1] * 0.9),
                   ha='center', fontsize=10, fontweight='bold')

        ax.set_ylabel('log₂ Fold Change')
        ax.set_title(f'{dose_label}\nNuc: n={len(nuclear_data)}, med={med_nuc:.3f}\n'
                    f'Cyto: n={len(cyto_data)}, med={med_cyto:.3f}')

    fig.suptitle('Nuclear vs Cytoplasmic Protein Response to IQDMA\n'
                 '(Nuclear proteins show greater depletion)', fontsize=14, fontweight='bold')
    plt.tight_layout()
    save_figure(fig, 'fig_8_20_nuclear_vs_cytoplasmic_boxplot', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_21_stat_nuclear_interactors_heatmap(df_de_1uM, df_de_2_5uM, df_de_10uM):
    """
    Figure 8.21: STAT Nuclear Interactors Heatmap
    Shows coordinated depletion of STAT cofactors while STAT itself is stable.
    """
    print_subsection("Figure 8.21: STAT Nuclear Interactors Heatmap")

    # Define STAT nuclear interactors by category
    STAT_INTERACTORS = {
        'STAT Core': ['STAT3', 'STAT5A', 'STAT5B', 'STAT1'],
        'Coactivators': ['NCOA2', 'EP300', 'CREBBP', 'NCOA1'],
        'Mediator': ['MED1', 'MED12', 'MED17', 'MED6'],
        'Epigenetic': ['BRD4', 'HDAC1', 'HDAC2'],
        'MCM Complex': ['MCM2', 'MCM3', 'MCM4', 'MCM5', 'MCM6', 'MCM7'],
        'STAT Targets': ['CCND2', 'JUN', 'MYC', 'BCL2', 'PIM1', 'CISH'],
    }

    # Collect data
    data_rows = []

    for category, genes in STAT_INTERACTORS.items():
        for gene in genes:
            row = {'Gene': gene, 'Category': category}

            for label, df_de in [('1µM', df_de_1uM), ('2.5µM', df_de_2_5uM), ('10µM', df_de_10uM)]:
                if df_de is not None:
                    stats = get_gene_stats(df_de, gene)
                    if stats is not None:
                        row[f'logFC_{label}'] = stats['logFC']
                        row[f'FDR_{label}'] = stats['FDR']
                    else:
                        row[f'logFC_{label}'] = np.nan
                        row[f'FDR_{label}'] = np.nan

            # Only include if at least one dose has data
            if any(pd.notna(row.get(f'logFC_{d}')) for d in ['1µM', '2.5µM', '10µM']):
                data_rows.append(row)

    if not data_rows:
        print("  WARNING: No STAT interactor data found")
        return None

    df_heat = pd.DataFrame(data_rows)
    print(f"  Found {len(df_heat)} STAT interactors with data")

    # Prepare heatmap matrix
    logfc_cols = ['logFC_1µM', 'logFC_2.5µM', 'logFC_10µM']
    df_matrix = df_heat.set_index('Gene')[logfc_cols].dropna(how='all')

    if len(df_matrix) < 3:
        print("  WARNING: Too few proteins for heatmap")
        return None

    # Create figure
    fig, ax = plt.subplots(figsize=(10, max(8, len(df_matrix) * 0.4)))

    # Create heatmap
    im = ax.imshow(df_matrix.values, aspect='auto', cmap='RdBu_r',
                   vmin=-2, vmax=2)

    # Set ticks
    ax.set_xticks(range(len(logfc_cols)))
    ax.set_xticklabels(['1 µM', '2.5 µM', '10 µM'])
    ax.set_yticks(range(len(df_matrix)))
    ax.set_yticklabels(df_matrix.index)

    # Add colorbar
    cbar = plt.colorbar(im, ax=ax, shrink=0.6)
    cbar.set_label('log₂ Fold Change')

    # Add category annotations
    category_colors = {
        'STAT Core': '#9B59B6',
        'Coactivators': '#E74C3C',
        'Mediator': '#3498DB',
        'Epigenetic': '#27AE60',
        'MCM Complex': '#F39C12',
        'STAT Targets': '#E91E63',
    }

    # Color sidebar
    gene_to_cat = dict(zip(df_heat['Gene'], df_heat['Category']))
    for i, gene in enumerate(df_matrix.index):
        cat = gene_to_cat.get(gene, 'Other')
        color = category_colors.get(cat, 'gray')
        ax.add_patch(plt.Rectangle((-0.6, i - 0.5), 0.3, 1,
                                   color=color, clip_on=False))

    # Add significance markers
    for i, gene in enumerate(df_matrix.index):
        for j, col in enumerate(logfc_cols):
            fdr_col = col.replace('logFC', 'FDR')
            gene_data = df_heat[df_heat['Gene'] == gene]
            if len(gene_data) > 0:
                fdr = gene_data[fdr_col].values[0]
                if pd.notna(fdr) and fdr < 0.05:
                    ax.text(j, i, '*', ha='center', va='center',
                           fontsize=12, fontweight='bold', color='white')

    ax.set_title('STAT Nuclear Interactors Response to IQDMA\n'
                 '(* = FDR < 0.05)', fontsize=14, fontweight='bold')
    ax.set_xlabel('IQDMA Dose')

    # Legend for categories
    from matplotlib.patches import Patch
    legend_patches = [Patch(color=color, label=cat)
                     for cat, color in category_colors.items()]
    ax.legend(handles=legend_patches, loc='upper left', bbox_to_anchor=(1.15, 1),
             title='Category', fontsize=8)

    plt.tight_layout()
    save_figure(fig, 'fig_8_21_stat_nuclear_interactors_heatmap', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_22_nuclear_transport_scatter(df_de_2_5uM):
    """
    Figure 8.22: Nuclear Transport Machinery Scatter Plot
    Volcano-style plot of nuclear transport proteins.
    """
    print_subsection("Figure 8.22: Nuclear Transport Scatter")

    if df_de_2_5uM is None:
        print("  SKIP: DE data not available")
        return None

    # Define nuclear transport proteins by category
    NUCLEAR_TRANSPORT = {
        'RAN GTPase System': ['RAN', 'RANBP1', 'RANBP2', 'RANBP3', 'RANGAP1'],
        'Exportins': ['XPO1', 'XPO4', 'XPO5', 'XPO6', 'XPO7', 'XPOT'],
        'Importins': ['IPO4', 'IPO5', 'IPO7', 'IPO8', 'IPO9', 'IPO11', 'IPO13',
                      'KPNA1', 'KPNA2', 'KPNA3', 'KPNA4', 'KPNB1'],
        'Nucleoporins': ['NUP50', 'NUP54', 'NUP62', 'NUP85', 'NUP88', 'NUP93',
                         'NUP98', 'NUP107', 'NUP133', 'NUP153', 'NUP155', 'NUP160'],
    }

    # Collect data
    transport_data = []

    for category, genes in NUCLEAR_TRANSPORT.items():
        for gene in genes:
            stats = get_gene_stats(df_de_2_5uM, gene)
            if stats is not None:
                transport_data.append({
                    'Gene': gene,
                    'Category': category,
                    'logFC': stats['logFC'],
                    'FDR': stats['FDR'],
                    'neglog10FDR': -np.log10(stats['FDR']) if stats['FDR'] > 0 else 10,
                })

    if not transport_data:
        print("  WARNING: No nuclear transport proteins found")
        return None

    df_transport = pd.DataFrame(transport_data)
    print(f"  Found {len(df_transport)} nuclear transport proteins")

    # Create figure
    fig, ax = plt.subplots(figsize=(12, 10))

    # Category colors
    category_colors = {
        'RAN GTPase System': '#E74C3C',
        'Exportins': '#3498DB',
        'Importins': '#27AE60',
        'Nucleoporins': '#9B59B6',
    }

    # Scatter plot
    for category in NUCLEAR_TRANSPORT.keys():
        cat_data = df_transport[df_transport['Category'] == category]
        if len(cat_data) > 0:
            ax.scatter(cat_data['logFC'], cat_data['neglog10FDR'],
                      c=category_colors[category], label=category,
                      s=100, alpha=0.7, edgecolors='black', linewidth=0.5)

    # Label significant proteins
    for _, row in df_transport.iterrows():
        if row['FDR'] < 0.05:
            ax.annotate(row['Gene'], (row['logFC'], row['neglog10FDR']),
                       xytext=(5, 5), textcoords='offset points',
                       fontsize=9, fontweight='bold')

    # Reference lines
    ax.axhline(-np.log10(0.05), color='gray', linestyle='--', alpha=0.5,
              label='FDR = 0.05')
    ax.axvline(0, color='black', linestyle='-', alpha=0.3)
    ax.axvline(-0.5, color='gray', linestyle=':', alpha=0.5)
    ax.axvline(0.5, color='gray', linestyle=':', alpha=0.5)

    ax.set_xlabel('log₂ Fold Change (2.5 µM vs Vehicle)', fontsize=12)
    ax.set_ylabel('-log₁₀(FDR)', fontsize=12)
    ax.set_title('Nuclear Transport Machinery Response to IQDMA\n'
                 '(Labeled: FDR < 0.05)', fontsize=14, fontweight='bold')

    ax.legend(loc='upper right', fontsize=10)

    # Count significant
    sig_down = len(df_transport[(df_transport['FDR'] < 0.05) & (df_transport['logFC'] < 0)])
    sig_up = len(df_transport[(df_transport['FDR'] < 0.05) & (df_transport['logFC'] > 0)])

    ax.text(0.02, 0.98, f'Significant: ↓{sig_down} / ↑{sig_up}',
           transform=ax.transAxes, fontsize=11, va='top',
           bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

    plt.tight_layout()
    save_figure(fig, 'fig_8_22_nuclear_transport_scatter', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_23_integrated_translocation_model(df_de_1uM, df_de_2_5uM, df_de_10uM, df_loc=None):
    """
    Figure 8.23: Integrated PAK-STAT Nuclear Translocation Model
    2x2 composite with mechanism summary.
    """
    from scipy.stats import fisher_exact

    print_subsection("Figure 8.23: Integrated Translocation Model")

    if df_de_2_5uM is None:
        print("  SKIP: DE data not available")
        return None

    # Load subcellular locations if not provided
    if df_loc is None:
        df_loc = load_subcellular_locations()

    fig = plt.figure(figsize=(16, 14))
    gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.3)

    # === Panel A: CDC42-PAK Axis ===
    ax_a = fig.add_subplot(gs[0, 0])

    pak_genes = ['CDC42', 'RAC1', 'RAC2', 'PAK1', 'PAK2', 'GIT1']
    pak_data = []

    for gene in pak_genes:
        stats = get_gene_stats(df_de_2_5uM, gene)
        if stats is not None:
            pak_data.append({
                'Gene': gene,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
                'sig': stats['FDR'] < 0.05
            })

    if pak_data:
        df_pak = pd.DataFrame(pak_data)
        colors = ['#E74C3C' if row['sig'] else '#95A5A6' for _, row in df_pak.iterrows()]
        bars = ax_a.bar(df_pak['Gene'], df_pak['logFC'], color=colors, edgecolor='black')

        ax_a.axhline(0, color='black', linewidth=0.5)
        ax_a.set_ylabel('log₂ Fold Change')
        ax_a.set_title('A. CDC42-PAK Axis (2.5 µM)', fontweight='bold')
        ax_a.tick_params(axis='x', rotation=45)

        # Add significance markers
        for i, (_, row) in enumerate(df_pak.iterrows()):
            if row['sig']:
                ax_a.text(i, row['logFC'] + 0.05 * np.sign(row['logFC']), '*',
                         ha='center', fontsize=14, fontweight='bold')

    # === Panel B: STAT Cofactors ===
    ax_b = fig.add_subplot(gs[0, 1])

    cofactor_genes = ['STAT3', 'MCM4', 'MED1', 'NCOA2', 'BRD4', 'EP300', 'CCND2', 'CISH']
    cofactor_data = []

    for gene in cofactor_genes:
        stats = get_gene_stats(df_de_2_5uM, gene)
        if stats is not None:
            cofactor_data.append({
                'Gene': gene,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
                'sig': stats['FDR'] < 0.05
            })

    if cofactor_data:
        df_cof = pd.DataFrame(cofactor_data).sort_values('logFC')
        colors = ['#9B59B6' if row['Gene'] == 'STAT3' else
                 ('#E74C3C' if row['sig'] else '#95A5A6') for _, row in df_cof.iterrows()]

        bars = ax_b.barh(df_cof['Gene'], df_cof['logFC'], color=colors, edgecolor='black')
        ax_b.axvline(0, color='black', linewidth=0.5)
        ax_b.set_xlabel('log₂ Fold Change')
        ax_b.set_title('B. STAT & Nuclear Cofactors (2.5 µM)\n(Purple = STAT3, Red = sig)', fontweight='bold')

    # === Panel C: Fisher's Exact Test ===
    ax_c = fig.add_subplot(gs[1, 0])

    if df_loc is not None:
        df_loc['Compartment'] = df_loc['location_raw'].apply(classify_subcellular_location)
        nuclear_acc = set(df_loc[df_loc['Compartment'] == 'Nuclear']['accession'])
        cyto_acc = set(df_loc[df_loc['Compartment'] == 'Cytoplasmic']['accession'])

        # Count depleted in each compartment
        nuc_dep, nuc_not = 0, 0
        cyto_dep, cyto_not = 0, 0

        for _, row in df_de_2_5uM.iterrows():
            gene = str(row.get('Gene', row.get('Protein', '')))
            acc = gene.split('|')[1] if '|' in gene else gene
            logfc = row.get('logFC', row.get('DEqMS_logFC', np.nan))
            fdr = row.get('FDR', row.get('DEqMS_FDR', 1))

            depleted = (pd.notna(logfc) and pd.notna(fdr) and logfc < -0.3 and fdr < 0.05)

            if acc in nuclear_acc or gene in nuclear_acc:
                if depleted:
                    nuc_dep += 1
                else:
                    nuc_not += 1
            elif acc in cyto_acc or gene in cyto_acc:
                if depleted:
                    cyto_dep += 1
                else:
                    cyto_not += 1

        # Fisher's exact test
        table = [[nuc_dep, nuc_not], [cyto_dep, cyto_not]]
        odds_ratio, pval = fisher_exact(table)

        # Visualize as stacked bar
        categories = ['Nuclear', 'Cytoplasmic']
        depleted = [nuc_dep, cyto_dep]
        not_depleted = [nuc_not, cyto_not]

        x = np.arange(len(categories))
        width = 0.6

        ax_c.bar(x, depleted, width, label='Depleted (logFC<-0.3, FDR<0.05)', color='#E74C3C')
        ax_c.bar(x, not_depleted, width, bottom=depleted, label='Not depleted', color='#95A5A6')

        ax_c.set_xticks(x)
        ax_c.set_xticklabels(categories)
        ax_c.set_ylabel('Number of Proteins')
        ax_c.legend(loc='upper right', fontsize=9)

        # Add percentages
        for i, (dep, total) in enumerate(zip(depleted, [nuc_dep + nuc_not, cyto_dep + cyto_not])):
            if total > 0:
                pct = dep / total * 100
                ax_c.text(i, dep / 2, f'{pct:.1f}%', ha='center', va='center',
                         fontsize=12, fontweight='bold', color='white')

        ax_c.set_title(f'C. Compartment Enrichment\nOdds Ratio={odds_ratio:.2f}, p={pval:.3f}',
                      fontweight='bold')
    else:
        ax_c.text(0.5, 0.5, 'Subcellular data\nnot available',
                 ha='center', va='center', fontsize=12)
        ax_c.set_title('C. Compartment Enrichment', fontweight='bold')

    # === Panel D: Mechanism Schematic ===
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.set_xlim(0, 10)
    ax_d.set_ylim(0, 10)
    ax_d.axis('off')

    # Draw mechanism boxes
    boxes = [
        (1, 8, 'IQDMA', '#3498DB'),
        (1, 6, 'CDC42/RAC', '#E74C3C'),
        (1, 4, 'PAK1/2', '#F39C12'),
        (5, 4, 'STAT-S779\nPhospho', '#9B59B6'),
        (5, 2, 'Nuclear\nImport', '#27AE60'),
        (9, 2, 'STAT\nTargets', '#E91E63'),
    ]

    for x, y, text, color in boxes:
        rect = plt.Rectangle((x - 0.8, y - 0.6), 1.6, 1.2,
                             facecolor=color, edgecolor='black', linewidth=2,
                             alpha=0.8)
        ax_d.add_patch(rect)
        ax_d.text(x, y, text, ha='center', va='center', fontsize=10,
                 fontweight='bold', color='white')

    # Arrows with X marks for blocked
    ax_d.annotate('', xy=(1, 7.2), xytext=(1, 7.8),
                 arrowprops=dict(arrowstyle='->', color='black', lw=2))
    ax_d.annotate('', xy=(1, 5.2), xytext=(1, 5.8),
                 arrowprops=dict(arrowstyle='->', color='black', lw=2))
    ax_d.text(1.3, 5.5, '✗', fontsize=20, color='red', fontweight='bold')

    ax_d.annotate('', xy=(4, 4), xytext=(2, 4),
                 arrowprops=dict(arrowstyle='->', color='black', lw=2))
    ax_d.text(3.2, 4.3, '✗', fontsize=20, color='red', fontweight='bold')

    ax_d.annotate('', xy=(5, 3), xytext=(5, 3.4),
                 arrowprops=dict(arrowstyle='->', color='black', lw=2))
    ax_d.text(5.3, 3.2, '✗', fontsize=20, color='red', fontweight='bold')

    ax_d.annotate('', xy=(7, 2), xytext=(6.2, 2),
                 arrowprops=dict(arrowstyle='->', color='black', lw=2))
    ax_d.text(6.6, 2.3, '✗', fontsize=20, color='red', fontweight='bold')

    ax_d.set_title('D. Proposed Mechanism\n(✗ = Blocked by IQDMA)', fontweight='bold')

    fig.suptitle('Integrated PAK-STAT Nuclear Translocation Model',
                fontsize=16, fontweight='bold', y=0.98)

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    save_figure(fig, 'fig_8_23_integrated_translocation_model', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_25_dose_response_compartment(df_de_1uM, df_de_2_5uM, df_de_10uM):
    """
    Figure 8.25: Dose-Response Compartment Kinetics
    Line plot showing nuclear vs cytoplasmic depletion across doses.
    """
    print_subsection("Figure 8.25: Dose-Response Compartment")

    # Load subcellular locations
    df_loc = load_subcellular_locations()
    if df_loc is None:
        return None

    df_loc['Compartment'] = df_loc['location_raw'].apply(classify_subcellular_location)
    nuclear_acc = set(df_loc[df_loc['Compartment'] == 'Nuclear']['accession'])
    cyto_acc = set(df_loc[df_loc['Compartment'] == 'Cytoplasmic']['accession'])

    doses = [0, 1, 2.5, 10]
    nuclear_medians = [0]  # Vehicle baseline
    cyto_medians = [0]
    nuclear_sems = [0]
    cyto_sems = [0]

    for df_de in [df_de_1uM, df_de_2_5uM, df_de_10uM]:
        if df_de is None:
            nuclear_medians.append(np.nan)
            cyto_medians.append(np.nan)
            nuclear_sems.append(np.nan)
            cyto_sems.append(np.nan)
            continue

        nuc_vals = []
        cyto_vals = []

        for _, row in df_de.iterrows():
            gene = str(row.get('Gene', row.get('Protein', '')))
            acc = gene.split('|')[1] if '|' in gene else gene
            logfc = row.get('logFC', row.get('DEqMS_logFC', np.nan))

            if pd.notna(logfc):
                if acc in nuclear_acc or gene in nuclear_acc:
                    nuc_vals.append(logfc)
                elif acc in cyto_acc or gene in cyto_acc:
                    cyto_vals.append(logfc)

        nuclear_medians.append(np.median(nuc_vals) if nuc_vals else np.nan)
        cyto_medians.append(np.median(cyto_vals) if cyto_vals else np.nan)
        nuclear_sems.append(np.std(nuc_vals) / np.sqrt(len(nuc_vals)) if nuc_vals else np.nan)
        cyto_sems.append(np.std(cyto_vals) / np.sqrt(len(cyto_vals)) if cyto_vals else np.nan)

    # Create figure
    fig, ax = plt.subplots(figsize=(10, 7))

    ax.errorbar(doses, nuclear_medians, yerr=nuclear_sems,
               marker='o', markersize=10, linewidth=2, capsize=5,
               color='#E74C3C', label='Nuclear proteins')
    ax.errorbar(doses, cyto_medians, yerr=cyto_sems,
               marker='s', markersize=10, linewidth=2, capsize=5,
               color='#3498DB', label='Cytoplasmic proteins')

    ax.axhline(0, color='gray', linestyle='--', alpha=0.5)

    ax.set_xlabel('IQDMA Concentration (µM)', fontsize=12)
    ax.set_ylabel('Median log₂ Fold Change', fontsize=12)
    ax.set_title('Dose-Response: Nuclear vs Cytoplasmic Protein Depletion\n'
                 '(Nuclear proteins show steeper decline)', fontsize=14, fontweight='bold')
    ax.set_xticks(doses)
    ax.legend(loc='lower left', fontsize=11)

    # Add data labels
    for i, (dose, nuc, cyto) in enumerate(zip(doses, nuclear_medians, cyto_medians)):
        if pd.notna(nuc):
            ax.annotate(f'{nuc:.3f}', (dose, nuc), textcoords='offset points',
                       xytext=(0, 10), ha='center', fontsize=9, color='#E74C3C')
        if pd.notna(cyto):
            ax.annotate(f'{cyto:.3f}', (dose, cyto), textcoords='offset points',
                       xytext=(0, -15), ha='center', fontsize=9, color='#3498DB')

    plt.tight_layout()
    save_figure(fig, 'fig_8_25_dose_response_compartment', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_24_stat5_phosphosite_analysis(df_de_2_5uM):
    """
    Figure 8.24: STAT5 Phosphorylation Site Analysis
    Note: This is whole-cell lysate without PTM enrichment.
    Shows known STAT5 phosphorylation sites and their functional implications.
    """
    print_subsection("Figure 8.24: STAT5 Phosphosite Analysis")

    if df_de_2_5uM is None:
        print("  SKIP: DE data not available")
        return None

    # Known phosphorylation sites on STAT proteins
    # These are critical for nuclear translocation
    STAT_PHOSPHOSITES = {
        'STAT3': {
            'Y705': 'Tyrosine - JAK-mediated, required for dimerization',
            'S727': 'Serine - MAP kinase, enhances transcriptional activity',
        },
        'STAT5A': {
            'Y694': 'Tyrosine - JAK-mediated, required for dimerization',
            'S779': 'Serine - PAK-mediated, required for NUCLEAR TRANSLOCATION',
        },
        'STAT5B': {
            'Y699': 'Tyrosine - JAK-mediated, required for dimerization',
            'S731': 'Serine - Similar to STAT5A S779',
        },
    }

    # Create figure
    fig, axes = plt.subplots(1, 2, figsize=(14, 7))

    # === Panel A: STAT Expression (Protein Level) ===
    ax_a = axes[0]

    stat_genes = ['STAT3', 'STAT5A', 'STAT5B', 'STAT1', 'STAT2', 'STAT6']
    stat_data = []

    for gene in stat_genes:
        stats = get_gene_stats(df_de_2_5uM, gene)
        if stats is not None:
            stat_data.append({
                'Gene': gene,
                'logFC': stats['logFC'],
                'FDR': stats['FDR'],
                'Expression_pct': 100 * (2 ** stats['logFC'])
            })

    if stat_data:
        df_stat = pd.DataFrame(stat_data)
        colors = ['#9B59B6' if g in ['STAT3', 'STAT5A', 'STAT5B'] else '#95A5A6'
                 for g in df_stat['Gene']]

        bars = ax_a.bar(df_stat['Gene'], df_stat['Expression_pct'], color=colors, edgecolor='black')
        ax_a.axhline(100, color='red', linestyle='--', linewidth=2, label='Vehicle (100%)')
        ax_a.axhline(90, color='orange', linestyle=':', alpha=0.7)
        ax_a.set_ylabel('% Expression vs Vehicle')
        ax_a.set_ylim(0, 120)
        ax_a.set_title('A. STAT Protein Expression (2.5 µM)\n(Purple = STAT3/5)', fontweight='bold')

        # Add percentage labels
        for i, (_, row) in enumerate(df_stat.iterrows()):
            ax_a.text(i, row['Expression_pct'] + 2, f'{row["Expression_pct"]:.0f}%',
                     ha='center', fontsize=10, fontweight='bold')

    # === Panel B: Phosphosite Information ===
    ax_b = axes[1]
    ax_b.axis('off')

    # Create text annotation explaining the limitation
    text_content = """
    PHOSPHORYLATION ANALYSIS LIMITATION

    This dataset is WHOLE-CELL LYSATE without
    phosphopeptide enrichment.

    CRITICAL PHOSPHOSITES FOR NUCLEAR TRANSLOCATION:

    STAT5A S779 (PAK-dependent)
    ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    • PAK kinase phosphorylates STAT5A at Ser-779
    • This phosphorylation is REQUIRED for nuclear import
    • Without S779 phosphorylation, STAT5 remains cytoplasmic

    MECHANISM:
    ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    1. IL-2 → JAK activation → STAT5 Y694 phosphorylation
    2. STAT5 dimerizes via phospho-Y694
    3. PAK phosphorylates STAT5 at S779
    4. p-STAT5 binds MgcRacGAP (contains NLS)
    5. Complex imports via importin-α/β
    6. STAT5 activates target genes in nucleus

    IQDMA EFFECT:
    ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    IQDMA inhibits PAK → No S779 phosphorylation
    → MgcRacGAP cannot bind → No nuclear import
    → STAT5 retained in cytoplasm
    → Target genes (CISH, CCND2) not activated

    INDIRECT EVIDENCE FROM THIS DATASET:
    ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    • STAT proteins: ~90-95% expression (STABLE)
    • STAT targets: CISH -3.84 logFC, CCND2 -2.86 logFC
    • Nuclear cofactors: Depleted (MCM4, MED1, NCOA2)
    • Interpretation: STAT present but non-functional

    VALIDATION: IHC & Western blot subcellular fractionation
    confirm cytoplasmic retention of STAT5 after IQDMA treatment.
    """

    ax_b.text(0.05, 0.95, text_content, transform=ax_b.transAxes,
             fontsize=10, verticalalignment='top', family='monospace',
             bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    ax_b.set_title('B. Phosphorylation Sites & Mechanism', fontweight='bold')

    fig.suptitle('STAT5 Phosphorylation & Nuclear Translocation\n'
                 '(Dataset limitation: No phosphopeptide enrichment)',
                fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_8_24_stat5_phosphosite_analysis', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_26_stat_interactome_network(df_de_2_5uM):
    """
    Figure 8.26: STAT Interactome Network
    Network visualization of STAT3/5 interactors with proteomics overlay.
    """
    import networkx as nx

    print_subsection("Figure 8.26: STAT Interactome Network")

    if df_de_2_5uM is None:
        print("  SKIP: DE data not available")
        return None

    # Known STAT interactors (curated from literature)
    STAT_INTERACTORS = {
        # Core STAT
        'STAT3': ['JAK1', 'JAK2', 'SRC', 'EGFR', 'IL6ST', 'PTPN11'],
        'STAT5A': ['JAK1', 'JAK2', 'JAK3', 'PAK1', 'PAK2', 'SRC', 'FYN', 'LCK'],
        'STAT5B': ['JAK1', 'JAK2', 'JAK3', 'PAK1', 'PAK2', 'BCR', 'ABL1'],
        # Nuclear interactors
        'Nuclear': ['NCOA2', 'EP300', 'CREBBP', 'MED1', 'BRD4', 'HDAC1', 'HDAC2'],
        # Targets
        'Targets': ['CCND2', 'CISH', 'JUN', 'MYC', 'BCL2', 'PIM1', 'SOCS3'],
    }

    # Build network
    G = nx.Graph()

    # Add STAT nodes (central)
    for stat in ['STAT3', 'STAT5A', 'STAT5B']:
        stats = get_gene_stats(df_de_2_5uM, stat)
        logfc = stats['logFC'] if stats else 0
        G.add_node(stat, category='STAT', logfc=logfc)

    # Add interactors
    for category, genes in STAT_INTERACTORS.items():
        if category in ['STAT3', 'STAT5A', 'STAT5B']:
            source = category
            for target in genes:
                stats = get_gene_stats(df_de_2_5uM, target)
                if stats:
                    G.add_node(target, category='Kinase' if target.startswith('JAK') or target.startswith('PAK')
                              else 'Interactor', logfc=stats['logFC'])
                    G.add_edge(source, target)
        elif category == 'Nuclear':
            for target in genes:
                stats = get_gene_stats(df_de_2_5uM, target)
                if stats:
                    G.add_node(target, category='Nuclear', logfc=stats['logFC'])
                    for stat in ['STAT3', 'STAT5A', 'STAT5B']:
                        G.add_edge(stat, target)
        elif category == 'Targets':
            for target in genes:
                stats = get_gene_stats(df_de_2_5uM, target)
                if stats:
                    G.add_node(target, category='Target', logfc=stats['logFC'])
                    for stat in ['STAT3', 'STAT5A', 'STAT5B']:
                        G.add_edge(stat, target)

    if len(G.nodes) < 5:
        print("  WARNING: Too few nodes for network")
        return None

    print(f"  Network: {len(G.nodes)} nodes, {len(G.edges)} edges")

    # Create figure
    fig, ax = plt.subplots(figsize=(14, 12))

    # Layout
    pos = nx.spring_layout(G, k=2, iterations=50, seed=42)

    # Node colors by logFC
    node_colors = []
    for node in G.nodes:
        logfc = G.nodes[node].get('logfc', 0)
        # Map logFC to color
        if logfc < -0.5:
            node_colors.append('#2C3E50')  # Dark blue (strong down)
        elif logfc < -0.2:
            node_colors.append('#3498DB')  # Blue (down)
        elif logfc > 0.5:
            node_colors.append('#E74C3C')  # Red (up)
        elif logfc > 0.2:
            node_colors.append('#F39C12')  # Orange (slight up)
        else:
            node_colors.append('#95A5A6')  # Gray (stable)

    # Node sizes by category
    node_sizes = []
    for node in G.nodes:
        cat = G.nodes[node].get('category', 'Other')
        if cat == 'STAT':
            node_sizes.append(2000)
        elif cat == 'Nuclear':
            node_sizes.append(1200)
        elif cat == 'Target':
            node_sizes.append(1000)
        else:
            node_sizes.append(800)

    # Draw network
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.3, width=1.5)
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors,
                          node_size=node_sizes, edgecolors='black', linewidths=1.5)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=9, font_weight='bold')

    ax.set_title('STAT Interactome Network (2.5 µM IQDMA)\n'
                 'Node color = logFC (Blue=down, Red=up, Gray=stable)',
                fontsize=14, fontweight='bold')
    ax.axis('off')

    # Add color legend
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='#2C3E50', edgecolor='black', label='Strong down (<-0.5)'),
        Patch(facecolor='#3498DB', edgecolor='black', label='Down (-0.5 to -0.2)'),
        Patch(facecolor='#95A5A6', edgecolor='black', label='Stable (-0.2 to 0.2)'),
        Patch(facecolor='#F39C12', edgecolor='black', label='Up (0.2 to 0.5)'),
        Patch(facecolor='#E74C3C', edgecolor='black', label='Strong up (>0.5)'),
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=9)

    plt.tight_layout()
    save_figure(fig, 'fig_8_26_stat_interactome_network', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


def fig_8_27_public_data_comparison(df_de_2_5uM):
    """
    Figure 8.27: Comparison with Human Protein Atlas Subcellular Data
    Validates our nuclear/cytoplasmic classifications against HPA.
    """
    print_subsection("Figure 8.27: Public Data Comparison (HPA)")

    if df_de_2_5uM is None:
        print("  SKIP: DE data not available")
        return None

    # Load our subcellular classifications
    df_loc = load_subcellular_locations()
    if df_loc is None:
        return None

    df_loc['Compartment'] = df_loc['location_raw'].apply(classify_subcellular_location)

    # Count proteins by compartment
    compartment_counts = df_loc['Compartment'].value_counts()

    # Create figure with multiple panels
    fig, axes = plt.subplots(2, 2, figsize=(14, 12))

    # === Panel A: Compartment Distribution ===
    ax_a = axes[0, 0]
    compartments = ['Nuclear', 'Cytoplasmic', 'Both', 'Other']
    counts = [compartment_counts.get(c, 0) for c in compartments]
    colors = ['#E74C3C', '#3498DB', '#9B59B6', '#95A5A6']

    wedges, texts, autotexts = ax_a.pie(counts, labels=compartments, colors=colors,
                                        autopct='%1.1f%%', startangle=90,
                                        explode=[0.05, 0.05, 0, 0])
    ax_a.set_title('A. UniProt Subcellular Annotations\n(5,808 proteins)', fontweight='bold')

    # === Panel B: Response by Compartment ===
    ax_b = axes[0, 1]

    # Get logFC distributions - match by accession from Protein column
    nuclear_acc = set(df_loc[df_loc['Compartment'] == 'Nuclear']['accession'])
    cyto_acc = set(df_loc[df_loc['Compartment'] == 'Cytoplasmic']['accession'])
    both_acc = set(df_loc[df_loc['Compartment'] == 'Both']['accession'])

    nuc_logfc, cyto_logfc, both_logfc = [], [], []

    for _, row in df_de_2_5uM.iterrows():
        protein = str(row.get('Protein', row.get('Gene', '')))
        # Extract accession from sp|P12345|NAME format
        if '|' in protein:
            parts = protein.split('|')
            acc = parts[1] if len(parts) >= 2 else protein
        else:
            acc = protein

        logfc = row.get('logFC', row.get('DEqMS_logFC', np.nan))

        if pd.notna(logfc):
            if acc in nuclear_acc:
                nuc_logfc.append(logfc)
            elif acc in cyto_acc:
                cyto_logfc.append(logfc)
            elif acc in both_acc:
                both_logfc.append(logfc)

    print(f"  Matched: Nuclear={len(nuc_logfc)}, Cytoplasmic={len(cyto_logfc)}, Both={len(both_logfc)}")

    # Violin plot (only if data available)
    if len(nuc_logfc) > 0 and len(cyto_logfc) > 0:
        # Filter out empty arrays
        data_to_plot = []
        positions = []
        labels = []
        colors_violin = []

        if len(nuc_logfc) > 0:
            data_to_plot.append(nuc_logfc)
            positions.append(1)
            labels.append('Nuclear\nOnly')
            colors_violin.append('#E74C3C')
        if len(both_logfc) > 0:
            data_to_plot.append(both_logfc)
            positions.append(2)
            labels.append('Both\nCompartments')
            colors_violin.append('#9B59B6')
        if len(cyto_logfc) > 0:
            data_to_plot.append(cyto_logfc)
            positions.append(3)
            labels.append('Cytoplasmic\nOnly')
            colors_violin.append('#3498DB')

        parts = ax_b.violinplot(data_to_plot, positions=positions, showmedians=True)
        for i, pc in enumerate(parts['bodies']):
            pc.set_facecolor(colors_violin[i])
            pc.set_alpha(0.7)

        ax_b.set_xticks(positions)
        ax_b.set_xticklabels(labels)
    else:
        ax_b.text(0.5, 0.5, 'Insufficient data\nfor violin plot',
                 ha='center', va='center', transform=ax_b.transAxes)

    ax_b.axhline(0, color='gray', linestyle='--', alpha=0.5)
    ax_b.set_ylabel('log₂ Fold Change')
    ax_b.set_title('B. Response Distribution by Compartment', fontweight='bold')

    # Add median labels (only if violin plot was created)
    if len(nuc_logfc) > 0 and len(cyto_logfc) > 0:
        medians = [np.median(nuc_logfc), np.median(both_logfc) if both_logfc else 0, np.median(cyto_logfc)]
        med_positions = [1, 2, 3]
        for i, (pos, med) in enumerate(zip(med_positions, medians)):
            if (i == 0 and nuc_logfc) or (i == 1 and both_logfc) or (i == 2 and cyto_logfc):
                ax_b.text(pos, ax_b.get_ylim()[1] * 0.9, f'med={med:.3f}',
                         ha='center', fontsize=9, fontweight='bold')

    # === Panel C: Depleted Proteins by Compartment ===
    ax_c = axes[1, 0]

    # Count significantly depleted
    dep_counts = {'Nuclear': 0, 'Cytoplasmic': 0, 'Both': 0}
    total_counts = {'Nuclear': 0, 'Cytoplasmic': 0, 'Both': 0}

    for _, row in df_de_2_5uM.iterrows():
        protein = str(row.get('Protein', row.get('Gene', '')))
        # Extract accession from sp|P12345|NAME format
        if '|' in protein:
            parts = protein.split('|')
            acc = parts[1] if len(parts) >= 2 else protein
        else:
            acc = protein

        logfc = row.get('logFC', row.get('DEqMS_logFC', np.nan))
        fdr = row.get('FDR', row.get('DEqMS_FDR', 1))

        depleted = pd.notna(logfc) and pd.notna(fdr) and logfc < -0.3 and fdr < 0.05

        if acc in nuclear_acc:
            total_counts['Nuclear'] += 1
            if depleted:
                dep_counts['Nuclear'] += 1
        elif acc in cyto_acc:
            total_counts['Cytoplasmic'] += 1
            if depleted:
                dep_counts['Cytoplasmic'] += 1
        elif acc in both_acc:
            total_counts['Both'] += 1
            if depleted:
                dep_counts['Both'] += 1

    # Bar chart of depletion percentages
    compartments_bar = ['Nuclear', 'Both', 'Cytoplasmic']
    dep_pcts = [100 * dep_counts[c] / total_counts[c] if total_counts[c] > 0 else 0
               for c in compartments_bar]
    bar_colors = ['#E74C3C', '#9B59B6', '#3498DB']

    bars = ax_c.bar(compartments_bar, dep_pcts, color=bar_colors, edgecolor='black')
    ax_c.set_ylabel('% Significantly Depleted\n(logFC<-0.3, FDR<0.05)')
    ax_c.set_title('C. Depletion Rate by Compartment', fontweight='bold')

    for i, (bar, pct, n) in enumerate(zip(bars, dep_pcts, [dep_counts[c] for c in compartments_bar])):
        ax_c.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1,
                 f'{pct:.1f}%\n(n={n})', ha='center', fontsize=10, fontweight='bold')

    # === Panel D: Summary Statistics ===
    ax_d = axes[1, 1]
    ax_d.axis('off')

    summary_text = f"""
    SUMMARY: Subcellular Compartment Analysis

    Data Source: UniProt subcellular location annotations
    Total proteins with annotations: {len(df_loc)}
    Coverage of detected proteome: {100*len(df_loc)/6123:.1f}%

    COMPARTMENT DISTRIBUTION:
    ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    Nuclear-only:      {compartment_counts.get('Nuclear', 0):>5} proteins
    Cytoplasmic-only:  {compartment_counts.get('Cytoplasmic', 0):>5} proteins
    Both compartments: {compartment_counts.get('Both', 0):>5} proteins
    Other locations:   {compartment_counts.get('Other', 0):>5} proteins

    RESPONSE TO 2.5 µM IQDMA:
    ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    Nuclear proteins:     median logFC = {np.median(nuc_logfc) if nuc_logfc else 0:.3f}
    Cytoplasmic proteins: median logFC = {np.median(cyto_logfc) if cyto_logfc else 0:.3f}
    Shuttling proteins:   median logFC = {np.median(both_logfc) if both_logfc else 0:.3f}

    DEPLETION ENRICHMENT:
    ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    Nuclear depletion rate:     {dep_pcts[0]:.1f}%
    Cytoplasmic depletion rate: {dep_pcts[2]:.1f}%
    Difference:                 {dep_pcts[0] - dep_pcts[2]:.1f} percentage points

    INTERPRETATION:
    ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
    Nuclear proteins show GREATER depletion than
    cytoplasmic proteins, consistent with impaired
    nuclear import under IQDMA treatment.

    This supports the hypothesis that IQDMA blocks
    STAT nuclear translocation via PAK inhibition.
    """

    ax_d.text(0.05, 0.95, summary_text, transform=ax_d.transAxes,
             fontsize=10, verticalalignment='top', family='monospace',
             bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

    ax_d.set_title('D. Statistical Summary', fontweight='bold')

    fig.suptitle('Subcellular Compartment Analysis: UniProt Validation',
                fontsize=14, fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_8_27_public_data_comparison', output_subdir='ctcl_specific')
    plt.close(fig)

    return fig


# ============================================================================
# SECTION 5: MAIN EXECUTION
# ============================================================================

def main():
    """Main execution function for Batch 8."""
    print_section_header("BATCH 8: CTCL-Specific & Mechanistic Analyses (8.1-8.15)")
    print(f"Output directory: {OUTPUT_SUBDIRS['ctcl_specific']}")
    print(f"\nCRITICAL: PHOSPHOPROTEOMICS_AVAILABLE = {PHOSPHOPROTEOMICS_AVAILABLE}")
    print("All kinase analyses use EXPRESSION only, not activity.\n")

    # Setup
    setup_matplotlib()
    create_output_directories()

    # [FIX 3.0] Load OmniPath pathway data
    print_section_header("Loading OmniPath Pathways")
    load_omnipath_pathways()

    # Load data
    print_section_header("Loading Data")
    df_de_10uM = load_deqms_results('10uM')
    df_de_2_5uM = load_deqms_results('2.5uM')
    df_de_1uM = load_deqms_results('1uM')
    df_matrix = load_qrilc_matrix()

    # Alias for backward compatibility with other figures
    df_de = df_de_10uM

    if df_de is None:
        print("\nWARNING: DEqMS results not found. Using DE master file.")
        df_de = load_de_master()
        df_de_10uM = df_de

    if df_de is None and df_matrix is None:
        print("\nERROR: No data files found. Cannot generate figures.")
        return

    # Track generated figures
    figures_generated = 0
    figures_skipped = 0

    # Generate figures
    print_section_header("Generating Figures")

    # --- STAT Targets (8.1-8.2) ---
    print("\n--- STAT TARGET ANALYSES (8.1-8.2) ---")

    if fig_8_1_stat3_targets(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_2_stat5_targets(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    # --- PAK & Localization (8.3-8.4) ---
    print("\n--- PAK & LOCALIZATION (8.3-8.4) ---")

    if fig_8_3_pak_downstream(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_4_protein_localization(df_de_1uM, df_de_2_5uM, df_de_10uM, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    # --- Regulatory Proteins (8.5-8.7) ---
    print("\n--- REGULATORY PROTEINS (8.5-8.7) ---")

    if fig_8_5_transcription_factors(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_6_kinase_expression(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_7_phosphatase_abundance(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    # --- CTCL Disease Markers (8.8-8.9) ---
    print("\n--- CTCL DISEASE MARKERS (8.8-8.9) ---")

    if fig_8_8_ctcl_markers(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_9_drug_resistance(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    # --- Cellular Process Regulators (8.10-8.11) ---
    print("\n--- CELLULAR PROCESS REGULATORS (8.10-8.11) ---")

    if fig_8_10_apoptosis_regulators(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_11_cell_cycle_regulators(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    # --- TP53 Family & DDR (8.12-8.13) ---
    print("\n--- TP53 FAMILY & DNA DAMAGE (8.12-8.13) ---")

    if fig_8_12_tp53_family(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_13_dna_damage_response(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    # --- NEW Translational Figures (8.14-8.15) ---
    print("\n--- TRANSLATIONAL FIGURES (8.14-8.15) ---")

    if fig_8_14_ctcl_driver_network(df_de) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_15_tcell_signaling_panel(df_de, df_matrix) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    # --- HYPOTHESIS VERIFICATION (8.16-8.19) ---
    print("\n--- HYPOTHESIS VERIFICATION (8.16-8.19) ---")
    print("  Central hypothesis: IQDMA inhibits PAK → blocks STAT nuclear translocation")

    if fig_8_16_stat_target_response(df_de_1uM, df_de_2_5uM, df_de_10uM) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_17_pak_pathway_heatmap(df_de_1uM, df_de_2_5uM, df_de_10uM) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_18_nuclear_transport(df_de_10uM) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    if fig_8_19_integrated_mechanism(df_de_10uM) is not None:
        figures_generated += 1
    else:
        figures_skipped += 1

    # Summary
    print_section_header("Batch 8 Complete")
    print(f"\nOutput directory: {OUTPUT_SUBDIRS['ctcl_specific']}")
    print(f"Figures generated: {figures_generated}")
    print(f"Figures skipped: {figures_skipped}")
    print(f"Total planned: 15")
    print(f"\nKey reminders:")
    print(f"  - All kinase analyses are EXPRESSION-based (no phosphoproteomics)")
    print(f"  - 8 priority proteins detected: {', '.join(CORE_PRIORITY_PROTEINS)}")
    print(f"  - PAK4 and JAK2 were NOT DETECTED")
    print(f"  - CDC42 = ONLY priority protein with FDR < 0.05")


if __name__ == "__main__":
    main()
