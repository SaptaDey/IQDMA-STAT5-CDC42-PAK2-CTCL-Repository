#!/usr/bin/env python3
"""
================================================================================
BATCH 4: Dose-Response Figures (4.1-4.21)
================================================================================
PXD035699 IQDMA-SeAx CTCL Deep Proteomics - Visualization Phase

This script generates 21 dose-response figures for Category 4:
- Priority protein dose-response curves (4.1-4.9)
- Statistical trend tests (4.10-4.12): Linear, quadratic, IC50
- Dose-dependent heatmap (4.13)
- Category B/C proteins (4.14-4.15): IQDMA mechanism targets
- Modern visualizations (4.16-4.21): Sankey, ridge, sina, lollipop, biphasic

VERSION: 1.0 | DATE: 2025-12-18

USAGE:
    source .venv_visualization/bin/activate
    python batch4_dose_response.py

OUTPUT:
    Visualization_30112025/04_dose_response/

CRITICAL RULES:
- Technical replicates: Use Mean +/- SEM for error bars
- X-axis dose order: 0, 1, 2.5, 10 uM
- 10uM has only n=2 replicates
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
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns
from scipy import stats
from scipy.optimize import curve_fit
from scipy.interpolate import CubicSpline

# Import project configuration
from config_visualization_v2 import (
    setup_matplotlib, create_output_directories, save_figure,
    INPUT_FILES, OUTPUT_SUBDIRS, GROUP_COLORS, GROUP_ORDER,
    CORE_PRIORITY_PROTEINS, PRIORITY_PROTEIN_COLORS, STAT_THRESHOLDS, PATHWAYS,
    print_section_header, print_subsection,
    BASE_DIR, PHASE4_QRILC_DIR, PHASE5_DIR,
    # [FIX 2.0] UniProt entry name mapping for protein lookup
    GENE_TO_UNIPROT_ENTRY, UNIPROT_ENTRY_TO_GENE,
    find_protein_row as config_find_protein_row
)

# Suppress warnings for cleaner output
warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', category=UserWarning)
warnings.filterwarnings('ignore', category=RuntimeWarning)

#===============================================================================
# CONSTANTS
#===============================================================================

# Dose values for x-axis
DOSE_VALUES = [0, 1, 2.5, 10]  # Vehicle = 0 uM
DOSE_LABELS = ['Vehicle', '1 uM', '2.5 uM', '10 uM']

# Intensity column mapping
INTENSITY_COLUMNS = {
    'Vehicle': ['Intensity Vehicle_Rep1', 'Intensity Vehicle_Rep2', 'Intensity Vehicle_Rep3'],
    'IQDMA_1uM': ['Intensity IQDMA_1uM_Rep1', 'Intensity IQDMA_1uM_Rep2', 'Intensity IQDMA_1uM_Rep3'],
    'IQDMA_2.5uM': ['Intensity IQDMA_2.5uM_Rep1', 'Intensity IQDMA_2.5uM_Rep2', 'Intensity IQDMA_2.5uM_Rep3'],
    'IQDMA_10uM': ['Intensity IQDMA_10uM_Rep1', 'Intensity IQDMA_10uM_Rep2'],  # Only 2 reps
}

# All intensity columns in order
ALL_INTENSITY_COLS = []
for group in GROUP_ORDER:
    ALL_INTENSITY_COLS.extend(INTENSITY_COLUMNS[group])

# NOTE: PRIORITY_PROTEIN_COLORS imported from config_visualization_v2.py
# NOTE: Category B/C proteins loaded dynamically via load_category_proteins() function

# Expression bins for Sankey diagram
EXPRESSION_BINS = {
    'High': (0.585, float('inf')),    # >1.5-fold up
    'Normal': (-0.585, 0.585),        # Within +/-1.5-fold
    'Low': (float('-inf'), -0.585),   # >1.5-fold down
}

#===============================================================================
# HELPER FUNCTIONS
#===============================================================================

def get_gene_from_protein(protein_id):
    """
    Extract gene symbol from UniProt format.

    Example: sp|Q12905|ILF2_HUMAN -> ILF2
    Example: sp|P42229-2|STA5A_HUMAN -> STAT5A (with entry name conversion)

    [FIX 2.0] Added UNIPROT_ENTRY_TO_GENE mapping for cases where
    UniProt entry name differs from gene symbol (e.g., STA5A -> STAT5A)
    """
    if '|' in str(protein_id):
        parts = str(protein_id).split('|')
        if len(parts) >= 3:
            entry_name = parts[2].split('_')[0]
            # Convert UniProt entry name to gene symbol if mapping exists
            gene = UNIPROT_ENTRY_TO_GENE.get(entry_name, entry_name)
            return gene
    return str(protein_id)


def calculate_sem(values):
    """
    Calculate Standard Error of Mean for technical replicates.

    SEM = SD / sqrt(n)
    """
    values = np.array(values)
    values = values[~np.isnan(values)]
    n = len(values)
    if n <= 1:
        return 0
    return np.std(values, ddof=1) / np.sqrt(n)


def smooth_dose_response(doses, values, n_points=100):
    """
    Smooth dose-response curve using cubic spline interpolation.

    Creates smooth curves from limited dose data points (typically 4).
    Essential for creating visually appealing shaded regions.

    Parameters:
    -----------
    doses : array-like
        Dose values (e.g., [0, 1, 2.5, 10])
    values : array-like
        Response values (means or bounds)
    n_points : int
        Number of interpolation points (default 100)

    Returns:
    --------
    doses_smooth : ndarray
        Interpolated dose array
    values_smooth : ndarray
        Interpolated values array
    """
    doses = np.array(doses)
    values = np.array(values)

    # Handle edge cases
    if len(doses) < 2:
        return doses, values

    # Create smooth dose range
    doses_smooth = np.linspace(doses.min(), doses.max(), n_points)

    # Use cubic spline for smooth curve
    cs = CubicSpline(doses, values, bc_type='natural')
    values_smooth = cs(doses_smooth)

    return doses_smooth, values_smooth


def get_protein_row(df, gene_or_protein):
    """
    Find protein row by gene symbol or protein ID.

    Returns the row as a Series, or None if not found.

    [FIX 2.0] Added UniProt entry name matching strategy for proteins like
    STAT5A (gene symbol) which appear as STA5A in UniProt entry names.
    """
    # Try exact match on Protein column
    if 'Protein' in df.columns:
        mask = df['Protein'] == gene_or_protein
        if mask.any():
            return df[mask].iloc[0]

        # [FIX 2.0] Try UniProt entry name pattern match
        # Handles cases like STAT5A -> STA5A_HUMAN
        entry_name = GENE_TO_UNIPROT_ENTRY.get(gene_or_protein, gene_or_protein)
        pattern = f"|{entry_name}_HUMAN"
        mask = df['Protein'].str.contains(pattern, na=False, regex=False)
        if mask.any():
            return df[mask].iloc[0]

        # Also try isoform pattern (|ENTRY-)
        pattern_iso = f"|{entry_name}-"
        mask = df['Protein'].str.contains(pattern_iso, na=False, regex=False)
        if mask.any():
            return df[mask].iloc[0]

        # Try partial match on original gene symbol
        mask = df['Protein'].str.contains(gene_or_protein, na=False, regex=False)
        if mask.any():
            return df[mask].iloc[0]

    # Try Gene column if available
    if 'Gene' in df.columns:
        mask = df['Gene'] == gene_or_protein
        if mask.any():
            return df[mask].iloc[0]

    # Try extracting gene from Protein and matching
    if 'Protein' in df.columns:
        df_temp = df.copy()
        df_temp['_gene'] = df_temp['Protein'].apply(get_gene_from_protein)
        mask = df_temp['_gene'] == gene_or_protein
        if mask.any():
            return df[mask].iloc[0]

    return None


def get_protein_dose_response(df, gene_or_protein, normalize_to_vehicle=False):
    """
    Get dose-response data for a protein.

    Parameters:
    -----------
    df : DataFrame
        Protein expression matrix
    gene_or_protein : str
        Gene symbol or protein ID
    normalize_to_vehicle : bool
        If True, convert to % of Vehicle (100%)

    Returns:
    --------
    dict with means, sems, all values per group, and optionally pct_vehicle
    """
    row = get_protein_row(df, gene_or_protein)
    if row is None:
        return None

    result = {
        'gene': gene_or_protein,
        'means': [],
        'sems': [],
        'all_values': [],
        'groups': GROUP_ORDER,
        'doses': DOSE_VALUES,
    }

    for group in GROUP_ORDER:
        cols = INTENSITY_COLUMNS[group]
        values = [row[col] for col in cols if col in row.index]
        values = [v for v in values if not pd.isna(v)]

        result['all_values'].append(values)
        result['means'].append(np.mean(values) if values else np.nan)
        result['sems'].append(calculate_sem(values))

    # Convert to % of Vehicle if requested
    if normalize_to_vehicle and not any(np.isnan(result['means'])):
        vehicle_mean = result['means'][0]
        # In log2 space: % = 2^(value - vehicle) * 100
        result['pct_vehicle'] = [2**(m - vehicle_mean) * 100 for m in result['means']]
        # SEM in % space (approximation using error propagation)
        result['pct_sems'] = [2**(m - vehicle_mean) * np.log(2) * s * 100
                             for m, s in zip(result['means'], result['sems'])]

    return result


def fit_hill_curve(doses, responses):
    """
    Fit Hill equation (4-parameter logistic) for IC50 estimation.

    y = bottom + (top - bottom) / (1 + (IC50/x)^hill)
    """
    def hill_func(x, bottom, top, ic50, hill):
        return bottom + (top - bottom) / (1 + (ic50 / (x + 1e-10))**hill)

    try:
        # Initial guesses
        bottom_init = min(responses)
        top_init = max(responses)
        ic50_init = np.median(doses[1:])  # Exclude 0
        hill_init = 1

        popt, pcov = curve_fit(
            hill_func, doses, responses,
            p0=[bottom_init, top_init, ic50_init, hill_init],
            bounds=([0, 0, 0.01, 0.1], [np.inf, np.inf, 100, 10]),
            maxfev=5000
        )

        # Calculate R-squared
        predicted = hill_func(np.array(doses), *popt)
        ss_res = np.sum((np.array(responses) - predicted)**2)
        ss_tot = np.sum((np.array(responses) - np.mean(responses))**2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0

        return {
            'bottom': popt[0],
            'top': popt[1],
            'ic50': popt[2],
            'hill': popt[3],
            'r_squared': r_squared,
            'success': True
        }
    except Exception as e:
        return {'success': False, 'error': str(e)}


def detect_biphasic(doses, responses):
    """
    Detect if dose-response is biphasic (non-monotonic).

    Returns True if the response changes direction.
    """
    diffs = np.diff(responses)

    # Check if all diffs have same sign (monotonic)
    if len(diffs) < 2:
        return False

    # Ignore very small differences
    threshold = 0.1 * (max(responses) - min(responses))
    significant_diffs = [d for d in diffs if abs(d) > threshold]

    if len(significant_diffs) < 2:
        return False

    # Check for sign change
    signs = [np.sign(d) for d in significant_diffs]
    return len(set(signs)) > 1


def categorize_expression(fc, bins=EXPRESSION_BINS):
    """Categorize fold change into expression bins."""
    if fc >= bins['High'][0]:
        return 'High'
    elif fc <= bins['Low'][1]:
        return 'Low'
    else:
        return 'Normal'


def hex_to_rgba(hex_color, alpha=0.4):
    """
    Convert hex color to rgba string for plotly.

    Example: '#D62828' -> 'rgba(214,40,40,0.4)'
    """
    hex_color = hex_color.lstrip('#')
    r, g, b = tuple(int(hex_color[i:i+2], 16) for i in (0, 2, 4))
    return f'rgba({r},{g},{b},{alpha})'


#===============================================================================
# DATA LOADING FUNCTIONS
#===============================================================================

def load_qrilc_matrix():
    """
    Load QRILC log2 imputed matrix.

    Returns DataFrame with 6,123 proteins, no missing values.
    """
    file_path = INPUT_FILES['matrix_qrilc_log2']
    print(f"  Loading QRILC matrix: {file_path}")

    df = pd.read_csv(file_path, sep='\t')
    print(f"    Loaded {len(df)} proteins")

    return df


def load_category_proteins(category='B'):
    """
    Load Category B or C protein list.

    Parameters:
    -----------
    category : str
        'B' for Dose-Dependent Depletion (9 proteins)
        'C' for Treatment-Induced (8 proteins)

    Returns:
    --------
    list : Protein IDs
    """
    if category.upper() == 'B':
        file_path = INPUT_FILES['cat_dose_depletion']
    elif category.upper() == 'C':
        file_path = INPUT_FILES['cat_treatment_induced']
    else:
        raise ValueError(f"Unknown category: {category}")

    with open(file_path, 'r') as f:
        proteins = [line.strip() for line in f if line.strip()]

    print(f"  Loaded {len(proteins)} Category {category} proteins")
    return proteins


def load_anova_results():
    """Load ANOVA dose-effect results."""
    file_path = INPUT_FILES['anova']
    print(f"  Loading ANOVA results: {file_path}")

    df = pd.read_csv(file_path, sep='\t')
    print(f"    Loaded {len(df)} proteins")

    return df


def load_linear_trend_results():
    """Load linear trend test results."""
    file_path = INPUT_FILES['linear_trend']
    print(f"  Loading linear trend results: {file_path}")

    df = pd.read_csv(file_path, sep='\t')
    print(f"    Loaded {len(df)} proteins")

    return df


def load_deqms_master():
    """Load differential expression master file."""
    file_path = INPUT_FILES['de_master']
    print(f"  Loading DE master: {file_path}")

    df = pd.read_csv(file_path, sep='\t')
    print(f"    Loaded {len(df)} proteins")

    return df


#===============================================================================
# FIGURE FUNCTIONS: Priority Protein Dose-Response (4.1-4.9)
#===============================================================================

# Pathway definitions for cumulative dose-response analysis (Fig 4.1)
PRIORITY_PATHWAYS = {
    'JAK_STAT': {
        'name': 'JAK-STAT',
        'proteins': ['STAT3', 'STAT5A', 'STAT5B', 'JAK1', 'STAT1', 'STAT2', 'STAT4', 'STAT6'],
        'color': '#E63946',  # Red
    },
    'PI3K_AKT': {
        'name': 'PI3K-AKT',
        'proteins': ['AKT1', 'AKT2', 'AKT3', 'PTEN', 'GSK3A', 'GSK3B', 'PIK3CA', 'PIK3CB', 'PIK3CD'],
        'color': '#457B9D',  # Steel blue
    },
    'MAPK': {
        'name': 'MAPK',
        'proteins': ['MAPK1', 'MAPK3', 'MAP2K1', 'MAP2K2', 'RAF1', 'BRAF'],
        'color': '#2A9D8F',  # Teal
    },
    'mTOR': {
        'name': 'mTOR',
        'proteins': ['MTOR', 'RPTOR', 'RICTOR', 'TSC1', 'TSC2'],
        'color': '#E9C46A',  # Gold
    },
    'TCR_signaling': {
        'name': 'TCR Signaling',
        'proteins': ['ZAP70', 'LCK', 'FYN', 'LAT', 'SLP76', 'ITK', 'PLCG1'],
        'color': '#F4A261',  # Orange
    },
    'Immune_checkpoint': {
        'name': 'Immune Checkpoint',
        'proteins': ['PDCD1', 'CD274', 'CTLA4', 'LAG3', 'HAVCR2', 'TIGIT', 'CD28'],
        'color': '#8338EC',  # Purple
    },
    'NFkB': {
        'name': 'NFkB',
        'proteins': ['NFKB1', 'NFKB2', 'RELA', 'RELB', 'REL', 'NFKBIA', 'IKBKA', 'IKBKB'],
        'color': '#3A86FF',  # Blue
    },
    'PAK_Rho': {
        'name': 'PAK-Rho GTPase',
        'proteins': ['PAK1', 'PAK2', 'CDC42', 'RAC1', 'RHOA', 'ROCK1', 'ROCK2'],
        'color': '#264653',  # Dark teal
    },
}

# Pathway hierarchy definitions for weighted aggregation
# Position weights: upstream=1.5 (amplified effect), central=1.0, downstream=0.5 (diluted effect)
PATHWAY_HIERARCHY = {
    'JAK_STAT': {
        'upstream': ['JAK1'],                              # Receptor-proximal kinase
        'central': ['STAT3', 'STAT5A', 'STAT5B'],         # Core transcription factors
        'downstream': ['STAT1', 'STAT2', 'STAT4', 'STAT6'], # Secondary STATs
    },
    'PI3K_AKT': {
        'upstream': ['PIK3CA', 'PIK3CB', 'PIK3CD'],       # PI3K catalytic subunits
        'central': ['AKT1', 'AKT2', 'AKT3', 'PTEN'],      # Core kinases + regulator
        'downstream': ['GSK3A', 'GSK3B'],                  # AKT substrates
    },
    'MAPK': {
        'upstream': ['RAF1', 'BRAF'],                      # MAP3K level
        'central': ['MAP2K1', 'MAP2K2'],                   # MAP2K level
        'downstream': ['MAPK1', 'MAPK3'],                  # ERK1/2
    },
    'mTOR': {
        'upstream': ['TSC1', 'TSC2'],                      # mTOR regulators
        'central': ['MTOR'],                               # Core kinase
        'downstream': ['RPTOR', 'RICTOR'],                 # Complex components
    },
    'TCR_signaling': {
        'upstream': ['LCK', 'FYN'],                        # Src family kinases
        'central': ['ZAP70', 'LAT'],                       # Proximal signaling
        'downstream': ['SLP76', 'ITK', 'PLCG1'],          # Downstream effectors
    },
    'Immune_checkpoint': {
        'upstream': ['PDCD1', 'CTLA4'],                    # Primary checkpoints
        'central': ['CD274', 'LAG3', 'HAVCR2'],           # Secondary checkpoints
        'downstream': ['TIGIT', 'CD28'],                   # Co-stimulatory
    },
    'NFkB': {
        'upstream': ['IKBKA', 'IKBKB'],                    # IKK kinases
        'central': ['NFKB1', 'NFKB2', 'RELA'],            # Core transcription factors
        'downstream': ['RELB', 'REL', 'NFKBIA'],          # Secondary + inhibitor
    },
    'PAK_Rho': {
        'upstream': ['CDC42', 'RAC1'],                     # GTPase activators
        'central': ['PAK1', 'PAK2'],                       # PAK kinases
        'downstream': ['RHOA', 'ROCK1', 'ROCK2'],         # RhoA pathway
    },
}

POSITION_WEIGHTS = {'upstream': 1.5, 'central': 1.0, 'downstream': 0.5}

# Pro-inflammatory vs anti-inflammatory protein classification (for Fig 4.22)
INFLAMMATION_PROTEINS = {
    'pro_inflammatory': [
        # NF-kB pathway activation
        'NFKB1', 'NFKB2', 'RELA', 'RELB', 'REL',
        # Pro-inflammatory STATs (Th1-associated)
        'STAT1', 'STAT4',
        # Pro-apoptotic / stress response
        'BAX', 'BAK1', 'BID', 'BBC3', 'PMAIP1',
        'CASP3', 'CASP8', 'CASP9',
        # Inflammasome components
        'NLRP3', 'PYCARD', 'CASP1',
        # Pro-inflammatory signaling
        'MAPK14', 'MAPK8', 'MAPK9',  # p38, JNK
        'RIPK1', 'RIPK3',
    ],
    'anti_inflammatory': [
        # STAT3/5 (Th2/Treg-associated, immunosuppressive in T-cell lymphoma)
        'STAT3', 'STAT5A', 'STAT5B', 'STAT6',
        # Anti-apoptotic (survival/tolerance)
        'BCL2', 'BCL2L1', 'MCL1', 'XIAP', 'BIRC3', 'BIRC2',
        # Regulatory T-cell associated
        'FOXP3', 'CTLA4', 'IL2RA',
        # Negative regulators of inflammation
        'SOCS1', 'SOCS3', 'NFKBIA', 'NFKBIB',
        # Immunosuppressive signaling
        'TGFB1', 'SMAD2', 'SMAD3', 'SMAD4',
        # Survival kinases
        'AKT1', 'AKT2', 'PIK3CA',
    ],
}


def get_pathway_dose_response(df_qrilc, pathway_proteins):
    """
    Calculate cumulative pathway dose-response by averaging all detected proteins.

    Returns dict with means and SEMs per dose for the pathway.
    """
    pathway_data = []
    detected_proteins = []

    for protein in pathway_proteins:
        data = get_protein_dose_response(df_qrilc, protein)
        if data is not None and not any(np.isnan(data['means'])):
            pathway_data.append(data['means'])
            detected_proteins.append(protein)

    if not pathway_data:
        return None, []

    # Stack all protein dose-response curves
    pathway_matrix = np.array(pathway_data)  # Shape: (n_proteins, 4 doses)

    # Calculate pathway-level mean and SEM across proteins
    pathway_means = np.mean(pathway_matrix, axis=0)
    pathway_sems = np.std(pathway_matrix, axis=0, ddof=1) / np.sqrt(len(pathway_data)) if len(pathway_data) > 1 else np.zeros(4)

    return {
        'means': pathway_means,
        'sems': pathway_sems,
        'n_proteins': len(detected_proteins),
    }, detected_proteins


def get_weighted_pathway_dose_response(df_qrilc, pathway_key, df_stats=None):
    """
    Calculate weighted pathway dose-response using combined weighting:
    weight = significance_weight × effect_weight × position_weight

    This approach properly accounts for pathway hierarchy where:
    - Upstream proteins (weight 1.5): Changes amplify downstream effects
    - Central proteins (weight 1.0): Core pathway components
    - Downstream proteins (weight 0.5): Effects are diluted

    Parameters:
    -----------
    df_qrilc : DataFrame
        Protein expression matrix
    pathway_key : str
        Key from PRIORITY_PATHWAYS (e.g., 'JAK_STAT', 'PAK_Rho')
    df_stats : DataFrame, optional
        DataFrame with FDR and logFC for each protein (for significance weighting)

    Returns:
    --------
    dict with pct_vehicle, pct_sem, n_proteins, proteins_used, weights
    """
    if pathway_key not in PRIORITY_PATHWAYS:
        return None

    pathway_info = PRIORITY_PATHWAYS[pathway_key]
    hierarchy = PATHWAY_HIERARCHY.get(pathway_key, {})

    protein_data = []

    for protein in pathway_info['proteins']:
        data = get_protein_dose_response(df_qrilc, protein, normalize_to_vehicle=True)
        if data is None or 'pct_vehicle' not in data:
            continue

        # Get position weight based on pathway hierarchy
        pos_weight = 0.5  # default to downstream
        for level, level_proteins in hierarchy.items():
            if protein in level_proteins:
                pos_weight = POSITION_WEIGHTS[level]
                break

        # Get significance weight (FDR-based)
        fdr = 0.5  # default for non-significant
        if df_stats is not None:
            protein_stats = get_protein_row(df_stats, protein)
            if protein_stats is not None:
                # Try different column names for FDR
                for col in ['sca.adj.pval', 'adj.P.Val', 'FDR', 'padj']:
                    if col in protein_stats.index:
                        fdr = protein_stats[col]
                        break
        sig_weight = -np.log10(fdr + 0.001)  # Higher for lower FDR
        sig_weight = max(0.1, min(sig_weight / 3.0, 1.0))  # Normalize to ~0.1-1.0 range

        # Get effect size weight (|pct change from 100%| at 10µM)
        pct_change = abs(data['pct_vehicle'][-1] - 100) / 100  # Proportional change
        eff_weight = max(0.1, min(pct_change * 2, 1.0))  # Cap at 1.0

        # Combined weight = position × significance × effect
        total_weight = pos_weight * sig_weight * eff_weight

        protein_data.append({
            'protein': protein,
            'pct_vehicle': data['pct_vehicle'],
            'pct_sems': data['pct_sems'],
            'weight': total_weight,
            'position_weight': pos_weight,
            'sig_weight': sig_weight,
            'effect_weight': eff_weight,
        })

    if not protein_data:
        return None

    # Weighted aggregation
    weights = np.array([p['weight'] for p in protein_data])
    weights = weights / weights.sum()  # Normalize to sum=1

    pct_matrix = np.array([p['pct_vehicle'] for p in protein_data])
    weighted_mean = np.sum(pct_matrix * weights[:, np.newaxis], axis=0)

    # Weighted SEM (propagation of uncertainties)
    sem_matrix = np.array([p['pct_sems'] for p in protein_data])
    weighted_sem = np.sqrt(np.sum((weights[:, np.newaxis] * sem_matrix)**2, axis=0))

    return {
        'pct_vehicle': weighted_mean.tolist(),
        'pct_sem': weighted_sem.tolist(),
        'n_proteins': len(protein_data),
        'proteins_used': [p['protein'] for p in protein_data],
        'weights': {p['protein']: round(p['weight'], 3) for p in protein_data},
    }


def fig_4_1_dose_response_priority(df_qrilc, df_stats=None):
    """
    Figure 4.1: Weighted pathway dose-response curves.

    Uses hierarchical weighting: Combined (significance × effect × position)
    - Upstream proteins weighted 1.5× (changes amplify downstream)
    - Central proteins weighted 1.0× (core pathway components)
    - Downstream proteins weighted 0.5× (effects are diluted)

    Y-axis: % of Vehicle (100%)
    Shaded regions: Smoothed using cubic spline interpolation
    """
    print_subsection("Figure 4.1: Weighted Pathway Dose-Response")

    fig, ax = plt.subplots(figsize=(12, 8))

    plotted_pathways = []

    # Pathways to exclude from this figure (can skew the graph)
    EXCLUDE_PATHWAYS = ['TCR_signaling', 'Immune_checkpoint']

    for pathway_key, pathway_info in PRIORITY_PATHWAYS.items():
        # Skip excluded pathways
        if pathway_key in EXCLUDE_PATHWAYS:
            print(f"    Skipping {pathway_info['name']}: excluded from cumulative plot")
            continue

        # Use weighted pathway aggregation
        data = get_weighted_pathway_dose_response(df_qrilc, pathway_key, df_stats)

        if data is None or data['n_proteins'] < 2:
            print(f"    Skipping {pathway_info['name']}: insufficient proteins")
            continue

        color = pathway_info['color']
        label = f"{pathway_info['name']} (n={data['n_proteins']})"

        pct_vehicle = np.array(data['pct_vehicle'])
        pct_sem = np.array(data['pct_sem'])

        # Smooth interpolation for nice shaded regions
        doses_smooth, means_smooth = smooth_dose_response(DOSE_VALUES, pct_vehicle)
        _, lower_smooth = smooth_dose_response(DOSE_VALUES, pct_vehicle - pct_sem)
        _, upper_smooth = smooth_dose_response(DOSE_VALUES, pct_vehicle + pct_sem)

        # Smooth shaded region
        ax.fill_between(doses_smooth, lower_smooth, upper_smooth,
                       color=color, alpha=0.15, zorder=3)

        # Smooth line
        ax.plot(doses_smooth, means_smooth, color=color, linewidth=2.5, zorder=5)

        # Original data points as markers
        ax.plot(DOSE_VALUES, pct_vehicle, 'o', color=color, markersize=8,
               label=label, zorder=6)

        plotted_pathways.append((pathway_info['name'], data['n_proteins'], data['weights']))
        print(f"    {pathway_info['name']}: {data['n_proteins']} proteins (weights: {list(data['weights'].keys())})")

    # Reference line at 100% (Vehicle baseline)
    ax.axhline(100, ls='--', color='gray', alpha=0.5, linewidth=1, label='Vehicle (100%)')

    ax.set_xlabel('IQDMA Concentration (µM)', fontsize=12)
    ax.set_ylabel('% Expression', fontsize=12)
    ax.set_title('Weighted Pathway Dose-Response\n(Hierarchical weighting: Position × Significance × Effect)',
                fontsize=14, fontweight='bold')
    ax.set_xticks(DOSE_VALUES)
    ax.set_xticklabels(DOSE_LABELS)
    ax.set_ylim(60, 110)  # 60-110% range
    ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), framealpha=0.9, fontsize=9)
    ax.grid(True, alpha=0.3)

    # Add method note
    fig.text(0.99, 0.01,
            'Weighting: upstream=1.5×, central=1.0×, downstream=0.5× | Smooth: cubic spline | n=3 (n=2 for 10µM)',
            fontsize=7, ha='right', va='bottom', style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_4_1_dose_response_priority', output_subdir='dose_response')
    plt.close(fig)

    print(f"    Plotted {len(plotted_pathways)} pathways with weighted aggregation")
    print("    Saved: fig_4_1_dose_response_priority.png")


def fig_4_2_to_4_8_individual_proteins(df_qrilc, df_anova=None, df_trend=None):
    """
    Figures 4.2-4.8: Individual dose-response plots for each priority protein.

    Each plot shows: line + shaded SEM region + individual replicate points.
    Includes statistical annotations: ANOVA p-value, linear trend, Pearson r.
    """
    print_subsection("Figures 4.2-4.8: Individual Priority Protein Plots")

    protein_fig_map = {
        'STAT3': '4_2',
        'STAT5A': '4_3',
        'STAT5B': '4_4',
        'PAK1': '4_5',
        'PAK2': '4_6',
        'CDC42': '4_7',
        'RAC1': '4_8',
    }

    for protein, fig_num in protein_fig_map.items():
        data = get_protein_dose_response(df_qrilc, protein, normalize_to_vehicle=True)

        if data is None or 'pct_vehicle' not in data:
            print(f"    WARNING: {protein} not found or normalization failed")
            continue

        fig, ax = plt.subplots(figsize=(8, 6))

        color = PRIORITY_PROTEIN_COLORS.get(protein, '#888888')

        # Convert individual points to % of Vehicle
        vehicle_mean = data['means'][0]
        for i, (dose, values) in enumerate(zip(DOSE_VALUES, data['all_values'])):
            # Convert log2 values to % of vehicle mean
            pct_values = [2**(v - vehicle_mean) * 100 for v in values]
            jitter = np.random.uniform(-0.15, 0.15, len(pct_values))
            ax.scatter(
                [dose + j for j in jitter], pct_values,
                c=GROUP_COLORS[GROUP_ORDER[i]], alpha=0.6, s=60,
                edgecolors='white', linewidth=0.5, zorder=5
            )

        # Plot mean line with smoothed shaded SEM region (% of Vehicle)
        pct_vehicle = np.array(data['pct_vehicle'])
        pct_sems = np.array(data['pct_sems'])
        doses = np.array(DOSE_VALUES)

        # Smooth interpolation for nice curves
        doses_smooth, means_smooth = smooth_dose_response(doses, pct_vehicle)
        _, lower_smooth = smooth_dose_response(doses, pct_vehicle - pct_sems)
        _, upper_smooth = smooth_dose_response(doses, pct_vehicle + pct_sems)

        # Smooth shaded region
        ax.fill_between(doses_smooth, lower_smooth, upper_smooth, color=color, alpha=0.15, zorder=3)

        # Smooth line
        ax.plot(doses_smooth, means_smooth, color=color, linewidth=2.5, zorder=9)

        # Original data points as markers
        ax.plot(doses, pct_vehicle, 's', color=color, markersize=10,
               zorder=10, label=f'{protein} (Mean ± SEM)')

        # Reference line at 100%
        ax.axhline(100, ls='--', color='gray', alpha=0.5, linewidth=1)

        ax.set_xlabel('IQDMA Concentration (µM)', fontsize=12)
        ax.set_ylabel('% Expression', fontsize=12)
        ax.set_xticks(DOSE_VALUES)
        ax.set_xticklabels(DOSE_LABELS)
        ax.legend(loc='upper left')
        ax.grid(True, alpha=0.3)

        # Calculate Pearson correlation with dose
        pearson_r, pearson_p = stats.pearsonr(
            np.repeat(DOSE_VALUES, [len(v) for v in data['all_values']]),
            np.concatenate(data['all_values'])
        )

        # Look up ANOVA and linear trend statistics
        anova_p = None
        trend_p = None

        if df_anova is not None and 'Gene' in df_anova.columns:
            mask = df_anova['Gene'].str.contains(protein, na=False, regex=False)
            if mask.any():
                anova_p = df_anova.loc[mask, 'adj.P.Val'].iloc[0]

        if df_trend is not None and 'Gene' in df_trend.columns:
            mask = df_trend['Gene'].str.contains(protein, na=False, regex=False)
            if mask.any():
                trend_p = df_trend.loc[mask, 'adj.P.Val'].iloc[0]

        # Build statistics text
        stats_text = f"Pearson r = {pearson_r:.3f}"
        if anova_p is not None:
            stats_text += f"\nANOVA p = {anova_p:.3f}"
        if trend_p is not None:
            stats_text += f"\nTrend p = {trend_p:.3f}"

        # Add statistics annotation box
        ax.text(0.98, 0.02, stats_text, transform=ax.transAxes,
               fontsize=9, verticalalignment='bottom', horizontalalignment='right',
               bbox=dict(boxstyle='round', facecolor='white', edgecolor='gray', alpha=0.8))

        # Special formatting for CDC42
        if protein == 'CDC42':
            ax.set_facecolor('#FFF8F0')
            ax.set_title(
                f'{protein} Dose-Response\n(FDR = 0.032 - Significant)',
                fontsize=14, fontweight='bold', color='#F77F00'
            )
        elif protein == 'RAC1':
            ax.set_title(
                f'{protein} Dose-Response\n(Paradoxical Increase)',
                fontsize=14, fontweight='bold'
            )
        else:
            ax.set_title(f'{protein} Dose-Response', fontsize=14, fontweight='bold')

        # Add n=2 caveat
        fig.text(0.99, 0.01, 'Shaded region = SEM | n=3 per group (n=2 for 10µM)',
                fontsize=8, ha='right', va='bottom', style='italic', color='gray')

        plt.tight_layout()
        save_figure(fig, f'fig_{fig_num}_dose_response_{protein}', output_subdir='dose_response')
        plt.close(fig)

        print(f"    Saved: fig_{fig_num}_dose_response_{protein}.png")


def fig_4_9_dose_response_grid(df_qrilc):
    """
    Figure 4.9: 4x2 grid of all 8 priority proteins.

    Each panel shows dose-response with shaded SEM region and individual points.
    Y-axis: % of Vehicle (100% = Vehicle baseline).
    """
    print_subsection("Figure 4.9: Priority Protein Grid (4x2)")

    fig, axes = plt.subplots(4, 2, figsize=(12, 16), sharex=True)
    axes = axes.flatten()

    for i, protein in enumerate(CORE_PRIORITY_PROTEINS):
        ax = axes[i]
        data = get_protein_dose_response(df_qrilc, protein, normalize_to_vehicle=True)

        if data is None:
            ax.text(0.5, 0.5, f'{protein}\nNot Found', ha='center', va='center',
                   transform=ax.transAxes, fontsize=12)
            continue

        color = PRIORITY_PROTEIN_COLORS.get(protein, '#888888')

        # Get vehicle mean for normalization
        vehicle_mean = data['means'][0]

        # Plot individual points as % of Vehicle
        for j, (dose, values) in enumerate(zip(DOSE_VALUES, data['all_values'])):
            pct_values = [2**(v - vehicle_mean) * 100 for v in values]
            jitter = np.random.uniform(-0.12, 0.12, len(values))
            ax.scatter(
                [dose + jit for jit in jitter], pct_values,
                c=GROUP_COLORS[GROUP_ORDER[j]], alpha=0.5, s=40,
                edgecolors='white', linewidth=0.3
            )

        # Use % of Vehicle data
        pct_vehicle = np.array(data['pct_vehicle'])
        pct_sems = np.array(data['pct_sems'])
        doses = np.array(DOSE_VALUES)

        # Smooth interpolation
        doses_smooth, means_smooth = smooth_dose_response(doses, pct_vehicle)
        _, lower_smooth = smooth_dose_response(doses, pct_vehicle - pct_sems)
        _, upper_smooth = smooth_dose_response(doses, pct_vehicle + pct_sems)

        # Smooth shaded region and line
        ax.fill_between(doses_smooth, lower_smooth, upper_smooth, color=color, alpha=0.15, zorder=3)
        ax.plot(doses_smooth, means_smooth, color=color, linewidth=2, zorder=9)
        ax.plot(doses, pct_vehicle, 's', color=color, markersize=8, zorder=10)

        # Add 100% reference line
        ax.axhline(100, ls='--', color='gray', alpha=0.5, linewidth=1)

        # Highlight CDC42
        if protein == 'CDC42':
            ax.set_facecolor('#FFF8F0')
            ax.set_title(f'{protein} *', fontsize=12, fontweight='bold', color='#F77F00')
        else:
            ax.set_title(protein, fontsize=12, fontweight='bold')

        ax.set_xticks(DOSE_VALUES)
        ax.grid(True, alpha=0.3)

        if i >= 6:  # Bottom row
            ax.set_xticklabels(DOSE_LABELS, rotation=45, ha='right')

        if i % 2 == 0:  # Left column
            ax.set_ylabel('% Expression', fontsize=10)

    fig.suptitle(
        'Priority Protein Dose-Response Grid\n(* CDC42: Only FDR-significant, p=0.032)',
        fontsize=14, fontweight='bold', y=1.02
    )

    # Add n=2 caveat
    fig.text(0.99, 0.01, 'Shaded region = SEM | 100% = Vehicle | n=3 per group (n=2 for 10µM)',
            fontsize=8, ha='right', va='bottom', style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_4_9_dose_response_grid', output_subdir='dose_response')
    plt.close(fig)

    print("    Saved: fig_4_9_dose_response_grid.png")


#===============================================================================
# FIGURE FUNCTIONS: Statistical Trend Analysis (4.10-4.12)
#===============================================================================

def fig_4_10_category_bc_dose_response(df_qrilc):
    """
    Figure 4.10: Category B (Dose-Dependent Depletion) and Category C (Treatment-Induced) dose-response.

    Shows dose-response curves for Category B (9 proteins) and Category C (8 proteins)
    with shaded SEM regions. Y-axis: % of Vehicle (100% = Vehicle baseline).
    """
    print_subsection("Figure 4.10: Category B/C Dose-Response")

    # Load Category B and C proteins
    cat_b_proteins = load_category_proteins('B')
    cat_c_proteins = load_category_proteins('C')

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Left panel: Category B - Dose-Dependent Depletion
    ax1 = axes[0]

    b_data_all = []
    b_genes = []
    for protein_id in cat_b_proteins:
        data = get_protein_dose_response(df_qrilc, protein_id)
        if data is not None and not any(np.isnan(data['means'])):
            # Convert to % of Vehicle: 2^(log2FC) * 100
            baseline = data['means'][0]
            pct_vehicle = [2**(m - baseline) * 100 for m in data['means']]
            b_data_all.append(pct_vehicle)
            b_genes.append(get_gene_from_protein(protein_id))

    if b_data_all:
        b_matrix = np.array(b_data_all)
        b_mean = np.mean(b_matrix, axis=0)
        b_sem = np.std(b_matrix, axis=0, ddof=1) / np.sqrt(len(b_data_all)) if len(b_data_all) > 1 else np.zeros(4)

        # Smooth interpolation for mean curve
        doses_smooth, b_mean_smooth = smooth_dose_response(DOSE_VALUES, b_mean)
        _, lower_smooth = smooth_dose_response(DOSE_VALUES, b_mean - b_sem)
        _, upper_smooth = smooth_dose_response(DOSE_VALUES, b_mean + b_sem)

        # Plot smoothed mean with shaded SEM region
        ax1.fill_between(doses_smooth, lower_smooth, upper_smooth, color='#1D3557', alpha=0.15)
        ax1.plot(doses_smooth, b_mean_smooth, color='#1D3557', linewidth=2.5, zorder=5)
        ax1.plot(DOSE_VALUES, b_mean, 'o', color='#1D3557', markersize=10,
                label=f'Category B Mean (n={len(b_genes)})', zorder=6)

        # Plot individual protein traces (smoothed, light)
        for i, (pct, gene) in enumerate(zip(b_data_all, b_genes)):
            _, pct_smooth = smooth_dose_response(DOSE_VALUES, pct)
            ax1.plot(doses_smooth, pct_smooth, '--', color='#1D3557', alpha=0.3, linewidth=1)
            # Label the last point for each protein
            ax1.annotate(gene, xy=(10, pct[-1]), fontsize=7, alpha=0.6,
                        xytext=(3, 0), textcoords='offset points', va='center')

    ax1.axhline(100, ls='--', color='gray', alpha=0.5, linewidth=1)  # Vehicle reference
    ax1.axhline(67, ls=':', color='gray', alpha=0.3)  # 1.5-fold down threshold
    ax1.set_xlabel('IQDMA Concentration (µM)', fontsize=12)
    ax1.set_ylabel('% Expression', fontsize=12)
    ax1.set_title('Category B: Dose-Dependent Depletion\n(IQDMA Targets)', fontsize=13, fontweight='bold')
    ax1.set_xticks(DOSE_VALUES)
    ax1.set_xticklabels(DOSE_LABELS)
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc='lower left')

    # Right panel: Category C - Treatment-Induced
    ax2 = axes[1]

    c_data_all = []
    c_genes = []
    for protein_id in cat_c_proteins:
        data = get_protein_dose_response(df_qrilc, protein_id)
        if data is not None and not any(np.isnan(data['means'])):
            # Convert to % of Vehicle: 2^(log2FC) * 100
            baseline = data['means'][0]
            pct_vehicle = [2**(m - baseline) * 100 for m in data['means']]
            c_data_all.append(pct_vehicle)
            c_genes.append(get_gene_from_protein(protein_id))

    if c_data_all:
        c_matrix = np.array(c_data_all)
        c_mean = np.mean(c_matrix, axis=0)
        c_sem = np.std(c_matrix, axis=0, ddof=1) / np.sqrt(len(c_data_all)) if len(c_data_all) > 1 else np.zeros(4)

        # Smooth interpolation for mean curve
        doses_smooth, c_mean_smooth = smooth_dose_response(DOSE_VALUES, c_mean)
        _, lower_smooth = smooth_dose_response(DOSE_VALUES, c_mean - c_sem)
        _, upper_smooth = smooth_dose_response(DOSE_VALUES, c_mean + c_sem)

        # Plot smoothed mean with shaded SEM region
        ax2.fill_between(doses_smooth, lower_smooth, upper_smooth, color='#D62828', alpha=0.15)
        ax2.plot(doses_smooth, c_mean_smooth, color='#D62828', linewidth=2.5, zorder=5)
        ax2.plot(DOSE_VALUES, c_mean, 'o', color='#D62828', markersize=10,
                label=f'Category C Mean (n={len(c_genes)})', zorder=6)

        # Plot individual protein traces (smoothed, light)
        for i, (pct, gene) in enumerate(zip(c_data_all, c_genes)):
            _, pct_smooth = smooth_dose_response(DOSE_VALUES, pct)
            ax2.plot(doses_smooth, pct_smooth, '--', color='#D62828', alpha=0.3, linewidth=1)
            # Label the last point for each protein
            ax2.annotate(gene, xy=(10, pct[-1]), fontsize=7, alpha=0.6,
                        xytext=(3, 0), textcoords='offset points', va='center')

    ax2.axhline(100, ls='--', color='gray', alpha=0.5, linewidth=1)  # Vehicle reference
    ax2.axhline(150, ls=':', color='gray', alpha=0.3)  # 1.5-fold up threshold
    ax2.set_xlabel('IQDMA Concentration (µM)', fontsize=12)
    ax2.set_ylabel('% Expression', fontsize=12)
    ax2.set_title('Category C: Treatment-Induced\n(Drug Response Markers)', fontsize=13, fontweight='bold')
    ax2.set_xticks(DOSE_VALUES)
    ax2.set_xticklabels(DOSE_LABELS)
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc='upper left')

    # Add n=2 caveat
    fig.text(0.99, 0.01, 'Shaded region = SEM | 100% = Vehicle | n=3 per group (n=2 for 10µM)',
            fontsize=8, ha='right', va='bottom', style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_4_10_category_bc_dose_response', output_subdir='dose_response')
    plt.close(fig)

    print(f"    Category B: {len(b_genes)} proteins plotted")
    print(f"    Category C: {len(c_genes)} proteins plotted")
    print("    Saved: fig_4_10_category_bc_dose_response.png")


def fig_4_11_quadratic_trend(df_qrilc, df_trend):
    """
    Figure 4.11: Detection of non-linear (quadratic) dose responses.

    Compare linear vs quadratic fit R-squared for proteins with dose-dependent changes.
    Fixed axis scaling and improved visualization.
    """
    print_subsection("Figure 4.11: Quadratic Trend Detection")

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Calculate linear and quadratic fits for each protein
    r2_linear = []
    r2_quadratic = []
    proteins = []
    logfc_values = []

    # Work through all proteins in QRILC matrix directly (not using df_trend which may have issues)
    for idx, row in df_qrilc.iterrows():
        protein = row.get('Protein', str(idx))
        data = get_protein_dose_response(df_qrilc, protein)

        if data is None or any(np.isnan(data['means'])):
            continue

        doses = np.array(DOSE_VALUES)
        responses = np.array(data['means'])

        # Skip proteins with near-zero variance (flat response)
        response_range = np.max(responses) - np.min(responses)
        if response_range < 0.1:  # Less than 0.1 log2 change
            continue

        # Linear fit
        try:
            slope, intercept, r_lin, p, se = stats.linregress(doses, responses)
            r2_lin = max(0, r_lin**2)  # Ensure non-negative
        except:
            continue

        # Quadratic fit
        try:
            coeffs = np.polyfit(doses, responses, 2)
            predicted = np.polyval(coeffs, doses)
            ss_res = np.sum((responses - predicted)**2)
            ss_tot = np.sum((responses - np.mean(responses))**2)
            r2_quad = max(0, 1 - (ss_res / ss_tot)) if ss_tot > 0 else 0
        except:
            continue

        r2_linear.append(r2_lin)
        r2_quadratic.append(r2_quad)
        proteins.append(protein)
        logfc_values.append(responses[-1] - responses[0])  # 10uM vs Vehicle

    r2_linear = np.array(r2_linear)
    r2_quadratic = np.array(r2_quadratic)

    if len(r2_linear) == 0:
        print("    WARNING: No proteins passed filtering criteria")
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, 'Insufficient data for quadratic trend analysis',
               ha='center', va='center', fontsize=12)
        plt.tight_layout()
        save_figure(fig, 'fig_4_11_quadratic_trend', output_subdir='dose_response')
        plt.close(fig)
        return

    # Left panel: R2 comparison scatter
    ax1 = axes[0]

    # Color by which model fits better (use 0.1 threshold for clearer distinction)
    better_quad = r2_quadratic > r2_linear + 0.1  # Quadratic notably better
    better_linear = r2_linear > r2_quadratic + 0.1  # Linear notably better
    similar = ~(better_quad | better_linear)  # Similar fit

    ax1.scatter(r2_linear[similar], r2_quadratic[similar],
               c='#AAAAAA', alpha=0.4, s=20, label=f'Similar ({similar.sum()})')
    ax1.scatter(r2_linear[better_linear], r2_quadratic[better_linear],
               c='#3D85C6', alpha=0.6, s=30, label=f'Linear better ({better_linear.sum()})')
    ax1.scatter(r2_linear[better_quad], r2_quadratic[better_quad],
               c='#F77F00', alpha=0.7, s=40, label=f'Quadratic better ({better_quad.sum()})')

    ax1.plot([0, 1], [0, 1], 'k--', alpha=0.5, linewidth=1)
    ax1.set_xlabel('R² (Linear Model)', fontsize=12)
    ax1.set_ylabel('R² (Quadratic Model)', fontsize=12)
    ax1.set_title(f'Model Comparison: Linear vs Quadratic\n(n={len(r2_linear)} proteins with >0.1 log2 range)',
                 fontweight='bold')
    ax1.legend(loc='lower right', fontsize=9)
    ax1.set_xlim(-0.02, 1.02)
    ax1.set_ylim(-0.02, 1.02)
    ax1.set_aspect('equal')
    ax1.grid(True, alpha=0.3)

    # Right panel: Improvement histogram with proper binning
    ax2 = axes[1]

    improvement = r2_quadratic - r2_linear

    # Calculate appropriate bin range
    imp_min, imp_max = improvement.min(), improvement.max()
    bins = np.linspace(max(imp_min, -0.5), min(imp_max, 0.5), 40)

    n, bins_out, patches = ax2.hist(improvement, bins=bins, color='#3D85C6',
                                    edgecolor='black', linewidth=0.5, alpha=0.7)

    # Color bars differently based on improvement
    for i, patch in enumerate(patches):
        bin_center = (bins_out[i] + bins_out[i+1]) / 2
        if bin_center > 0.1:
            patch.set_facecolor('#F77F00')
        elif bin_center < -0.1:
            patch.set_facecolor('#1D3557')

    ax2.axvline(0, color='black', linestyle='-', linewidth=1.5)
    ax2.axvline(0.1, color='#F77F00', linestyle='--', linewidth=2, label='+0.1 threshold')
    ax2.axvline(-0.1, color='#1D3557', linestyle='--', linewidth=2, label='-0.1 threshold')

    ax2.set_xlabel('ΔR² (Quadratic - Linear)', fontsize=12)
    ax2.set_ylabel('Number of Proteins', fontsize=12)
    ax2.set_title('Model Improvement Distribution', fontweight='bold')
    ax2.legend(loc='upper right', fontsize=9)
    ax2.grid(True, alpha=0.3, axis='y')

    # Add summary statistics
    pct_quad_better = 100 * better_quad.sum() / len(r2_linear)
    pct_linear_better = 100 * better_linear.sum() / len(r2_linear)
    summary_text = f'Quadratic better: {pct_quad_better:.1f}%\nLinear better: {pct_linear_better:.1f}%'
    ax2.text(0.02, 0.98, summary_text, transform=ax2.transAxes, fontsize=9,
            va='top', ha='left', bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

    plt.tight_layout()
    save_figure(fig, 'fig_4_11_quadratic_trend', output_subdir='dose_response')
    plt.close(fig)

    print(f"    Proteins analyzed: {len(r2_linear)}")
    print(f"    Non-linear (quadratic better): {better_quad.sum()} ({pct_quad_better:.1f}%)")
    print(f"    Linear adequate: {better_linear.sum()} ({pct_linear_better:.1f}%)")
    print("    Saved: fig_4_11_quadratic_trend.png")


def fig_4_12_ic50_estimation(df_qrilc):
    """
    Figure 4.12: IC50 estimation for Category B proteins.

    Attempt sigmoidal curve fitting for depleted proteins.
    """
    print_subsection("Figure 4.12: IC50 Estimation")

    cat_b_proteins = load_category_proteins('B')

    # Filter to proteins with good data
    valid_proteins = []
    ic50_results = []

    for protein_id in cat_b_proteins:
        data = get_protein_dose_response(df_qrilc, protein_id)
        if data is None:
            continue

        means = data['means']
        if any(np.isnan(means)):
            continue

        # Normalize to percent of Vehicle
        vehicle_mean = means[0]
        pct_vehicle = [(m / vehicle_mean) * 100 for m in means]

        # Try to fit Hill curve
        fit_result = fit_hill_curve(DOSE_VALUES, pct_vehicle)

        if fit_result['success'] and fit_result['r_squared'] > 0.7:
            gene = get_gene_from_protein(protein_id)
            valid_proteins.append({
                'protein': protein_id,
                'gene': gene,
                'ic50': fit_result['ic50'],
                'r_squared': fit_result['r_squared'],
                'pct_vehicle': pct_vehicle,
            })
            ic50_results.append(fit_result)

    # Create figure
    n_proteins = len(valid_proteins)

    if n_proteins == 0:
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, 'IC50 fitting not successful for Category B proteins\n'
                         '(Only 4 dose points available)',
               ha='center', va='center', fontsize=12, transform=ax.transAxes)
        ax.set_title('IC50 Estimation: Insufficient Data Points', fontweight='bold')
    else:
        fig, axes = plt.subplots(1, min(n_proteins, 3), figsize=(4*min(n_proteins, 3), 5))
        if n_proteins == 1:
            axes = [axes]

        for i, (prot_data, ax) in enumerate(zip(valid_proteins[:3], axes)):
            doses_fine = np.linspace(0.01, 12, 100)

            ax.scatter(DOSE_VALUES, prot_data['pct_vehicle'], s=100, c='#1D3557',
                      edgecolors='black', zorder=5)

            ax.set_xlabel('IQDMA (uM)')
            ax.set_ylabel('% Expression')
            ax.set_title(f"{prot_data['gene']}\nIC50 = {prot_data['ic50']:.2f} uM",
                        fontweight='bold')
            ax.axhline(50, ls='--', c='gray', alpha=0.5)
            ax.set_xlim(-0.5, 11)

    fig.suptitle('IC50 Estimation: Category B Dose-Depleted Proteins', fontsize=12, y=1.02)

    plt.tight_layout()
    save_figure(fig, 'fig_4_12_ic50_estimation', output_subdir='dose_response')
    plt.close(fig)

    print(f"    Successful IC50 fits: {n_proteins}")
    print("    Saved: fig_4_12_ic50_estimation.png")


#===============================================================================
# FIGURE FUNCTIONS: Heatmap and Category Proteins (4.13-4.15)
#===============================================================================

def fig_4_13_dose_dependent_heatmap(df_qrilc):
    """
    Figure 4.13: Dose-dependent heatmap of top variable proteins.

    Uses GROUP MEANS (4 columns), not individual samples.
    Proteins ordered by dose effect magnitude.
    Per TECHNICAL_REPLICATE_STRATEGY_v2.md: Heatmaps should use group means.
    """
    print_subsection("Figure 4.13: Dose-Dependent Heatmap")

    # Work on a copy to avoid side effects
    df_work = df_qrilc.copy()

    # Get intensity columns
    intensity_cols = ALL_INTENSITY_COLS
    existing_cols = [c for c in intensity_cols if c in df_work.columns]

    if not existing_cols:
        print("    ERROR: No intensity columns found")
        return

    # Calculate GROUP MEANS for each treatment group
    group_means = pd.DataFrame(index=df_work.index)
    for group in GROUP_ORDER:
        group_cols = [c for c in INTENSITY_COLUMNS[group] if c in existing_cols]
        if group_cols:
            group_means[group] = df_work[group_cols].mean(axis=1)

    # Calculate dose effect (10uM mean - Vehicle mean)
    df_work['dose_effect'] = group_means['IQDMA_10uM'] - group_means['Vehicle']

    # Sort by dose effect and take top 100 each direction
    df_sorted = df_work.sort_values('dose_effect')
    top_down_idx = df_sorted.head(100).index
    top_up_idx = df_sorted.tail(100).index
    selected_idx = top_down_idx.tolist() + top_up_idx.tolist()

    # Prepare heatmap data using GROUP MEANS (4 columns)
    heatmap_data = group_means.loc[selected_idx].copy()

    # Z-score normalize per row
    heatmap_data = heatmap_data.apply(lambda x: (x - x.mean()) / x.std() if x.std() > 0 else x - x.mean(), axis=1)

    # Create figure
    fig, ax = plt.subplots(figsize=(8, 12))

    # Create heatmap with 4 group columns
    im = ax.imshow(heatmap_data.values, aspect='auto', cmap='RdBu_r',
                   vmin=-2, vmax=2)

    # Set x-axis labels (4 groups)
    ax.set_xticks(range(len(GROUP_ORDER)))
    ax.set_xticklabels(['Vehicle', '1 µM', '2.5 µM', '10 µM'],
                       rotation=0, fontsize=10)

    # Add colorbar
    cbar = plt.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label('Z-score', fontsize=10)

    ax.set_xlabel('IQDMA Concentration', fontsize=12)
    ax.set_ylabel('Proteins (ordered by dose effect)', fontsize=12)
    ax.set_title('Dose-Dependent Expression Pattern\n(Top 100 up + 100 down at 10µM, Group Means)',
                fontsize=14, fontweight='bold')

    # Add annotations for direction
    # Data is sorted ascending by dose_effect, so DOWN proteins are at TOP
    ax.annotate('DOWN', xy=(0.02, 0.98), xycoords='axes fraction',
               fontsize=10, fontweight='bold', color='#1D3557', va='top')
    ax.annotate('UP', xy=(0.02, 0.02), xycoords='axes fraction',
               fontsize=10, fontweight='bold', color='#D62828')

    # Add n=2 caveat
    fig.text(0.99, 0.01, 'Group means shown (n=3 per group; n=2 for 10µM)',
            fontsize=8, ha='right', va='bottom', style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_4_13_dose_dependent_heatmap', output_subdir='dose_response')
    plt.close(fig)

    print("    Saved: fig_4_13_dose_dependent_heatmap.png")


def fig_4_14_category_b_depletion(df_qrilc):
    """
    Figure 4.14: Category B dose-depleted proteins (9 proteins).

    3x3 grid showing dose-response for each IQDMA target with shaded SEM regions.
    Y-axis: % of Vehicle (100% = Vehicle baseline).
    """
    print_subsection("Figure 4.14: Category B Depletion")

    cat_b_proteins = load_category_proteins('B')

    fig, axes = plt.subplots(3, 3, figsize=(14, 12))
    axes = axes.flatten()

    for i, protein_id in enumerate(cat_b_proteins[:9]):
        ax = axes[i]
        gene = get_gene_from_protein(protein_id)
        data = get_protein_dose_response(df_qrilc, protein_id, normalize_to_vehicle=True)

        if data is None:
            ax.text(0.5, 0.5, f'{gene}\nNot Found', ha='center', va='center',
                   transform=ax.transAxes)
            continue

        # Use % of Vehicle
        pct_vehicle = np.array(data['pct_vehicle'])
        pct_sems = np.array(data['pct_sems'])
        doses = np.array(DOSE_VALUES)

        # Smooth interpolation
        doses_smooth, pct_smooth = smooth_dose_response(doses, pct_vehicle)
        _, lower_smooth = smooth_dose_response(doses, pct_vehicle - pct_sems)
        _, upper_smooth = smooth_dose_response(doses, pct_vehicle + pct_sems)

        ax.fill_between(doses_smooth, lower_smooth, upper_smooth, color='#1D3557', alpha=0.15, zorder=3)
        ax.plot(doses_smooth, pct_smooth, color='#1D3557', linewidth=2, zorder=9)
        ax.plot(doses, pct_vehicle, 'o', color='#1D3557', markersize=8, zorder=10)

        # Add 100% reference line
        ax.axhline(100, ls='--', color='gray', alpha=0.5)

        # Calculate % change at 10µM
        pct_at_10um = pct_vehicle[-1] - 100  # Relative to 100% (Vehicle)

        ax.set_title(f'{gene}\n({pct_at_10um:.1f}% at 10µM)', fontsize=11, fontweight='bold')
        ax.set_xticks(DOSE_VALUES)
        ax.set_xticklabels(['V', '1', '2.5', '10'], fontsize=9)
        ax.grid(True, alpha=0.3)

        if i % 3 == 0:
            ax.set_ylabel('% Expression', fontsize=10)
        if i >= 6:
            ax.set_xlabel('Dose (µM)', fontsize=10)

    fig.suptitle(
        'Category B: Dose-Dependent Depletion\n(Potential IQDMA Targets)',
        fontsize=14, fontweight='bold', y=1.02
    )

    # Add n=2 caveat
    fig.text(0.99, 0.01, 'Shaded region = SEM | 100% = Vehicle | n=3 per group (n=2 for 10µM)',
            fontsize=8, ha='right', va='bottom', style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_4_14_category_b_depletion', output_subdir='dose_response')
    plt.close(fig)

    print(f"    Plotted {len(cat_b_proteins)} Category B proteins")
    print("    Saved: fig_4_14_category_b_depletion.png")


def fig_4_15_category_c_induced(df_qrilc):
    """
    Figure 4.15: Category C treatment-induced proteins (8 proteins).

    4x2 grid showing dose-response for each induced protein with shaded SEM regions.
    Y-axis: % of Vehicle (100% = Vehicle baseline).
    """
    print_subsection("Figure 4.15: Category C Induced")

    cat_c_proteins = load_category_proteins('C')

    fig, axes = plt.subplots(4, 2, figsize=(10, 14))
    axes = axes.flatten()

    for i, protein_id in enumerate(cat_c_proteins[:8]):
        ax = axes[i]
        gene = get_gene_from_protein(protein_id)
        data = get_protein_dose_response(df_qrilc, protein_id, normalize_to_vehicle=True)

        if data is None:
            ax.text(0.5, 0.5, f'{gene}\nNot Found', ha='center', va='center',
                   transform=ax.transAxes)
            continue

        # Use % of Vehicle
        pct_vehicle = np.array(data['pct_vehicle'])
        pct_sems = np.array(data['pct_sems'])
        doses = np.array(DOSE_VALUES)

        # Smooth interpolation
        doses_smooth, pct_smooth = smooth_dose_response(doses, pct_vehicle)
        _, lower_smooth = smooth_dose_response(doses, pct_vehicle - pct_sems)
        _, upper_smooth = smooth_dose_response(doses, pct_vehicle + pct_sems)

        ax.fill_between(doses_smooth, lower_smooth, upper_smooth, color='#D62828', alpha=0.15, zorder=3)
        ax.plot(doses_smooth, pct_smooth, color='#D62828', linewidth=2, zorder=9)
        ax.plot(doses, pct_vehicle, 'o', color='#D62828', markersize=8, zorder=10)

        # Add 100% reference line
        ax.axhline(100, ls='--', color='gray', alpha=0.5)

        # Calculate % change at 10µM
        pct_at_10um = pct_vehicle[-1] - 100  # Relative to 100% (Vehicle)

        ax.set_title(f'{gene}\n(+{pct_at_10um:.1f}% at 10µM)', fontsize=11, fontweight='bold')
        ax.set_xticks(DOSE_VALUES)
        ax.set_xticklabels(['V', '1', '2.5', '10'], fontsize=9)
        ax.grid(True, alpha=0.3)

        if i % 2 == 0:
            ax.set_ylabel('% Expression', fontsize=10)
        if i >= 6:
            ax.set_xlabel('Dose (µM)', fontsize=10)

    fig.suptitle(
        'Category C: Treatment-Induced Proteins\n(Drug Response Markers)',
        fontsize=14, fontweight='bold', y=1.02
    )

    # Add n=2 caveat
    fig.text(0.99, 0.01, 'Shaded region = SEM | 100% = Vehicle | n=3 per group (n=2 for 10µM)',
            fontsize=8, ha='right', va='bottom', style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_4_15_category_c_induced', output_subdir='dose_response')
    plt.close(fig)

    print(f"    Plotted {len(cat_c_proteins)} Category C proteins")
    print("    Saved: fig_4_15_category_c_induced.png")


#===============================================================================
# FIGURE FUNCTIONS: Modern Visualizations (4.16-4.21)
#===============================================================================

def fig_4_16_sankey_diagram(df_qrilc):
    """
    Figure 4.16: Alluvial/Sankey diagram showing protein expression fate across doses.

    Tracks protein expression category changes: High -> Normal -> Low
    Uses static matplotlib implementation for reliable PNG export.
    """
    print_subsection("Figure 4.16: Protein Fate Alluvial Diagram")

    # Calculate fold-changes relative to Vehicle
    vehicle_cols = [c for c in ALL_INTENSITY_COLS if 'Vehicle' in c]

    fc_data = {}
    for group in GROUP_ORDER[1:]:  # Skip Vehicle
        group_cols = INTENSITY_COLUMNS[group]
        group_cols = [c for c in group_cols if c in df_qrilc.columns]
        vehicle_cols_exist = [c for c in vehicle_cols if c in df_qrilc.columns]

        if group_cols and vehicle_cols_exist:
            fc_data[group] = (
                df_qrilc[group_cols].mean(axis=1) -
                df_qrilc[vehicle_cols_exist].mean(axis=1)
            )

    # Categorize each protein at each dose
    categories_per_dose = {'Vehicle': ['Normal'] * len(df_qrilc)}

    for group, fc in fc_data.items():
        categories_per_dose[group] = fc.apply(categorize_expression).tolist()

    # Count transitions
    doses = ['Vehicle'] + list(fc_data.keys())
    dose_labels = ['Vehicle', '1 µM', '2.5 µM', '10 µM']
    transitions = {}

    for i in range(len(doses) - 1):
        from_dose = doses[i]
        to_dose = doses[i + 1]

        for j in range(len(df_qrilc)):
            from_cat = categories_per_dose[from_dose][j]
            to_cat = categories_per_dose[to_dose][j]
            key = (from_dose, from_cat, to_dose, to_cat)
            transitions[key] = transitions.get(key, 0) + 1

    # Create static alluvial-style diagram using matplotlib
    fig, ax = plt.subplots(figsize=(14, 10))

    cat_colors = {'High': '#D62828', 'Normal': '#888888', 'Low': '#1D3557'}
    categories = ['High', 'Normal', 'Low']

    # X positions for each dose stage
    x_positions = [0, 1, 2, 3]
    block_width = 0.15
    gap = 0.02

    # Calculate counts per category at each dose
    counts_per_dose = {}
    for d_idx, dose in enumerate(doses):
        counts_per_dose[dose] = {
            cat: sum(1 for c in categories_per_dose[dose] if c == cat)
            for cat in categories
        }

    # Normalize to height fractions (total height = 1)
    total_proteins = len(df_qrilc)

    # Draw stacked blocks for each dose
    block_positions = {}  # Store y-center of each block for flow drawing

    for d_idx, dose in enumerate(doses):
        x = x_positions[d_idx]
        y_bottom = 0

        for cat in categories:
            count = counts_per_dose[dose][cat]
            height = count / total_proteins
            color = cat_colors[cat]

            # Draw block
            rect = plt.Rectangle((x - block_width/2, y_bottom), block_width, height,
                                 color=color, edgecolor='white', linewidth=1, zorder=10)
            ax.add_patch(rect)

            # Store center position for flow lines
            block_positions[(dose, cat)] = (x, y_bottom + height/2, height)

            # Add count label if significant
            if count > 50:
                ax.text(x, y_bottom + height/2, f'{count}',
                       ha='center', va='center', fontsize=9, fontweight='bold',
                       color='white' if cat != 'Normal' else 'black', zorder=15)

            y_bottom += height

    # Draw flow connections between adjacent doses
    for i in range(len(doses) - 1):
        from_dose = doses[i]
        to_dose = doses[i + 1]

        # Calculate flows for this transition
        for from_cat in categories:
            for to_cat in categories:
                key = (from_dose, from_cat, to_dose, to_cat)
                flow_count = transitions.get(key, 0)

                if flow_count < 10:  # Skip tiny flows
                    continue

                flow_height = flow_count / total_proteins

                # Get positions
                from_x, from_y, from_h = block_positions[(from_dose, from_cat)]
                to_x, to_y, to_h = block_positions[(to_dose, to_cat)]

                # Create bezier-like flow using fill_between with smooth path
                x_mid = (from_x + to_x) / 2
                xs = np.array([from_x + block_width/2, x_mid, to_x - block_width/2])

                # Flow originates from proportional position in source block
                # For simplicity, draw as curved ribbon
                y_offsets_from = []
                y_offsets_to = []

                # Approximate flow as ribbon (simplified)
                xs_smooth = np.linspace(from_x + block_width/2, to_x - block_width/2, 50)
                t = (xs_smooth - xs_smooth[0]) / (xs_smooth[-1] - xs_smooth[0])

                # Smooth transition using sigmoid-like curve
                y_mid = (from_y + to_y) / 2
                y_path = from_y + (to_y - from_y) * (3*t**2 - 2*t**3)

                # Draw flow ribbon
                flow_alpha = min(0.7, 0.2 + flow_count / 500)  # Larger flows more opaque
                color = cat_colors[to_cat]  # Color by destination

                ax.fill_between(xs_smooth, y_path - flow_height/2, y_path + flow_height/2,
                               color=color, alpha=flow_alpha, edgecolor='none', zorder=5)

    # Add dose labels
    for d_idx, label in enumerate(dose_labels):
        ax.text(x_positions[d_idx], -0.08, label, ha='center', va='top',
               fontsize=12, fontweight='bold')

    # Add category legend (positioned above the figure to avoid overlap)
    legend_elements = [
        mpatches.Patch(facecolor='#D62828', edgecolor='white', label='High (>1.5× Vehicle)'),
        mpatches.Patch(facecolor='#888888', edgecolor='white', label='Normal (0.67-1.5× Vehicle)'),
        mpatches.Patch(facecolor='#1D3557', edgecolor='white', label='Low (<0.67× Vehicle)'),
    ]
    ax.legend(handles=legend_elements, loc='upper center', bbox_to_anchor=(0.5, 1.12),
             ncol=3, fontsize=9, title='Expression Level', framealpha=0.9)

    # Final summary counts
    high_10um = counts_per_dose['IQDMA_10uM']['High']
    low_10um = counts_per_dose['IQDMA_10uM']['Low']

    summary = f'At 10µM: {high_10um} proteins elevated, {low_10um} proteins depleted'
    ax.text(0.5, 1.19, summary, ha='center', va='bottom', transform=ax.transAxes,
           fontsize=10, style='italic')

    ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(-0.15, 1.05)
    ax.axis('off')

    # Title ABOVE legend and summary (use fig.suptitle for proper positioning)
    fig.suptitle('Protein Expression Fate Across IQDMA Doses\n(Flow Diagram)',
                fontsize=14, fontweight='bold', y=0.98)

    # Add note
    fig.text(0.99, 0.01, f'Total proteins: {total_proteins} | Flow width proportional to protein count',
            fontsize=8, ha='right', va='bottom', style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_4_16_sankey_protein_fate', output_subdir='dose_response')
    plt.close(fig)

    print(f"    High at 10µM: {high_10um}")
    print(f"    Low at 10µM: {low_10um}")
    print("    Saved: fig_4_16_sankey_protein_fate.png")


def fig_4_17_ridge_plot(df_qrilc, df_trend):
    """
    Figure 4.17: Ridge/Joy plot showing effect size distribution by pathway.
    """
    print_subsection("Figure 4.17: Ridge Plot by Pathway")

    # Try to import joypy, fall back to seaborn violin
    try:
        import joypy
        HAS_JOYPY = True
    except ImportError:
        HAS_JOYPY = False
        print("    WARNING: joypy not available, using violin plot fallback")

    # Work on a copy to avoid side effects
    df_work = df_qrilc.copy()

    # Calculate fold-change at 10uM for each protein
    vehicle_cols = [c for c in ALL_INTENSITY_COLS if 'Vehicle' in c]
    dose_10um_cols = [c for c in ALL_INTENSITY_COLS if '10uM' in c]

    vehicle_cols = [c for c in vehicle_cols if c in df_work.columns]
    dose_10um_cols = [c for c in dose_10um_cols if c in df_work.columns]

    df_work['logFC_10uM'] = (
        df_work[dose_10um_cols].mean(axis=1) -
        df_work[vehicle_cols].mean(axis=1)
    )

    # Assign pathways to proteins
    pathway_data = []

    for pathway_name, pathway_info in PATHWAYS.items():
        for protein_gene in pathway_info['proteins']:
            row = get_protein_row(df_work, protein_gene)
            if row is not None:
                pathway_data.append({
                    'Pathway': pathway_info['name'],
                    'logFC': row['logFC_10uM'],
                    'Gene': protein_gene
                })
            else:
                print(f"      Note: {protein_gene} not found in dataset")

    df_pathway = pd.DataFrame(pathway_data)

    if len(df_pathway) < 10:
        print("    WARNING: Insufficient pathway data for ridge plot")
        return

    if HAS_JOYPY:
        fig, ax = joypy.joyplot(
            df_pathway,
            by='Pathway',
            column='logFC',
            figsize=(10, 8),
            colormap=plt.cm.viridis,
            overlap=0.6,
            linewidth=1
        )
        plt.title('Effect Size Distribution by Pathway (10uM vs Vehicle)', fontweight='bold')
        plt.xlabel('Log2 Fold Change')
    else:
        # Violin plot fallback
        fig, ax = plt.subplots(figsize=(12, 8))

        pathways_order = df_pathway.groupby('Pathway')['logFC'].median().sort_values().index.tolist()

        sns.violinplot(
            data=df_pathway,
            y='Pathway',
            x='logFC',
            order=pathways_order,
            palette='viridis',
            ax=ax
        )

        ax.axvline(0, color='gray', linestyle='--', alpha=0.7)
        ax.axvline(-0.585, color='#1D3557', linestyle=':', alpha=0.5)
        ax.axvline(0.585, color='#D62828', linestyle=':', alpha=0.5)

        ax.set_xlabel('Log2 Fold Change (10uM vs Vehicle)')
        ax.set_ylabel('Pathway')
        ax.set_title('Effect Size Distribution by Pathway', fontweight='bold')

    plt.tight_layout()
    save_figure(fig, 'fig_4_17_ridge_plot_pathways', output_subdir='dose_response')
    plt.close(fig)

    print("    Saved: fig_4_17_ridge_plot_pathways.png")


def fig_4_18_sina_beeswarm(df_qrilc):
    """
    Figure 4.18: Sina/beeswarm plot showing individual points per dose.
    """
    print_subsection("Figure 4.18: Sina/Beeswarm Plot")

    # Work on a copy to avoid side effects
    df_work = df_qrilc.copy()

    # Prepare data for beeswarm
    plot_data = []

    # Sample significant proteins
    vehicle_cols = [c for c in ALL_INTENSITY_COLS if 'Vehicle' in c]
    vehicle_cols = [c for c in vehicle_cols if c in df_work.columns]

    # Use top 200 variable proteins - use variance on log2 scale (not CV)
    # CV is not meaningful on log2-transformed data
    df_work['var'] = df_work[vehicle_cols].var(axis=1)
    top_variable = df_work.nlargest(200, 'var').index

    for idx in top_variable:
        row = df_work.loc[idx]
        for group in GROUP_ORDER:
            cols = INTENSITY_COLUMNS[group]
            cols = [c for c in cols if c in df_work.columns]
            for col in cols:
                plot_data.append({
                    'Group': group,
                    'Intensity': row[col],
                    'Dose': DOSE_VALUES[GROUP_ORDER.index(group)]
                })

    df_plot = pd.DataFrame(plot_data)

    fig, ax = plt.subplots(figsize=(10, 7))

    # Use stripplot as beeswarm alternative
    sns.stripplot(
        data=df_plot,
        x='Group',
        y='Intensity',
        order=GROUP_ORDER,
        palette=GROUP_COLORS,
        alpha=0.4,
        size=3,
        jitter=0.3,
        ax=ax
    )

    # Add boxplot overlay
    sns.boxplot(
        data=df_plot,
        x='Group',
        y='Intensity',
        order=GROUP_ORDER,
        showcaps=False,
        boxprops={'facecolor': 'none', 'edgecolor': 'black'},
        whiskerprops={'color': 'black'},
        medianprops={'color': 'red', 'linewidth': 2},
        ax=ax
    )

    ax.set_xlabel('IQDMA Dose', fontsize=12)
    ax.set_ylabel('Log2 Intensity', fontsize=12)
    ax.set_title('Intensity Distribution by Dose\n(Top 200 variable proteins, all replicates shown)',
                fontsize=14, fontweight='bold')
    ax.set_xticklabels(DOSE_LABELS)

    plt.tight_layout()
    save_figure(fig, 'fig_4_18_sina_beeswarm', output_subdir='dose_response')
    plt.close(fig)

    print("    Saved: fig_4_18_sina_beeswarm.png")


# NOTE: fig_4_19_drug_structure_panel REMOVED
# This was a placeholder figure. If drug structure visualization is needed,
# provide an actual IQDMA molecular structure image file and implement
# proper rendering using RDKit or include as external image.


def fig_4_20_lollipop_plot(df_qrilc):
    """
    Figure 4.20: Lollipop plot of top 50 up + down proteins at 10uM.
    """
    print_subsection("Figure 4.20: Lollipop Plot")

    # Work on a copy to avoid side effects
    df_work = df_qrilc.copy()

    # Calculate fold-change at 10uM
    vehicle_cols = [c for c in ALL_INTENSITY_COLS if 'Vehicle' in c]
    dose_10um_cols = [c for c in ALL_INTENSITY_COLS if '10uM' in c]

    vehicle_cols = [c for c in vehicle_cols if c in df_work.columns]
    dose_10um_cols = [c for c in dose_10um_cols if c in df_work.columns]

    df_work['logFC_10uM'] = (
        df_work[dose_10um_cols].mean(axis=1) -
        df_work[vehicle_cols].mean(axis=1)
    )

    # Get gene names
    if 'Protein' in df_work.columns:
        df_work['Gene'] = df_work['Protein'].apply(get_gene_from_protein)
    elif 'Gene' not in df_work.columns:
        df_work['Gene'] = df_work.index.astype(str)

    # Sort and get top 25 up + 25 down
    df_sorted = df_work.sort_values('logFC_10uM')
    top_down = df_sorted.head(25)[['Gene', 'logFC_10uM']]
    top_up = df_sorted.tail(25)[['Gene', 'logFC_10uM']]

    df_lollipop = pd.concat([top_down, top_up]).reset_index(drop=True)
    df_lollipop = df_lollipop.sort_values('logFC_10uM')

    fig, ax = plt.subplots(figsize=(8, 14))

    y_positions = range(len(df_lollipop))

    for i, (idx, row) in enumerate(df_lollipop.iterrows()):
        fc = row['logFC_10uM']
        color = '#1D3557' if fc < 0 else '#D62828'

        # Stem
        ax.plot([0, fc], [i, i], color=color, linewidth=1.5, alpha=0.7)

        # Dot
        ax.scatter(fc, i, color=color, s=60, edgecolors='white', linewidth=0.5, zorder=5)

    ax.axvline(0, color='gray', linestyle='-', linewidth=1.5, alpha=0.7)
    ax.axvline(-0.585, color='gray', linestyle='--', alpha=0.3)
    ax.axvline(0.585, color='gray', linestyle='--', alpha=0.3)

    ax.set_yticks(y_positions)
    ax.set_yticklabels(df_lollipop['Gene'].tolist(), fontsize=8)
    ax.set_xlabel('Log2 Fold Change (10uM vs Vehicle)', fontsize=12)
    ax.set_ylabel('Protein', fontsize=12)
    ax.set_title('Top Responders to IQDMA Treatment\n(25 down + 25 up)',
                fontsize=14, fontweight='bold')

    # Add annotations
    ax.annotate('Down', xy=(ax.get_xlim()[0] + 0.1, 2), fontsize=10,
               fontweight='bold', color='#1D3557')
    ax.annotate('Up', xy=(ax.get_xlim()[1] - 0.3, 48), fontsize=10,
               fontweight='bold', color='#D62828')

    # Add n=2 caveat
    fig.text(0.99, 0.01, 'n=3 per group (n=2 for 10µM)',
            fontsize=8, ha='right', va='bottom', style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_4_20_lollipop_top_responders', output_subdir='dose_response')
    plt.close(fig)

    print("    Saved: fig_4_20_lollipop_top_responders.png")


def fig_4_21_biphasic_detection(df_qrilc):
    """
    Figure 4.21: Detection of proteins with biphasic dose-response.
    """
    print_subsection("Figure 4.21: Biphasic Detection")

    # Find proteins with non-monotonic response
    biphasic_proteins = []

    for idx, row in df_qrilc.iterrows():
        protein = row.get('Protein', str(idx))
        data = get_protein_dose_response(df_qrilc, protein)

        if data is None:
            continue

        means = data['means']
        if any(np.isnan(means)):
            continue

        if detect_biphasic(DOSE_VALUES, means):
            gene = get_gene_from_protein(protein)
            biphasic_proteins.append({
                'protein': protein,
                'gene': gene,
                'means': means,
                'pattern': 'non-monotonic'
            })

    n_biphasic = len(biphasic_proteins)
    print(f"    Detected {n_biphasic} biphasic proteins")

    # Create figure
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))

    # Top left: Count summary
    ax1 = axes[0, 0]
    total = len(df_qrilc)
    monotonic = total - n_biphasic

    ax1.pie([monotonic, n_biphasic], labels=['Monotonic', 'Biphasic'],
           colors=['#3D85C6', '#F77F00'], autopct='%1.1f%%',
           explode=[0, 0.1], startangle=90)
    ax1.set_title(f'Dose-Response Patterns\n(n={total} proteins)', fontweight='bold')

    # Top right: Example biphasic curves
    ax2 = axes[0, 1]

    if n_biphasic >= 3:
        for i, prot in enumerate(biphasic_proteins[:3]):
            ax2.plot(DOSE_VALUES, prot['means'], 'o-', label=prot['gene'],
                    linewidth=2, markersize=8)
    else:
        ax2.text(0.5, 0.5, 'Insufficient biphasic\nproteins for examples',
                ha='center', va='center', transform=ax2.transAxes)

    ax2.set_xlabel('IQDMA (uM)')
    ax2.set_ylabel('Log2 Intensity')
    ax2.set_title('Example Biphasic Responses', fontweight='bold')
    ax2.set_xticks(DOSE_VALUES)
    ax2.set_xticklabels(DOSE_LABELS)
    if n_biphasic >= 3:
        ax2.legend(loc='best')
    ax2.grid(True, alpha=0.3)

    # Bottom left: Response direction at each dose
    ax3 = axes[1, 0]

    # Calculate direction changes
    direction_changes = {'1uM': 0, '2.5uM': 0, '10uM': 0}
    for prot in biphasic_proteins:
        means = prot['means']
        diffs = np.diff(means)
        signs = [np.sign(d) for d in diffs]

        for i, dose_label in enumerate(['1uM', '2.5uM', '10uM']):
            if i > 0 and signs[i] != signs[i-1]:
                direction_changes[dose_label] += 1

    ax3.bar(direction_changes.keys(), direction_changes.values(),
           color='#F77F00', edgecolor='black', linewidth=0.5)
    ax3.set_xlabel('Dose Level')
    ax3.set_ylabel('Direction Changes')
    ax3.set_title('Dose at Which Direction Changes', fontweight='bold')

    # Bottom right: Text summary
    ax4 = axes[1, 1]
    ax4.axis('off')

    summary_text = f"""Biphasic Response Summary

Total proteins analyzed: {total}
Biphasic (non-monotonic): {n_biphasic} ({100*n_biphasic/total:.1f}%)
Monotonic: {monotonic} ({100*monotonic/total:.1f}%)

Biphasic patterns may indicate:
- U-shaped or inverted U-shaped response
- Hormetic effects
- Compensatory mechanisms
- Off-target effects at high doses
"""

    ax4.text(0.1, 0.9, summary_text, transform=ax4.transAxes,
            fontsize=11, verticalalignment='top', fontfamily='monospace',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    fig.suptitle('Biphasic Dose-Response Detection', fontsize=14, fontweight='bold', y=1.02)

    plt.tight_layout()
    save_figure(fig, 'fig_4_21_biphasic_detection', output_subdir='dose_response')
    plt.close(fig)

    print("    Saved: fig_4_21_biphasic_detection.png")


def fig_4_22_inflammation_heatmap(df_qrilc):
    """
    Figure 4.22: Pro-inflammatory vs anti-inflammatory protein dose-response heatmap.

    Similar structure to fig_4_13 but compares pro-inflammatory (NF-kB, caspases, etc.)
    vs anti-inflammatory (STAT3/5, BCL2 family, etc.) proteins.

    In CTCL context:
    - Pro-inflammatory: Markers of immune activation, apoptosis
    - Anti-inflammatory: Survival signals, immunosuppression (tumor-promoting)
    """
    print_subsection("Figure 4.22: Pro/Anti-Inflammatory Heatmap")

    # Find proteins that are detected in the dataset
    pro_detected = []
    anti_detected = []

    for protein in INFLAMMATION_PROTEINS['pro_inflammatory']:
        row = get_protein_row(df_qrilc, protein)
        if row is not None:
            pro_detected.append((protein, row))

    for protein in INFLAMMATION_PROTEINS['anti_inflammatory']:
        row = get_protein_row(df_qrilc, protein)
        if row is not None:
            anti_detected.append((protein, row))

    print(f"    Pro-inflammatory detected: {len(pro_detected)}")
    print(f"    Anti-inflammatory detected: {len(anti_detected)}")

    if len(pro_detected) < 3 or len(anti_detected) < 3:
        print(f"    SKIP: Insufficient proteins (Pro: {len(pro_detected)}, Anti: {len(anti_detected)})")
        print("    No figure generated for 4.22 - minimum 3 proteins per category required")
        return None  # Return None, do not create any figure

    # Build data matrix
    vehicle_cols = [c for c in ALL_INTENSITY_COLS if 'Vehicle' in c]
    vehicle_cols = [c for c in vehicle_cols if c in df_qrilc.columns]

    # Get group means for each protein
    def get_group_means(row):
        """Get mean intensity per group."""
        means = []
        for group in GROUP_ORDER:
            cols = [c for c in INTENSITY_COLUMNS[group] if c in row.index]
            values = [row[c] for c in cols if not pd.isna(row[c])]
            means.append(np.mean(values) if values else np.nan)
        return means

    # Build matrices for both categories
    pro_data = []
    pro_genes = []
    for gene, row in pro_detected:
        means = get_group_means(row)
        if not any(np.isnan(means)):
            pro_data.append(means)
            pro_genes.append(gene)

    anti_data = []
    anti_genes = []
    for gene, row in anti_detected:
        means = get_group_means(row)
        if not any(np.isnan(means)):
            anti_data.append(means)
            anti_genes.append(gene)

    if not pro_data or not anti_data:
        print("    WARNING: No valid data after filtering NaN")
        return

    pro_matrix = np.array(pro_data)
    anti_matrix = np.array(anti_data)

    # Z-score normalize each row
    from scipy.stats import zscore
    pro_z = zscore(pro_matrix, axis=1)
    anti_z = zscore(anti_matrix, axis=1)

    # Combine matrices with a gap
    gap_row = np.full((1, 4), np.nan)
    combined_matrix = np.vstack([anti_z, gap_row, pro_z])
    combined_genes = anti_genes + ['---'] + pro_genes

    # Create figure
    fig, ax = plt.subplots(figsize=(10, max(8, len(combined_genes) * 0.3)))

    # Custom colormap: blue (cold) -> white -> red (warm)
    cmap = LinearSegmentedColormap.from_list(
        'inflammation',
        ['#1D3557', '#A8DADC', '#FFFFFF', '#FFCCD5', '#D62828']
    )

    # Plot heatmap
    im = ax.imshow(combined_matrix, aspect='auto', cmap=cmap,
                  vmin=-2.5, vmax=2.5, interpolation='nearest')

    # Set ticks
    ax.set_xticks(range(4))
    ax.set_xticklabels(DOSE_LABELS, fontsize=11)
    ax.set_yticks(range(len(combined_genes)))
    ax.set_yticklabels(combined_genes, fontsize=9)

    # Add category labels
    anti_mid = len(anti_genes) / 2 - 0.5
    pro_mid = len(anti_genes) + 1 + len(pro_genes) / 2 - 0.5

    ax.annotate('Anti-\nInflammatory\n(Survival/\nSuppressive)', xy=(-0.15, anti_mid),
               xycoords=('axes fraction', 'data'),
               fontsize=9, fontweight='bold', color='#1D3557', ha='right', va='center')

    ax.annotate('Pro-\nInflammatory\n(Activation/\nApoptosis)', xy=(-0.15, pro_mid),
               xycoords=('axes fraction', 'data'),
               fontsize=9, fontweight='bold', color='#D62828', ha='right', va='center')

    # Add colorbar
    cbar = plt.colorbar(im, ax=ax, shrink=0.8)
    cbar.set_label('Z-score', fontsize=10)

    ax.set_xlabel('IQDMA Concentration', fontsize=12)
    ax.set_title('Inflammation-Related Protein Dose-Response\n'
                '(Anti-inflammatory vs Pro-inflammatory)',
                fontsize=14, fontweight='bold')

    # Add CTCL interpretation note
    fig.text(0.99, 0.01,
            'In CTCL: Anti-inflammatory (STAT3/5, BCL2) = tumor-promoting | '
            'Pro-inflammatory = potential anti-tumor response',
            fontsize=8, ha='right', va='bottom', style='italic', color='gray')

    plt.tight_layout()
    save_figure(fig, 'fig_4_22_inflammation_heatmap', output_subdir='dose_response')
    plt.close(fig)

    print(f"    Plotted {len(anti_genes)} anti-inflammatory, {len(pro_genes)} pro-inflammatory proteins")
    print("    Saved: fig_4_22_inflammation_heatmap.png")


#===============================================================================
# MAIN EXECUTION
#===============================================================================

def main():
    """Main function to generate all Batch 4 figures."""

    print_section_header("BATCH 4: Dose-Response Figures (4.1-4.21)")
    print("PXD035699 IQDMA-SeAx CTCL Deep Proteomics - Visualization Phase")
    print("=" * 70)

    # Setup
    print("\n[1/3] Setting up environment...")
    setup_matplotlib()
    create_output_directories()

    # Load data
    print("\n[2/3] Loading data...")
    df_qrilc = load_qrilc_matrix()
    df_trend = load_linear_trend_results()
    df_anova = load_anova_results()

    # Generate figures
    print("\n[3/3] Generating figures...")

    # Group 1: Priority proteins (4.1-4.9)
    print_section_header("GROUP 1: Priority Protein Dose-Response (4.1-4.9)")
    fig_4_1_dose_response_priority(df_qrilc, df_stats=df_anova)  # Pass ANOVA for significance weighting
    fig_4_2_to_4_8_individual_proteins(df_qrilc, df_anova, df_trend)
    fig_4_9_dose_response_grid(df_qrilc)

    # Group 2: Statistical trends (4.10-4.12)
    print_section_header("GROUP 2: Statistical Trend Analysis (4.10-4.12)")
    fig_4_10_category_bc_dose_response(df_qrilc)  # Uses Category B/C protein lists
    fig_4_11_quadratic_trend(df_qrilc, df_trend)
    fig_4_12_ic50_estimation(df_qrilc)

    # Group 3: Heatmap and categories (4.13-4.15)
    print_section_header("GROUP 3: Heatmap and Category Proteins (4.13-4.15)")
    fig_4_13_dose_dependent_heatmap(df_qrilc)
    fig_4_14_category_b_depletion(df_qrilc)
    fig_4_15_category_c_induced(df_qrilc)

    # Group 4: Modern visualizations (4.16-4.21, excluding 4.19 placeholder)
    print_section_header("GROUP 4: Modern Visualizations (4.16-4.18, 4.20-4.21)")
    fig_4_16_sankey_diagram(df_qrilc)
    fig_4_17_ridge_plot(df_qrilc, df_trend)
    fig_4_18_sina_beeswarm(df_qrilc)
    # NOTE: fig_4_19 (drug structure) removed - was placeholder
    fig_4_20_lollipop_plot(df_qrilc)
    fig_4_21_biphasic_detection(df_qrilc)

    # Summary
    print_section_header("BATCH 4 COMPLETE")
    print(f"Output directory: {OUTPUT_SUBDIRS['dose_response']}")
    print("\nGenerated 20 figures:")
    print("  - 4.1-4.9: Priority protein dose-response (weighted pathways)")
    print("  - 4.10-4.12: Statistical trend analysis")
    print("  - 4.13-4.15: Heatmap and category proteins")
    print("  - 4.16-4.18, 4.20-4.21: Modern visualizations (4.19 removed)")
    print("\n" + "=" * 70)


if __name__ == "__main__":
    main()
