#!/usr/bin/env python3
"""
Hedges' g Effect Size Loader for Kinome-Proteomics Integration
==============================================================

Loads pre-calculated Hedges' g values from fig_9_6_effect_size_statistics.tsv
and provides lookup functions for integration analysis.

Key Points:
- Hedges' g = Cohen's d * J (correction factor)
- J = 1 - (3 / (4*df + 1)) where df = n1 + n2 - 2
- For n=3 vs n=3: J = 0.8235 (17.6% reduction from Cohen's d)
- For n=3 vs n=2: J = 0.7692 (23.1% reduction from Cohen's d)

Effect Size Thresholds (Proteomics-Appropriate):
- |g| < 0.8: Small effect
- |g| 0.8-1.5: Notable effect
- |g| 1.5-3.0: Strong effect
- |g| > 3.0: Definitive effect
"""

import pandas as pd
import numpy as np
from pathlib import Path

# Base paths
BASE_DIR = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025")
EFFECT_SIZE_FILE = BASE_DIR / "Visualization_30112025/09_validation_comparison/fig_9_6_effect_size_statistics.tsv"

# Effect size thresholds for proteomics
EFFECT_SIZE_THRESHOLDS = {
    'small': 0.8,
    'notable': 0.8,
    'strong': 1.5,
    'definitive': 3.0,
}

# Correction factors for reference
CORRECTION_FACTORS = {
    '1uM': 0.8235,   # n=3 vs n=3
    '2.5uM': 0.8235, # n=3 vs n=3
    '10uM': 0.7692,  # n=3 vs n=2 (approximate - actual varies slightly)
}

# Gene name mapping for standardization (UniProt abbreviated names to full)
GENE_NAME_MAPPING = {
    'STA5A': 'STAT5A',
    'STA5B': 'STAT5B',
    'STAT5': 'STAT5A',  # Default to A if ambiguous
    'CDC42': 'CDC42',
    'RAC1': 'RAC1',
    'PAK1': 'PAK1',
    'PAK2': 'PAK2',
    'PAK4': 'PAK4',
    'STAT3': 'STAT3',
}


def load_hedges_g_data():
    """
    Load complete Hedges' g dataset from the effect size statistics file.

    Returns:
        pd.DataFrame: Complete effect size data with columns:
            Dose, Gene, Protein, Cohens_d, Hedges_g, Correction_factor,
            logFC, FDR, Significant, n_vehicle, n_treatment
    """
    if not EFFECT_SIZE_FILE.exists():
        raise FileNotFoundError(f"Effect size file not found: {EFFECT_SIZE_FILE}")

    df = pd.read_csv(EFFECT_SIZE_FILE, sep='\t')

    # Standardize gene names
    df['Gene_Standard'] = df['Gene'].map(lambda x: GENE_NAME_MAPPING.get(str(x), str(x)))

    print(f"Loaded {len(df)} effect size records from {EFFECT_SIZE_FILE.name}")
    print(f"Doses available: {df['Dose'].unique().tolist()}")
    print(f"Unique genes: {df['Gene'].nunique()}")

    return df


def get_hedges_g_dict(dose='10uM', select_by='min_fdr'):
    """
    Create dictionary mapping Gene -> Hedges' g for a specific dose.

    Parameters:
    -----------
    dose : str
        '1uM', '2.5uM', or '10uM'
    select_by : str
        How to handle multiple isoforms per gene:
        - 'min_fdr': Take isoform with lowest FDR (most significant)
        - 'max_abs_g': Take isoform with largest absolute Hedges' g
        - 'first': Take first encountered

    Returns:
    --------
    dict: Mapping of Gene -> Hedges' g value
    """
    df = load_hedges_g_data()
    df_dose = df[df['Dose'] == dose].copy()

    if len(df_dose) == 0:
        raise ValueError(f"No data found for dose: {dose}. Available doses: {df['Dose'].unique().tolist()}")

    if select_by == 'min_fdr':
        df_dose = df_dose.sort_values('FDR').drop_duplicates('Gene_Standard', keep='first')
    elif select_by == 'max_abs_g':
        df_dose['abs_g'] = df_dose['Hedges_g'].abs()
        df_dose = df_dose.sort_values('abs_g', ascending=False).drop_duplicates('Gene_Standard', keep='first')
    elif select_by == 'first':
        df_dose = df_dose.drop_duplicates('Gene_Standard', keep='first')
    else:
        raise ValueError(f"Invalid select_by method: {select_by}")

    return dict(zip(df_dose['Gene_Standard'], df_dose['Hedges_g']))


def get_hedges_g_with_metadata(dose='10uM', select_by='min_fdr'):
    """
    Get Hedges' g values with associated metadata for a specific dose.

    Returns:
    --------
    pd.DataFrame: Deduplicated dataframe with Gene, Hedges_g, FDR, Cohens_d, logFC, etc.
    """
    df = load_hedges_g_data()
    df_dose = df[df['Dose'] == dose].copy()

    if select_by == 'min_fdr':
        df_dose = df_dose.sort_values('FDR').drop_duplicates('Gene_Standard', keep='first')
    elif select_by == 'max_abs_g':
        df_dose['abs_g'] = df_dose['Hedges_g'].abs()
        df_dose = df_dose.sort_values('abs_g', ascending=False).drop_duplicates('Gene_Standard', keep='first')

    # Add effect size category
    df_dose['Effect_Size_Category'] = df_dose['Hedges_g'].apply(categorize_effect_size)

    return df_dose


def get_hedges_g_for_gene(gene, dose='10uM'):
    """
    Get Hedges' g for a specific gene at a specific dose.

    Parameters:
    -----------
    gene : str
        Gene symbol (e.g., 'ABL1', 'PAK2')
    dose : str
        Dose level ('1uM', '2.5uM', '10uM')

    Returns:
    --------
    float: Hedges' g value, or np.nan if gene not found
    """
    hedges_dict = get_hedges_g_dict(dose)

    # Try standardized name first
    gene_std = GENE_NAME_MAPPING.get(gene, gene)

    return hedges_dict.get(gene_std, hedges_dict.get(gene, np.nan))


def categorize_effect_size(g):
    """
    Categorize effect size magnitude based on proteomics-appropriate thresholds.

    Parameters:
    -----------
    g : float
        Hedges' g value

    Returns:
    --------
    str: Category name ('Definitive', 'Strong', 'Notable', 'Small', 'Not Detected')
    """
    if pd.isna(g):
        return "Not Detected"

    abs_g = abs(g)

    if abs_g >= EFFECT_SIZE_THRESHOLDS['definitive']:
        return "Definitive"
    elif abs_g >= EFFECT_SIZE_THRESHOLDS['strong']:
        return "Strong"
    elif abs_g >= EFFECT_SIZE_THRESHOLDS['notable']:
        return "Notable"
    else:
        return "Small"


def get_effect_size_color(g):
    """
    Get color for effect size visualization.

    Parameters:
    -----------
    g : float
        Hedges' g value

    Returns:
    --------
    str: Hex color code
    """
    if pd.isna(g):
        return '#CCCCCC'  # Gray - not detected

    abs_g = abs(g)

    if abs_g >= EFFECT_SIZE_THRESHOLDS['definitive']:
        return '#8B0000'  # Dark red - definitive
    elif abs_g >= EFFECT_SIZE_THRESHOLDS['strong']:
        return '#E41A1C'  # Red - strong
    elif abs_g >= EFFECT_SIZE_THRESHOLDS['notable']:
        return '#FF7F00'  # Orange - notable
    else:
        return '#377EB8'  # Blue - small


def calculate_hedges_g(group1, group2):
    """
    Calculate Hedges' g from two groups of values.

    This is a reference implementation - the main project uses pre-calculated values.

    Parameters:
    -----------
    group1 : array-like
        First group (e.g., vehicle)
    group2 : array-like
        Second group (e.g., treatment)

    Returns:
    --------
    float: Hedges' g effect size
    """
    group1 = np.array(group1)
    group2 = np.array(group2)

    n1, n2 = len(group1), len(group2)

    if n1 < 2 or n2 < 2:
        return np.nan

    # Calculate pooled standard deviation
    var1 = np.var(group1, ddof=1)
    var2 = np.var(group2, ddof=1)

    pooled_std = np.sqrt(((n1 - 1) * var1 + (n2 - 1) * var2) / (n1 + n2 - 2))

    if pooled_std == 0:
        return np.nan

    # Cohen's d
    d = (np.mean(group2) - np.mean(group1)) / pooled_std

    # Hedges' g correction factor
    df = n1 + n2 - 2
    j = 1 - (3 / (4 * df + 1))

    # Hedges' g
    g = d * j

    return g


def get_summary_statistics():
    """
    Get summary statistics for the Hedges' g dataset.

    Returns:
    --------
    dict: Summary statistics by dose
    """
    df = load_hedges_g_data()

    summary = {}
    for dose in df['Dose'].unique():
        df_dose = df[df['Dose'] == dose]
        summary[dose] = {
            'n_proteins': len(df_dose),
            'n_unique_genes': df_dose['Gene'].nunique(),
            'mean_hedges_g': df_dose['Hedges_g'].mean(),
            'std_hedges_g': df_dose['Hedges_g'].std(),
            'n_definitive': (df_dose['Hedges_g'].abs() >= 3.0).sum(),
            'n_strong': ((df_dose['Hedges_g'].abs() >= 1.5) & (df_dose['Hedges_g'].abs() < 3.0)).sum(),
            'n_notable': ((df_dose['Hedges_g'].abs() >= 0.8) & (df_dose['Hedges_g'].abs() < 1.5)).sum(),
            'n_small': (df_dose['Hedges_g'].abs() < 0.8).sum(),
            'correction_factor': df_dose['Correction_factor'].mean(),
        }

    return summary


if __name__ == '__main__':
    # Test the module
    print("=" * 70)
    print("HEDGES' G LOADER MODULE TEST")
    print("=" * 70)

    # Load data
    df = load_hedges_g_data()
    print(f"\nTotal records: {len(df)}")
    print(f"Columns: {list(df.columns)}")

    # Get summary
    print("\n" + "-" * 40)
    print("SUMMARY BY DOSE:")
    summary = get_summary_statistics()
    for dose, stats in summary.items():
        print(f"\n{dose}:")
        for key, val in stats.items():
            if isinstance(val, float):
                print(f"  {key}: {val:.4f}")
            else:
                print(f"  {key}: {val}")

    # Test lookups for key kinases
    print("\n" + "-" * 40)
    print("KINASE HEDGES' G VALUES (10uM):")
    test_kinases = ['ABL1', 'PAK2', 'CDK7', 'PLK1', 'AURKB', 'JAK1', 'CDC42', 'STAT3']
    for kinase in test_kinases:
        g = get_hedges_g_for_gene(kinase, '10uM')
        cat = categorize_effect_size(g)
        if pd.isna(g):
            print(f"  {kinase}: Not detected in proteomics")
        else:
            print(f"  {kinase}: g = {g:.3f} ({cat})")

    print("\n" + "=" * 70)
    print("MODULE TEST COMPLETE")
    print("=" * 70)
