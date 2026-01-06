#!/usr/bin/env python3
"""
Calculate Hedges' g Effect Sizes for Deconvolved Proteomics Dataset

This script calculates bias-corrected effect sizes (Hedges' g) for the
deconvolved TMT proteomics dataset (10,591 proteins).

Key features:
- Hedges' g with small-sample bias correction
- Three dose comparisons: 1µM, 2.5µM, 10µM vs Vehicle
- Proper handling of n=2 for 10µM treatment

Output: hedges_g_deconvolved_statistics.tsv
"""

import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from datetime import datetime

warnings.filterwarnings('ignore')

# Paths
BASE_DIR = Path('/mnt/storage_4t/pxdo35699_SPS_deep_2025')
DECONV_PATH = BASE_DIR / 'analyzed_dataset_30112025' / 'phase4_quantification_v23_deconvolved' / 'tmt_protein_matrix_v2.36_deconvolved_log2.tsv'
OUTPUT_DIR = BASE_DIR / 'Visualization_30112025' / '09_validation_comparison'
OUTPUT_FILE = OUTPUT_DIR / 'hedges_g_deconvolved_statistics.tsv'

# DEqMS results for FDR values
DEQMS_DIR = BASE_DIR / 'analyzed_dataset_30112025' / 'phase5_statistical_analysis_v5'

# Proteomics-appropriate effect size thresholds
EFFECT_SIZE_THRESHOLDS = {
    'small': 0.8,
    'notable': 0.8,
    'strong': 1.5,
    'definitive': 3.0,
}

# Dose comparisons
DOSE_COMPARISONS = {
    '1uM': {
        'name': '1µM vs Vehicle',
        'treatment_pattern': '1uM',
        'n_treatment': 3,
        'deqms_file': 'deqms_IQDMA_1uM_vs_Vehicle.tsv',
    },
    '2.5uM': {
        'name': '2.5µM vs Vehicle',
        'treatment_pattern': '2.5uM',
        'n_treatment': 3,
        'deqms_file': 'deqms_IQDMA_2_5uM_vs_Vehicle.tsv',
    },
    '10uM': {
        'name': '10µM vs Vehicle',
        'treatment_pattern': '10uM',
        'n_treatment': 2,  # Only 2 replicates!
        'deqms_file': 'deqms_IQDMA_10uM_vs_Vehicle.tsv',
    },
}


def calculate_cohens_d(group1, group2):
    """
    Calculate Cohen's d effect size.

    d = (mean_treatment - mean_vehicle) / pooled_std

    Note: group1 = treatment, group2 = vehicle (for positive d = upregulation)
    """
    # Remove NaN values
    g1 = np.array([x for x in group1 if not np.isnan(x)])
    g2 = np.array([x for x in group2 if not np.isnan(x)])

    n1, n2 = len(g1), len(g2)

    if n1 < 2 or n2 < 2:
        return np.nan, n1, n2

    var1, var2 = np.var(g1, ddof=1), np.var(g2, ddof=1)

    # Pooled standard deviation
    pooled_std = np.sqrt(((n1 - 1) * var1 + (n2 - 1) * var2) / (n1 + n2 - 2))

    if pooled_std == 0 or np.isnan(pooled_std):
        return np.nan, n1, n2

    d = (np.mean(g1) - np.mean(g2)) / pooled_std
    return d, n1, n2


def hedges_correction_factor(n1, n2):
    """
    Calculate Hedges' correction factor J.

    J = 1 - (3 / (4*df + 1))
    where df = n1 + n2 - 2

    This corrects for positive bias in Cohen's d with small samples.

    Correction factors:
    - n1=3, n2=3: df=4, J=0.8235 (17.6% correction)
    - n1=3, n2=2: df=3, J=0.7692 (23.1% correction)
    """
    df = n1 + n2 - 2
    if df <= 0:
        return 1.0
    return 1 - (3 / (4 * df + 1))


def calculate_hedges_g(group1, group2):
    """
    Calculate Hedges' g (bias-corrected effect size).

    g = d × J

    Returns: (hedges_g, cohens_d, correction_factor, n1, n2)
    """
    d, n1, n2 = calculate_cohens_d(group1, group2)

    if np.isnan(d):
        return np.nan, np.nan, np.nan, n1, n2

    J = hedges_correction_factor(n1, n2)
    g = d * J

    return g, d, J, n1, n2


def categorize_effect_size(g):
    """Categorize effect size magnitude."""
    if pd.isna(g):
        return 'Not Calculated'

    abs_g = abs(g)
    if abs_g >= EFFECT_SIZE_THRESHOLDS['definitive']:
        return 'Definitive'
    elif abs_g >= EFFECT_SIZE_THRESHOLDS['strong']:
        return 'Strong'
    elif abs_g >= EFFECT_SIZE_THRESHOLDS['notable']:
        return 'Notable'
    else:
        return 'Small'


def extract_gene_name(protein_id):
    """Extract gene name from UniProt protein ID."""
    # Handle formats like: sp|P60953|CDC42_HUMAN or sp|P60953-1|CDC42_HUMAN
    if '|' in protein_id:
        parts = protein_id.split('|')
        if len(parts) >= 3:
            # Get the part after the last |, which contains GENE_SPECIES
            gene_part = parts[-1]
            if '_' in gene_part:
                return gene_part.split('_')[0]
    # Handle CONT_ entries
    if protein_id.startswith('CONT_'):
        return protein_id
    return protein_id


def load_deqms_results():
    """Load DEqMS results to get logFC and FDR values."""
    deqms_data = {}

    for dose_key, dose_info in DOSE_COMPARISONS.items():
        deqms_file = DEQMS_DIR / dose_info['deqms_file']
        if deqms_file.exists():
            df = pd.read_csv(deqms_file, sep='\t')
            # Create protein -> (logFC, FDR) mapping
            for _, row in df.iterrows():
                protein = row.get('Protein', row.get('protein', ''))
                logfc = row.get('logFC', row.get('log2FC', np.nan))
                fdr = row.get('adj.P.Val', row.get('FDR', row.get('sca.adj.pval', np.nan)))
                if protein:
                    if dose_key not in deqms_data:
                        deqms_data[dose_key] = {}
                    deqms_data[dose_key][protein] = {'logFC': logfc, 'FDR': fdr}
            print(f"  Loaded DEqMS results for {dose_key}: {len(deqms_data.get(dose_key, {}))} proteins")
        else:
            print(f"  Warning: DEqMS file not found for {dose_key}")

    return deqms_data


def main():
    """Calculate Hedges' g for all proteins in deconvolved dataset."""
    print("=" * 70)
    print("HEDGES' g CALCULATION FOR DECONVOLVED PROTEOMICS DATA")
    print("=" * 70)
    print(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

    # Load deconvolved matrix
    print("\n[1/4] Loading deconvolved intensity matrix...")
    df_deconv = pd.read_csv(DECONV_PATH, sep='\t', index_col=0)
    n_proteins = len(df_deconv)
    print(f"  Loaded {n_proteins} proteins")
    print(f"  Columns: {list(df_deconv.columns)[:5]}...")

    # Load DEqMS results for logFC and FDR
    print("\n[2/4] Loading DEqMS results for logFC and FDR values...")
    deqms_data = load_deqms_results()

    # Get intensity column names
    all_cols = df_deconv.columns.tolist()
    vehicle_cols = [c for c in all_cols if 'Vehicle' in c and 'Intensity' in c]
    print(f"\n  Vehicle columns ({len(vehicle_cols)}): {vehicle_cols}")

    # Calculate effect sizes for each dose
    print("\n[3/4] Calculating Hedges' g for each dose comparison...")
    all_results = []

    for dose_key, dose_info in DOSE_COMPARISONS.items():
        print(f"\n  Processing {dose_info['name']}...")

        # Get treatment columns
        pattern = dose_info['treatment_pattern']
        treatment_cols = [c for c in all_cols if pattern in c and 'Intensity' in c and 'Vehicle' not in c]
        print(f"    Treatment columns ({len(treatment_cols)}): {treatment_cols}")

        n_vehicle = len(vehicle_cols)
        n_treatment = len(treatment_cols)
        J_expected = hedges_correction_factor(n_treatment, n_vehicle)
        print(f"    n_vehicle={n_vehicle}, n_treatment={n_treatment}, J={J_expected:.4f}")

        # Get DEqMS data for this dose
        dose_deqms = deqms_data.get(dose_key, {})

        # Calculate for each protein
        for protein_id in df_deconv.index:
            # Get intensity values
            vehicle_values = df_deconv.loc[protein_id, vehicle_cols].values.astype(float)
            treatment_values = df_deconv.loc[protein_id, treatment_cols].values.astype(float)

            # Calculate Hedges' g
            hedges_g, cohens_d, J, n1, n2 = calculate_hedges_g(treatment_values, vehicle_values)

            # Get logFC and FDR from DEqMS
            deqms_info = dose_deqms.get(protein_id, {})
            logfc = deqms_info.get('logFC', np.nan)
            fdr = deqms_info.get('FDR', np.nan)

            # Extract gene name
            gene = extract_gene_name(protein_id)

            # Categorize effect size
            category = categorize_effect_size(hedges_g)

            # Determine significance
            significant = fdr < 0.05 if not pd.isna(fdr) else False

            # Direction
            if pd.isna(hedges_g):
                direction = 'Unknown'
            elif hedges_g > 0:
                direction = 'Up'
            elif hedges_g < 0:
                direction = 'Down'
            else:
                direction = 'Unchanged'

            all_results.append({
                'Dose': dose_key,
                'Gene': gene,
                'Protein': protein_id,
                'Cohens_d': cohens_d,
                'Hedges_g': hedges_g,
                'Correction_factor': J,
                'logFC': logfc,
                'FDR': fdr,
                'Significant': significant,
                'n_vehicle': n2,
                'n_treatment': n1,
                'Effect_Category': category,
                'Direction': direction,
            })

        # Print summary for this dose
        dose_results = [r for r in all_results if r['Dose'] == dose_key]
        valid = sum(1 for r in dose_results if not pd.isna(r['Hedges_g']))
        sig = sum(1 for r in dose_results if r['Significant'])
        print(f"    Calculated: {valid}/{n_proteins} valid effect sizes")
        print(f"    Significant (FDR<0.05): {sig}")

    # Create output dataframe
    print("\n[4/4] Saving results...")
    df_results = pd.DataFrame(all_results)

    # Reorder columns
    column_order = [
        'Dose', 'Gene', 'Protein', 'Cohens_d', 'Hedges_g', 'Correction_factor',
        'logFC', 'FDR', 'Significant', 'n_vehicle', 'n_treatment',
        'Effect_Category', 'Direction'
    ]
    df_results = df_results[column_order]

    # Save to TSV
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    df_results.to_csv(OUTPUT_FILE, sep='\t', index=False)
    print(f"  Saved: {OUTPUT_FILE}")
    print(f"  Total rows: {len(df_results)}")

    # Print summary statistics
    print("\n" + "=" * 70)
    print("SUMMARY STATISTICS")
    print("=" * 70)

    for dose_key in DOSE_COMPARISONS.keys():
        dose_data = df_results[df_results['Dose'] == dose_key]
        valid_g = dose_data['Hedges_g'].dropna()

        print(f"\n{dose_key}:")
        print(f"  Proteins with valid Hedges' g: {len(valid_g)}")
        print(f"  Mean Hedges' g: {valid_g.mean():.4f}")
        print(f"  Median Hedges' g: {valid_g.median():.4f}")
        print(f"  Range: [{valid_g.min():.4f}, {valid_g.max():.4f}]")

        # Effect size categories
        for category in ['Definitive', 'Strong', 'Notable', 'Small']:
            count = len(dose_data[dose_data['Effect_Category'] == category])
            print(f"  {category}: {count}")

    print("\n" + "=" * 70)
    print(f"Completed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 70)

    return df_results


if __name__ == '__main__':
    main()
