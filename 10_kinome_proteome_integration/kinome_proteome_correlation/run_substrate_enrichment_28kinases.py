#!/usr/bin/env python3
"""
Substrate Enrichment Analysis for 28-Kinase Union Dataset
PXD035699 IQDMA-SeAx Proteomics Project

This script analyzes whether substrates of the 28 detected kinases show
enrichment in significantly changed proteins using Hedges' g effect sizes.

Data Sources:
- Kinases: kinome_28kinase_union.tsv (28 detected kinases)
- Substrates: OmniPath kinase-substrate interactions
- Proteomics: fig_9_6_effect_size_statistics.tsv (QRILC Hedges' g)

Methods:
1. Query OmniPath for substrates of each detected kinase
2. Match substrates to proteomics dataset
3. Fisher exact test for enrichment in significant proteins
4. Calculate median Hedges' g for each kinase's substrates
"""

import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
from scipy import stats
import os
import warnings
warnings.filterwarnings('ignore')

# Configuration
KINASE_FILE = '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration/data/processed/kinome_28kinase_union.tsv'
OMNIPATH_FILE = '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration/data/external/omnipath/omnipath_kinase_substrates_raw.tsv'
PROTEOMICS_FILE = '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Visualization_30112025/09_validation_comparison/fig_9_6_effect_size_statistics.tsv'
OUTPUT_DIR = '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration/analysis/03_substrate_enrichment/'

# Effect size thresholds
HEDGES_G_THRESHOLD = 0.8  # Notable effect size
FDR_THRESHOLD = 0.05

def load_detected_kinases():
    """Load the 28 detected kinases from union dataset."""
    df = pd.read_csv(KINASE_FILE, sep='\t')
    detected = df[df['Detection_Source'] != 'Not_Detected'].copy()
    kinases = detected['Kinase'].tolist()
    print(f"Loaded {len(kinases)} detected kinases")
    return kinases, detected

def load_omnipath_data():
    """Load OmniPath kinase-substrate interactions."""
    df = pd.read_csv(OMNIPATH_FILE, sep='\t')
    print(f"Loaded {len(df)} kinase-substrate pairs from OmniPath")
    print(f"Unique kinases in OmniPath: {df['kinase'].nunique()}")
    return df

def load_proteomics_data():
    """Load QRILC Hedges' g proteomics data."""
    df = pd.read_csv(PROTEOMICS_FILE, sep='\t')

    # Filter to 10uM dose only
    df_10um = df[df['Dose'] == '10uM'].copy()
    print(f"Loaded {len(df_10um)} proteins at 10uM")

    # Extract gene symbols from Protein column
    # Format: sp|P12345|GENE_HUMAN or similar
    df_10um['Gene_Standard'] = df_10um['Protein'].str.extract(r'\|([A-Z0-9]+)_', expand=False)

    # Some may not match, try Gene column
    df_10um.loc[df_10um['Gene_Standard'].isna(), 'Gene_Standard'] = df_10um.loc[df_10um['Gene_Standard'].isna(), 'Gene']

    print(f"Unique genes: {df_10um['Gene_Standard'].nunique()}")

    # Categorize effect sizes
    df_10um['Effect_Category'] = pd.cut(
        df_10um['Hedges_g'].abs(),
        bins=[0, 0.8, 1.5, 3.0, np.inf],
        labels=['Small', 'Notable', 'Strong', 'Definitive']
    )

    return df_10um

def get_substrates_for_kinases(omnipath_df, kinases):
    """Get substrates for each detected kinase from OmniPath."""
    kinase_substrates = {}

    for kinase in kinases:
        # Query OmniPath for this kinase
        subs = omnipath_df[omnipath_df['kinase'] == kinase]['substrate_genesymbol'].unique().tolist()
        kinase_substrates[kinase] = subs

    print(f"\nSubstrate counts for detected kinases:")
    total_subs = 0
    for kinase in sorted(kinase_substrates.keys(), key=lambda k: len(kinase_substrates[k]), reverse=True):
        n_subs = len(kinase_substrates[kinase])
        total_subs += n_subs
        if n_subs > 0:
            print(f"  {kinase}: {n_subs} substrates")

    print(f"Total unique K-S pairs: {total_subs}")
    return kinase_substrates

def match_substrates_to_proteomics(kinase_substrates, proteomics_df):
    """Match kinase substrates to proteomics data."""
    proteomics_genes = set(proteomics_df['Gene_Standard'].dropna().values)

    results = []
    for kinase, substrates in kinase_substrates.items():
        if len(substrates) == 0:
            results.append({
                'Kinase': kinase,
                'Total_Substrates': 0,
                'Detected_Substrates': 0,
                'Detection_Rate': 0
            })
            continue

        detected = [s for s in substrates if s in proteomics_genes]

        results.append({
            'Kinase': kinase,
            'Total_Substrates': len(substrates),
            'Detected_Substrates': len(detected),
            'Detection_Rate': len(detected) / len(substrates) * 100 if len(substrates) > 0 else 0,
            'Detected_List': detected
        })

    return pd.DataFrame(results)

def calculate_enrichment(kinase_substrates, proteomics_df, kinase_data):
    """Calculate Fisher exact test enrichment for each kinase."""
    proteomics_genes = set(proteomics_df['Gene_Standard'].dropna().values)

    # Define significant proteins (|Hedges' g| >= threshold)
    significant = proteomics_df[
        (proteomics_df['Hedges_g'].abs() >= HEDGES_G_THRESHOLD) |
        (proteomics_df['FDR'] < FDR_THRESHOLD)
    ]['Gene_Standard'].unique()

    n_total = len(proteomics_genes)
    n_significant = len(significant)
    n_not_significant = n_total - n_significant

    print(f"\nEnrichment analysis:")
    print(f"  Total proteins: {n_total}")
    print(f"  Significant (|g|>={HEDGES_G_THRESHOLD} or FDR<{FDR_THRESHOLD}): {n_significant}")

    results = []
    for kinase, substrates in kinase_substrates.items():
        detected = [s for s in substrates if s in proteomics_genes]

        if len(detected) < 2:
            results.append({
                'Kinase': kinase,
                'Detected_Substrates': len(detected),
                'Sig_Substrates': 0,
                'Odds_Ratio': np.nan,
                'P_value': np.nan,
                'FDR': np.nan
            })
            continue

        # Count significant substrates
        sig_subs = [s for s in detected if s in significant]
        nonsig_subs = [s for s in detected if s not in significant]

        # Fisher exact test
        # 2x2 table: [sig_sub, nonsig_sub], [other_sig, other_nonsig]
        a = len(sig_subs)  # substrates that are significant
        b = len(nonsig_subs)  # substrates that are not significant
        c = n_significant - a  # other significant proteins
        d = n_not_significant - b  # other non-significant proteins

        table = [[a, b], [c, d]]
        odds_ratio, p_value = fisher_exact(table, alternative='greater')

        results.append({
            'Kinase': kinase,
            'Detected_Substrates': len(detected),
            'Sig_Substrates': a,
            'Odds_Ratio': odds_ratio,
            'P_value': p_value
        })

    results_df = pd.DataFrame(results)

    # FDR correction (Benjamini-Hochberg)
    valid = results_df['P_value'].notna()
    if valid.sum() > 0:
        from scipy.stats import rankdata
        pvals = results_df.loc[valid, 'P_value'].values
        n = len(pvals)
        ranked = rankdata(pvals)
        fdr = pvals * n / ranked
        fdr = np.minimum.accumulate(fdr[::-1])[::-1]  # Monotonic
        fdr = np.minimum(fdr, 1)
        results_df.loc[valid, 'FDR'] = fdr

    return results_df

def calculate_substrate_effects(kinase_substrates, proteomics_df):
    """Calculate median Hedges' g for each kinase's substrates."""
    results = []

    for kinase, substrates in kinase_substrates.items():
        # Match substrates to proteomics
        matched = proteomics_df[proteomics_df['Gene_Standard'].isin(substrates)]

        if len(matched) == 0:
            results.append({
                'Kinase': kinase,
                'N_Substrates_Matched': 0,
                'Median_Hedges_g': np.nan,
                'Mean_Hedges_g': np.nan,
                'N_Downregulated': 0,
                'N_Upregulated': 0
            })
            continue

        hedges_g = matched['Hedges_g'].values

        results.append({
            'Kinase': kinase,
            'N_Substrates_Matched': len(matched),
            'Median_Hedges_g': np.median(hedges_g),
            'Mean_Hedges_g': np.mean(hedges_g),
            'Std_Hedges_g': np.std(hedges_g),
            'N_Downregulated': (hedges_g < -0.8).sum(),
            'N_Upregulated': (hedges_g > 0.8).sum()
        })

    return pd.DataFrame(results)

def save_results(substrate_counts, enrichment_df, effect_df, kinase_data):
    """Save all results."""
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Merge all results
    merged = substrate_counts.merge(enrichment_df[['Kinase', 'Sig_Substrates', 'Odds_Ratio', 'P_value', 'FDR']],
                                     on='Kinase', how='left')
    merged = merged.merge(effect_df[['Kinase', 'Median_Hedges_g', 'Mean_Hedges_g', 'N_Downregulated', 'N_Upregulated']],
                          on='Kinase', how='left')

    # Add kinome inhibition data
    merged = merged.merge(kinase_data[['Kinase', 'Kinome_Inhibition_Pct', 'Kinome_Pathway']],
                          on='Kinase', how='left')

    # Save main table
    output_tsv = OUTPUT_DIR + 'substrate_enrichment_28kinases.tsv'
    merged.to_csv(output_tsv, sep='\t', index=False)
    print(f"\nResults saved: {output_tsv}")

    # Save summary
    output_summary = OUTPUT_DIR + 'substrate_enrichment_summary_28kinases.txt'
    with open(output_summary, 'w') as f:
        f.write("=" * 70 + "\n")
        f.write("SUBSTRATE ENRICHMENT ANALYSIS\n")
        f.write("28-Kinase Union Dataset (Hedges' g Effect Sizes)\n")
        f.write("PXD035699 IQDMA-SeAx CTCL Proteomics Project\n")
        f.write("=" * 70 + "\n\n")

        f.write("DATA SOURCES:\n")
        f.write("-" * 40 + "\n")
        f.write(f"  Kinases: 28 detected (25 Both + 2 QRILC + 1 Deconv)\n")
        f.write(f"  Substrates: OmniPath kinase-substrate database\n")
        f.write(f"  Proteomics: QRILC Hedges' g at 10uM\n\n")

        f.write("ENRICHMENT THRESHOLDS:\n")
        f.write("-" * 40 + "\n")
        f.write(f"  Hedges' g threshold: |g| >= {HEDGES_G_THRESHOLD}\n")
        f.write(f"  FDR threshold: < {FDR_THRESHOLD}\n\n")

        f.write("SUBSTRATE DETECTION:\n")
        f.write("-" * 40 + "\n")
        kinases_with_subs = merged[merged['Total_Substrates'] > 0]
        f.write(f"  Kinases with OmniPath substrates: {len(kinases_with_subs)}\n")
        f.write(f"  Total substrate pairs: {merged['Total_Substrates'].sum()}\n")
        f.write(f"  Substrates detected in proteomics: {merged['Detected_Substrates'].sum()}\n\n")

        f.write("TOP KINASES BY SUBSTRATE COUNT:\n")
        f.write("-" * 40 + "\n")
        top = merged.nlargest(10, 'Detected_Substrates')
        for _, row in top.iterrows():
            f.write(f"  {row['Kinase']:8s}: {row['Detected_Substrates']:3.0f}/{row['Total_Substrates']:3.0f} detected")
            if pd.notna(row['Median_Hedges_g']):
                f.write(f", median g = {row['Median_Hedges_g']:+.3f}")
            f.write("\n")

        f.write("\nENRICHMENT RESULTS (P < 0.05):\n")
        f.write("-" * 40 + "\n")
        sig = merged[merged['P_value'] < 0.05].sort_values('P_value')
        if len(sig) > 0:
            for _, row in sig.iterrows():
                f.write(f"  {row['Kinase']:8s}: OR = {row['Odds_Ratio']:.2f}, P = {row['P_value']:.4f}\n")
        else:
            f.write("  No kinases showed significant enrichment at P < 0.05\n")

        f.write("\n" + "=" * 70 + "\n")
        f.write("Analysis completed.\n")

    print(f"Summary saved: {output_summary}")
    return merged

def main():
    """Main analysis pipeline."""
    print("=" * 70)
    print("SUBSTRATE ENRICHMENT ANALYSIS: 28-KINASE UNION")
    print("=" * 70)

    # Load data
    kinases, kinase_data = load_detected_kinases()
    omnipath_df = load_omnipath_data()
    proteomics_df = load_proteomics_data()

    # Get substrates for detected kinases
    kinase_substrates = get_substrates_for_kinases(omnipath_df, kinases)

    # Match substrates to proteomics
    substrate_counts = match_substrates_to_proteomics(kinase_substrates, proteomics_df)

    # Calculate enrichment
    enrichment_df = calculate_enrichment(kinase_substrates, proteomics_df, kinase_data)

    # Calculate substrate effects
    effect_df = calculate_substrate_effects(kinase_substrates, proteomics_df)

    # Save results
    results = save_results(substrate_counts, enrichment_df, effect_df, kinase_data)

    print("\n" + "=" * 70)
    print("SUBSTRATE ENRICHMENT ANALYSIS COMPLETE")
    print("=" * 70)

    return results

if __name__ == '__main__':
    main()
