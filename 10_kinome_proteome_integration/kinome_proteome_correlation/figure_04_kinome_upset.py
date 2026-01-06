#!/usr/bin/env python3
"""
Figure 04: Kinome UpSet Plot
PXD035699 IQDMA-SeAx Proteomics Project

Extracted from: generate_all_visualizations.py (lines 337-409)
Data Source: kinome_detection_table.tsv (uses DEqMS sca.adj.pval)
Data Status: VERIFIED CORRECT
  - DEqMS uses QRILC input: tmt_protein_matrix_v2.35_qrilc_log2.tsv
  - FDR column: sca.adj.pval (DEqMS spectral-count adjusted)
  - Cross-verified: PAK2 FDR = 0.0856 matches both files
Biological Question: What is the overlap between inhibited, detected, and significant kinases?
Reference: advanced_visualizations/static/04_kinome_upset.png

Sets:
  1. High Inhibition (≥40%) - from kinome screen
  2. Detected in Proteomics - from detection table
  3. Significant (FDR<0.05) - from DEqMS sca.adj.pval
  4. KEA3 Concordant - from KEA3 kinase inference
"""

import os
import warnings
warnings.filterwarnings('ignore')

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from upsetplot import from_memberships, UpSet

# Configuration
BASE_DIR = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration"
KINOME_FILE = f"{BASE_DIR}/data/raw/kinome_screen_data.tsv"
DETECTION_FILE = f"{BASE_DIR}/analysis/01_kinome_detection/kinome_detection_table.tsv"
KEA3_FILE = f"{BASE_DIR}/analysis/04_kea3_inference/kea3_kinome_comparison.tsv"
OUTPUT_DIR = f"{BASE_DIR}/figures"
DPI = 300


def create_upset_plot():
    """
    Figure 4: Kinome UpSet Plot
    Sets: High Inhibition, Detected in Proteomics, Significant (FDR<0.05), KEA3 Concordant

    EXTRACTED FROM generate_all_visualizations.py lines 337-409
    """
    print("\nCreating Figure 4: Kinome UpSet Plot...")

    # Load data
    kinome = pd.read_csv(KINOME_FILE, sep='\t')
    detection = pd.read_csv(DETECTION_FILE, sep='\t')
    kea3 = pd.read_csv(KEA3_FILE, sep='\t')

    print(f"  Loaded {len(kinome)} kinases from kinome screen")
    print(f"  Loaded {len(detection)} kinases from detection table")
    print(f"  Loaded {len(kea3)} kinases from KEA3 comparison")

    # Merge all data
    merged = kinome.merge(
        detection[['Kinase', 'Detected_In_Proteomics', 'Proteomics_FDR_10uM']],
        on='Kinase', how='left'
    )

    # Check KEA3 concordance
    kea3_concordant = set(kea3[kea3['Concordance'] == 'CONCORDANT']['Kinase'].values) if 'Concordance' in kea3.columns else set()
    print(f"  KEA3 concordant kinases: {len(kea3_concordant)}")

    # Build membership lists
    memberships = []
    kinase_names = []

    # Count sets for verification
    n_high_inhib = 0
    n_detected = 0
    n_significant = 0
    n_kea3 = 0

    for idx, row in merged.iterrows():
        sets = []

        # High inhibition (≥40%)
        if row['Inhibition_Percent'] >= 40:
            sets.append('High Inhibition (≥40%)')
            n_high_inhib += 1

        # Detected in proteomics
        if row.get('Detected_In_Proteomics') == 'YES':
            sets.append('Detected in Proteomics')
            n_detected += 1

        # Significant change (FDR < 0.05)
        fdr = row.get('Proteomics_FDR_10uM')
        if pd.notna(fdr) and fdr < 0.05:
            sets.append('Significant (FDR<0.05)')
            n_significant += 1

        # KEA3 concordant
        if row['Kinase'] in kea3_concordant:
            sets.append('KEA3 Concordant')
            n_kea3 += 1

        if sets:  # Only include kinases with at least one membership
            memberships.append(sets)
            kinase_names.append(row['Kinase'])

    print(f"\n  Set membership counts:")
    print(f"    High Inhibition (≥40%): {n_high_inhib}")
    print(f"    Detected in Proteomics: {n_detected}")
    print(f"    Significant (FDR<0.05): {n_significant}")
    print(f"    KEA3 Concordant: {n_kea3}")
    print(f"  Kinases with ≥1 membership: {len(memberships)}")

    # Create UpSet data
    upset_data = from_memberships(memberships)

    # Create figure with reduced margins
    fig = plt.figure(figsize=(12, 7))

    upset = UpSet(upset_data,
                  subset_size='count',
                  show_counts=True,
                  sort_by='cardinality',
                  sort_categories_by='cardinality',
                  facecolor='#3498db',
                  element_size=46)  # Increased from 40

    upset.plot(fig=fig)

    # Increase internal font sizes
    for ax in fig.axes:
        # Increase tick label font sizes
        ax.tick_params(axis='both', labelsize=12)
        # Increase axis label font sizes
        if ax.get_xlabel():
            ax.set_xlabel(ax.get_xlabel(), fontsize=13)
        if ax.get_ylabel():
            ax.set_ylabel(ax.get_ylabel(), fontsize=13)

    plt.suptitle('Kinome-Proteomics Set Overlaps',
                 fontsize=14, fontweight='bold', y=0.98)

    # Reduce margins
    plt.subplots_adjust(left=0.08, right=0.98, top=0.92, bottom=0.08)

    # Save
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    output_path = f"{OUTPUT_DIR}/figure_04_kinome_upset.png"
    plt.savefig(output_path, dpi=DPI, bbox_inches='tight', facecolor='white', pad_inches=0.1)
    plt.close()

    print(f"\n  Saved: {output_path}")
    return output_path


def main():
    """Main function."""
    print("=" * 70)
    print("FIGURE 04: KINOME UPSET PLOT")
    print("=" * 70)

    output_path = create_upset_plot()

    print("\n" + "=" * 70)
    print("FIGURE 04 COMPLETE")
    print(f"Output: {output_path}")
    print("=" * 70)

    return output_path


if __name__ == '__main__':
    main()
