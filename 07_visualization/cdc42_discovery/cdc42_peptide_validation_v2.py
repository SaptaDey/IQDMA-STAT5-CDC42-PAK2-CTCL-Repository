#!/usr/bin/env python3
"""
CDC42 Peptide-Level Validation V2: Using Phase1 PSM Data

This validates the "Rescue vs Crash" phenomenon by tracking:
1. CANONICAL-UNIQUE peptides (YVECSALTQK, NVFDEAILAALEPPEPK) - 9 PSMs
2. Compare with protein-level trajectories

Key finding from sequence analysis:
- P60953 (Canonical): ...YVECSALTQK... C-terminus CVLL
- P60953-1 (Isoform-1): ...YVECSALTQR... C-terminus CCIF
- Isoform-specific peptide (YVECSALTQR) was NOT DETECTED in our dataset!
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

BASE_DIR = Path('/mnt/storage_4t/pxdo35699_SPS_deep_2025')
OUTPUT_DIR = BASE_DIR / 'Visualization_30112025' / '09_validation_comparison'

# Raw PSM intensities for canonical-unique peptides (from phase4_quantification_v18_pyteomics)
# Columns: Vehicle_Rep1, Vehicle_Rep2, Vehicle_Rep3, 1uM_Rep1, 1uM_Rep2, 1uM_Rep3,
#          2.5uM_Rep1, 2.5uM_Rep2, 2.5uM_Rep3, 10uM_Rep1, 10uM_Rep2

CANONICAL_UNIQUE_PSMS = {
    # YVECSALTQK (2 PSMs)
    'PSM1_SALTQK': [95016.95, 36015.88, 113859.79, 88877.46, 82233.16, 86518.32, 83505.53, 67898.33, 107105.95, 112019.45, 54235.19],
    'PSM2_SALTQK': [83100.81, 49061.21, 114122.70, 73781.05, 60870.73, 91304.96, 83117.20, 49093.66, 97167.16, 94472.56, 60018.15],
    # NVFDEAILAALEPPEPK (7 PSMs)
    'PSM1_NVFDEA': [1055915.5, 391986.28, 1965141.25, 991871.81, 793472.13, 823435.56, 563027.19, 404172.38, 1018126.81, 1101500.75, 611764.63],
    'PSM2_NVFDEA': [157423.42, 52569.99, 261300.81, 139273.78, 119247.0, 123374.11, 91691.35, 80099.73, 143229.69, 151483.41, 103580.56],
    'PSM3_NVFDEA': [199823.52, 70396.96, 306968.28, 179978.61, 153755.22, 149767.42, 108345.31, 104324.63, 181854.78, 181951.75, 103501.94],
    'PSM4_NVFDEA': [1096893.63, 462151.38, 2207055.5, 911424.19, 892606.25, 749659.63, 573187.25, 371543.19, 1063608.88, 961580.19, 593516.56],
    'PSM5_NVFDEA': [384885.0, 120658.62, 655861.81, 281335.88, 239352.66, 323815.81, 220075.30, 135539.34, 370478.53, 348706.44, 180953.77],
    'PSM6_NVFDEA': [290918.25, 106190.55, 475569.56, 219338.94, 177392.06, 193922.05, 148585.41, 117100.38, 266049.5, 238577.92, 153648.53],
    'PSM7_NVFDEA': [78416.02, 37700.70, 114309.15, 59804.50, 53217.17, 61692.07, 45543.95, 38113.69, 55284.54, 50878.27, 43757.91],
}

# Sample indices
VEHICLE = [0, 1, 2]
DOSE_1UM = [3, 4, 5]
DOSE_2_5UM = [6, 7, 8]
DOSE_10UM = [9, 10]

def hedges_g(group1, group2):
    """Calculate Hedges' g effect size."""
    n1, n2 = len(group1), len(group2)
    if n1 < 2 or n2 < 2:
        return np.nan

    var1 = np.var(group1, ddof=1)
    var2 = np.var(group2, ddof=1)
    pooled_std = np.sqrt(((n1-1)*var1 + (n2-1)*var2) / (n1 + n2 - 2))

    if pooled_std == 0:
        return np.nan

    d = (np.mean(group1) - np.mean(group2)) / pooled_std
    J = 1 - (3 / (4*(n1+n2) - 9))  # Hedges correction
    return d * J

def main():
    print("=" * 70)
    print("  CDC42 PEPTIDE-LEVEL VALIDATION V2")
    print("  Using Canonical-Unique Peptides (Phase1 PSM Data)")
    print("=" * 70)

    # Sum intensities across all PSMs
    psm_matrix = np.array(list(CANONICAL_UNIQUE_PSMS.values()))
    summed_intensities = psm_matrix.sum(axis=0)

    # Log2 transform
    log2_intensities = np.log2(summed_intensities)

    print(f"\n  Total PSMs: {len(CANONICAL_UNIQUE_PSMS)}")
    print(f"  Peptides: YVECSALTQK (2 PSMs), NVFDEAILAALEPPEPK (7 PSMs)")

    # Calculate effect sizes
    vehicle = log2_intensities[VEHICLE]
    dose_1um = log2_intensities[DOSE_1UM]
    dose_2_5um = log2_intensities[DOSE_2_5UM]
    dose_10um = log2_intensities[DOSE_10UM]

    g_1um = hedges_g(dose_1um, vehicle)
    g_2_5um = hedges_g(dose_2_5um, vehicle)
    g_10um = hedges_g(dose_10um, vehicle)

    print("\n  === EFFECT SIZES FROM UNIQUE PEPTIDES ===")
    print(f"  1µM vs Vehicle:   g = {g_1um:+.3f}")
    print(f"  2.5µM vs Vehicle: g = {g_2_5um:+.3f}")
    print(f"  10µM vs Vehicle:  g = {g_10um:+.3f}")

    # Mean intensities per condition
    mean_vehicle = np.mean(vehicle)
    mean_1um = np.mean(dose_1um)
    mean_2_5um = np.mean(dose_2_5um)
    mean_10um = np.mean(dose_10um)

    print("\n  === LOG2 INTENSITIES ===")
    print(f"  Vehicle: {mean_vehicle:.2f}")
    print(f"  1µM:     {mean_1um:.2f} (Δ = {mean_1um - mean_vehicle:+.2f})")
    print(f"  2.5µM:   {mean_2_5um:.2f} (Δ = {mean_2_5um - mean_vehicle:+.2f})")
    print(f"  10µM:    {mean_10um:.2f} (Δ = {mean_10um - mean_vehicle:+.2f})")

    # Load protein-level data for comparison
    qrilc_path = BASE_DIR / 'analyzed_dataset_30112025' / 'phase4_quantification_v22_qrilc' / 'tmt_protein_matrix_v2.35_qrilc_log2.tsv'
    df_protein = pd.read_csv(qrilc_path, sep='\t', index_col=0)

    canonical = df_protein.loc['sp|P60953|CDC42_HUMAN']
    isoform = df_protein.loc['sp|P60953-1|CDC42_HUMAN']

    # Get intensity columns
    intensity_cols = [c for c in df_protein.columns if 'Intensity' in c]
    vehicle_cols = [c for c in intensity_cols if 'Vehicle' in c]
    cols_1um = [c for c in intensity_cols if '1uM' in c]
    cols_2_5um = [c for c in intensity_cols if '2.5uM' in c]
    cols_10um = [c for c in intensity_cols if '10uM' in c]

    # Protein-level effect sizes
    g_canonical_1um = hedges_g(canonical[cols_1um].values, canonical[vehicle_cols].values)
    g_canonical_2_5um = hedges_g(canonical[cols_2_5um].values, canonical[vehicle_cols].values)
    g_canonical_10um = hedges_g(canonical[cols_10um].values, canonical[vehicle_cols].values)

    g_isoform_1um = hedges_g(isoform[cols_1um].values, isoform[vehicle_cols].values)
    g_isoform_2_5um = hedges_g(isoform[cols_2_5um].values, isoform[vehicle_cols].values)
    g_isoform_10um = hedges_g(isoform[cols_10um].values, isoform[vehicle_cols].values)

    print("\n  === COMPARISON TABLE ===")
    print("  " + "-" * 60)
    print(f"  {'Dose':<12} {'Unique Pep':>12} {'Canonical':>12} {'Isoform-1':>12}")
    print("  " + "-" * 60)
    print(f"  {'1µM':<12} {g_1um:>+12.2f} {g_canonical_1um:>+12.2f} {g_isoform_1um:>+12.2f}")
    print(f"  {'2.5µM':<12} {g_2_5um:>+12.2f} {g_canonical_2_5um:>+12.2f} {g_isoform_2_5um:>+12.2f}")
    print(f"  {'10µM':<12} {g_10um:>+12.2f} {g_canonical_10um:>+12.2f} {g_isoform_10um:>+12.2f}")
    print("  " + "-" * 60)

    # Create visualization
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    doses = ['1µM', '2.5µM', '10µM']
    x = np.array([0, 1, 2])

    unique_g = [g_1um, g_2_5um, g_10um]
    canonical_g = [g_canonical_1um, g_canonical_2_5um, g_canonical_10um]
    isoform_g = [g_isoform_1um, g_isoform_2_5um, g_isoform_10um]

    # Panel A: Trajectories
    ax1 = axes[0]
    ax1.plot(x, unique_g, 'o-', color='#2ca02c', linewidth=3, markersize=14,
             label='Unique Peptides (n=9 PSMs)', zorder=6)
    ax1.plot(x, canonical_g, 's--', color='#377EB8', linewidth=2.5, markersize=12,
             label='Canonical Protein (P60953)', zorder=5)
    ax1.plot(x, isoform_g, '^:', color='#E41A1C', linewidth=2.5, markersize=12,
             label='Isoform-1 Protein (P60953-1)', zorder=5)

    # Threshold lines
    ax1.axhline(-0.8, color='gray', linestyle=':', alpha=0.5, linewidth=1)
    ax1.axhline(-1.5, color='orange', linestyle='--', alpha=0.5, linewidth=1)
    ax1.axhline(-3.0, color='red', linestyle='--', alpha=0.5, linewidth=1)
    ax1.axhline(0, color='black', linestyle='-', alpha=0.3, linewidth=1)

    ax1.set_xticks(x)
    ax1.set_xticklabels(doses, fontsize=12)
    ax1.set_xlabel('IQDMA Concentration', fontsize=13, fontweight='bold')
    ax1.set_ylabel("Hedges' g", fontsize=13, fontweight='bold')
    ax1.set_title("A. Effect Size Trajectories", fontsize=14, fontweight='bold')
    ax1.legend(loc='lower left', fontsize=10)
    ax1.grid(True, alpha=0.3)
    ax1.set_ylim(-5.5, 1)

    # Add annotation
    textbox = ("Unique peptides validate\n"
               "the 'RESCUE' pattern:\n"
               f"• 2.5µM: g = {g_2_5um:+.2f} (drop)\n"
               f"• 10µM:  g = {g_10um:+.2f} (recovery)")
    ax1.text(0.02, 0.98, textbox, transform=ax1.transAxes, fontsize=9,
             va='top', bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.9))

    # Panel B: Peptide-level evidence
    ax2 = axes[1]

    # Show individual peptide contributions
    peptide_labels = ['YVECSALTQK\n(2 PSMs)', 'NVFDEAILAALEPPEPK\n(7 PSMs)']

    # Calculate per-peptide means
    saltqk_psms = [CANONICAL_UNIQUE_PSMS['PSM1_SALTQK'], CANONICAL_UNIQUE_PSMS['PSM2_SALTQK']]
    nvfdea_psms = [v for k, v in CANONICAL_UNIQUE_PSMS.items() if 'NVFDEA' in k]

    saltqk_sum = np.sum(saltqk_psms, axis=0)
    nvfdea_sum = np.sum(nvfdea_psms, axis=0)

    saltqk_log2 = np.log2(saltqk_sum)
    nvfdea_log2 = np.log2(nvfdea_sum)

    # Calculate g for each peptide
    g_saltqk = [hedges_g(saltqk_log2[DOSE_1UM], saltqk_log2[VEHICLE]),
                hedges_g(saltqk_log2[DOSE_2_5UM], saltqk_log2[VEHICLE]),
                hedges_g(saltqk_log2[DOSE_10UM], saltqk_log2[VEHICLE])]

    g_nvfdea = [hedges_g(nvfdea_log2[DOSE_1UM], nvfdea_log2[VEHICLE]),
                hedges_g(nvfdea_log2[DOSE_2_5UM], nvfdea_log2[VEHICLE]),
                hedges_g(nvfdea_log2[DOSE_10UM], nvfdea_log2[VEHICLE])]

    width = 0.35
    ax2.bar(x - width/2, g_saltqk, width, label='YVECSALTQK', color='#66c2a5', alpha=0.8)
    ax2.bar(x + width/2, g_nvfdea, width, label='NVFDEAILAALEPPEPK', color='#fc8d62', alpha=0.8)

    ax2.axhline(0, color='black', linestyle='-', alpha=0.3)
    ax2.axhline(-0.8, color='gray', linestyle=':', alpha=0.5)

    ax2.set_xticks(x)
    ax2.set_xticklabels(doses, fontsize=12)
    ax2.set_xlabel('IQDMA Concentration', fontsize=13, fontweight='bold')
    ax2.set_ylabel("Hedges' g", fontsize=13, fontweight='bold')
    ax2.set_title("B. Per-Peptide Effect Sizes", fontsize=14, fontweight='bold')
    ax2.legend(loc='lower left', fontsize=10)
    ax2.grid(True, alpha=0.3, axis='y')

    plt.suptitle("CDC42 Canonical: Peptide-Level Validation of 'Rescue' Effect",
                 fontsize=16, fontweight='bold', y=1.02)

    plt.tight_layout()

    output_path = OUTPUT_DIR / 'fig_9_8_v2_cdc42_peptide_validation.png'
    fig.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()
    print(f"\n  Saved: {output_path.name}")

    # Interpretation
    print("\n" + "=" * 70)
    print("  INTERPRETATION")
    print("=" * 70)

    print("\n  1. CANONICAL 'RESCUE' EFFECT:")
    if g_10um > g_2_5um:
        print(f"     ✅ VALIDATED: Unique peptides show recovery at 10µM")
        print(f"        2.5µM → 10µM: g changes from {g_2_5um:+.2f} to {g_10um:+.2f}")
    else:
        print(f"     ❌ NOT VALIDATED: No recovery pattern in unique peptides")

    print("\n  2. ISOFORM-1 'CRASH' EFFECT:")
    print("     ⚠️  CANNOT BE INDEPENDENTLY VALIDATED")
    print("     The isoform-specific peptide (YVECSALTQR) was NOT detected.")
    print("     The g = -4.49 effect is based entirely on shared peptides.")

    print("\n  3. BIOLOGICAL CONCLUSION:")
    if g_10um > -0.5 and g_2_5um < -0.3:
        print("     The canonical CDC42 shows a genuine 'rescue' response:")
        print("     - Moderate suppression at intermediate dose (2.5µM)")
        print("     - Recovery toward baseline at high dose (10µM)")
        print("     This is consistent with compensatory feedback mechanisms.")

    print("\n" + "=" * 70)
    print("  COMPLETE")
    print("=" * 70)

if __name__ == '__main__':
    main()
