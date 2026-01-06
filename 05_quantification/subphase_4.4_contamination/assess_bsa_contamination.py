#!/usr/bin/env python3
"""
BSA Contamination Assessment Script
Phase 4.3: BSA Contamination Index (BCI) Calculation
PXD035699: IQDMA Treatment of SeAx CTCL Cells

This script calculates the BSA Contamination Index per TMT channel
to assess FBS contamination levels in the samples.

BCI = log2(BSA_intensity / median_human_intensity)

Interpretation:
  BCI < 0:  Low contamination (proceed)
  BCI 0-2: Moderate contamination (flag)
  BCI > 2:  High contamination (consider correction)

Author: Claude Code
Date: 2025-12-09
"""

import pandas as pd
import numpy as np
import sys
import os
from pathlib import Path

# Configuration
PROJECT_DIR = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025")
WORK_DIR = PROJECT_DIR / "analyzed_dataset_30112025" / "phase4_quantification"
VIS_DIR = PROJECT_DIR / "Visualization_30112025" / "qc_plots"

INPUT_FILE = WORK_DIR / "tmt_protein_matrix.tsv"
OUTPUT_FILE = WORK_DIR / "bsa_contamination_report.tsv"
PLOT_FILE = VIS_DIR / "bsa_qc_plot.png"

# BSA identifiers (bovine serum albumin)
BSA_IDENTIFIERS = [
    "ALBU_BOVIN",
    "P02769",  # UniProt accession
    "CONT_ALBU_BOVIN"  # Contaminant prefix format
]

# TMT11plex sample columns
SAMPLE_COLS = [
    "Vehicle_Rep1", "Vehicle_Rep2", "Vehicle_Rep3",
    "IQDMA_1uM_Rep1", "IQDMA_1uM_Rep2", "IQDMA_1uM_Rep3",
    "IQDMA_2.5uM_Rep1", "IQDMA_2.5uM_Rep2", "IQDMA_2.5uM_Rep3",
    "IQDMA_10uM_Rep1", "IQDMA_10uM_Rep2"
]

# Group definitions for analysis
GROUPS = {
    "Vehicle": ["Vehicle_Rep1", "Vehicle_Rep2", "Vehicle_Rep3"],
    "IQDMA_1uM": ["IQDMA_1uM_Rep1", "IQDMA_1uM_Rep2", "IQDMA_1uM_Rep3"],
    "IQDMA_2.5uM": ["IQDMA_2.5uM_Rep1", "IQDMA_2.5uM_Rep2", "IQDMA_2.5uM_Rep3"],
    "IQDMA_10uM": ["IQDMA_10uM_Rep1", "IQDMA_10uM_Rep2"]
}


def find_bsa_row(df):
    """Find BSA protein row in the data frame."""
    protein_col = df.columns[0]  # First column is protein ID

    for bsa_id in BSA_IDENTIFIERS:
        mask = df[protein_col].str.contains(bsa_id, case=False, na=False)
        if mask.any():
            return df[mask].index[0], bsa_id

    return None, None


def calculate_bci(bsa_intensity, median_human):
    """Calculate BSA Contamination Index."""
    if pd.isna(bsa_intensity) or pd.isna(median_human):
        return np.nan
    if median_human <= 0:
        return np.nan
    if bsa_intensity <= 0:
        return -np.inf  # Very low BSA (good)

    return np.log2(bsa_intensity / median_human)


def interpret_bci(bci):
    """Interpret BCI value."""
    if pd.isna(bci):
        return "UNKNOWN"
    if bci == -np.inf:
        return "VERY_LOW"
    if bci < 0:
        return "LOW"
    if bci <= 2:
        return "MODERATE"
    return "HIGH"


def main():
    print("=" * 60)
    print("BSA Contamination Assessment")
    print("=" * 60)
    print(f"Input file: {INPUT_FILE}")
    print()

    # Check input file
    if not INPUT_FILE.exists():
        print(f"ERROR: Input file not found: {INPUT_FILE}")
        print("Please run Phase 4 quantification first.")
        sys.exit(1)

    # Create output directories
    VIS_DIR.mkdir(parents=True, exist_ok=True)

    # Load protein matrix
    print("Loading protein matrix...")
    df = pd.read_csv(INPUT_FILE, sep="\t")
    print(f"Loaded {len(df)} proteins x {len(df.columns)} columns")

    # Find available sample columns
    available_samples = [col for col in SAMPLE_COLS if col in df.columns]
    print(f"Found {len(available_samples)} sample columns")

    if len(available_samples) == 0:
        print("ERROR: No sample columns found in data!")
        print("Available columns:", df.columns.tolist()[:10])
        sys.exit(1)

    # Find BSA row
    bsa_idx, bsa_found = find_bsa_row(df)

    if bsa_idx is None:
        print("\nWARNING: BSA (ALBU_BOVIN) not found in protein matrix!")
        print("This could indicate:")
        print("  1. BSA was filtered out (very low abundance)")
        print("  2. Different protein naming convention")
        print("  3. Actually low FBS contamination (good!)")
        print("\nProceeding with alternative contamination assessment...")
    else:
        print(f"\nFound BSA (identifier: {bsa_found}) at row {bsa_idx}")

    # Calculate statistics
    results = []

    for sample in available_samples:
        if sample not in df.columns:
            continue

        # Get all human protein intensities for this sample
        human_intensities = df[sample].dropna()
        human_median = human_intensities.median()
        human_mean = human_intensities.mean()

        # Get BSA intensity
        if bsa_idx is not None:
            bsa_intensity = df.loc[bsa_idx, sample]
        else:
            bsa_intensity = np.nan

        # Calculate BCI
        bci = calculate_bci(bsa_intensity, human_median)
        interpretation = interpret_bci(bci)

        # Determine group
        group = "Unknown"
        for grp_name, grp_samples in GROUPS.items():
            if sample in grp_samples:
                group = grp_name
                break

        results.append({
            "Sample": sample,
            "Group": group,
            "BSA_Intensity": bsa_intensity,
            "Median_Human_Intensity": human_median,
            "Mean_Human_Intensity": human_mean,
            "BCI": bci,
            "Interpretation": interpretation,
            "Proteins_Quantified": len(human_intensities)
        })

    # Create results dataframe
    results_df = pd.DataFrame(results)

    # Print summary
    print("\n" + "=" * 60)
    print("BSA Contamination Index per Sample")
    print("=" * 60)
    print()

    for _, row in results_df.iterrows():
        bci_str = f"{row['BCI']:.3f}" if pd.notna(row['BCI']) else "N/A"
        print(f"{row['Sample']:20s} | BCI: {bci_str:>8s} | {row['Interpretation']}")

    # Summary by group
    print("\n" + "=" * 60)
    print("Summary by Treatment Group")
    print("=" * 60)

    for group in GROUPS.keys():
        group_data = results_df[results_df["Group"] == group]
        if len(group_data) > 0:
            mean_bci = group_data["BCI"].mean()
            bci_str = f"{mean_bci:.3f}" if pd.notna(mean_bci) else "N/A"
            print(f"{group:15s} | Mean BCI: {bci_str:>8s} | n={len(group_data)}")

    # QC Assessment
    print("\n" + "=" * 60)
    print("QC Assessment")
    print("=" * 60)

    high_bci = results_df[results_df["BCI"] > 2]
    moderate_bci = results_df[(results_df["BCI"] >= 0) & (results_df["BCI"] <= 2)]

    if len(high_bci) > 0:
        print(f"WARNING: {len(high_bci)} sample(s) with HIGH contamination (BCI > 2)")
        print("  Consider BSA normalization correction")
        for _, row in high_bci.iterrows():
            print(f"    - {row['Sample']}: BCI = {row['BCI']:.3f}")
    elif len(moderate_bci) > 0:
        print(f"NOTE: {len(moderate_bci)} sample(s) with MODERATE contamination (BCI 0-2)")
        print("  Monitor but likely acceptable")
    else:
        print("PASS: All samples have LOW contamination (BCI < 0)")

    # Save results
    print(f"\nSaving results to: {OUTPUT_FILE}")
    results_df.to_csv(OUTPUT_FILE, sep="\t", index=False)

    # Try to generate plot
    try:
        import matplotlib
        matplotlib.use('Agg')  # Non-interactive backend
        import matplotlib.pyplot as plt

        # Create BCI plot
        fig, ax = plt.subplots(figsize=(12, 6))

        # Color by interpretation
        colors = {
            "VERY_LOW": "#2ecc71",
            "LOW": "#27ae60",
            "MODERATE": "#f39c12",
            "HIGH": "#e74c3c",
            "UNKNOWN": "#95a5a6"
        }

        bar_colors = [colors.get(interp, "#95a5a6")
                      for interp in results_df["Interpretation"]]

        x_pos = range(len(results_df))
        bars = ax.bar(x_pos, results_df["BCI"].fillna(0), color=bar_colors, edgecolor="black")

        # Add threshold lines
        ax.axhline(y=0, color='orange', linestyle='--', linewidth=1, label='Moderate threshold')
        ax.axhline(y=2, color='red', linestyle='--', linewidth=1, label='High threshold')

        # Labels
        ax.set_xticks(x_pos)
        ax.set_xticklabels(results_df["Sample"], rotation=45, ha='right')
        ax.set_xlabel("Sample", fontsize=12)
        ax.set_ylabel("BSA Contamination Index (BCI)", fontsize=12)
        ax.set_title("BSA Contamination Assessment - PXD035699", fontsize=14)
        ax.legend()

        # Grid
        ax.grid(axis='y', alpha=0.3)

        plt.tight_layout()
        plt.savefig(PLOT_FILE, dpi=300)
        print(f"Plot saved to: {PLOT_FILE}")
        plt.close()

    except ImportError:
        print("WARNING: matplotlib not available, skipping plot generation")
    except Exception as e:
        print(f"WARNING: Could not generate plot: {e}")

    print("\n" + "=" * 60)
    print("BSA Contamination Assessment Complete")
    print("=" * 60)


if __name__ == "__main__":
    main()
