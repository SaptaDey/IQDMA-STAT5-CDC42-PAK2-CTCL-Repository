#!/usr/bin/env python3
"""
Figure 02: Kinase-Substrate Chord Diagram
PXD035699 IQDMA-SeAx Proteomics Project

Extracted from: generate_all_visualizations.py (lines 993-1055)
Data Source: OmniPath database + kinome screen data
Data Status: CORRECT (external API data, no proteomics FDR dependency)
Biological Question: What are the substrate relationships of top inhibited kinases?
Reference: advanced_visualizations/static/02_kinase_substrate_chord.png

SCIENTIFIC CORRECTION:
- Original selected kinases by "most significant substrates" (proteomics-based)
- Corrected to select kinases by KINOME INHIBITION % (answers the biological question)
"""

import os
import warnings
warnings.filterwarnings('ignore')

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pycirclize import Circos
from pycirclize.parser import Matrix

# Configuration
BASE_DIR = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration"
KINOME_FILE = f"{BASE_DIR}/data/raw/kinome_screen_data.tsv"
SUBSTRATES_FILE = f"{BASE_DIR}/analysis/03_substrate_enrichment/kinase_substrate_counts.tsv"
OUTPUT_DIR = f"{BASE_DIR}/figures"
DPI = 300


def create_kinase_chord_diagram():
    """
    Figure 2: Kinase-Substrate Chord Diagram
    Top kinases (by INHIBITION %) and their substrate connections

    EXTRACTED FROM generate_all_visualizations.py lines 993-1055
    WITH CORRECTION: Select kinases by inhibition %, not proteomics significance
    """
    print("\nCreating Figure 2: Kinase-Substrate Chord Diagram...")

    # Load data
    kinome = pd.read_csv(KINOME_FILE, sep='\t')
    substrates = pd.read_csv(SUBSTRATES_FILE, sep='\t')

    print(f"  Loaded {len(kinome)} kinases from kinome screen")
    print(f"  Loaded {len(substrates)} kinase-substrate pairs")

    # CORRECTED: Get top 8 kinases by KINOME INHIBITION (not proteomics significance)
    # This answers the biological question: "substrate relationships of TOP INHIBITED kinases"
    top_kinases = kinome.nlargest(8, 'Inhibition_Percent')['Kinase'].tolist()
    print(f"  Top 8 kinases by inhibition: {top_kinases}")

    # Filter substrate data to top kinases with significant effects
    chord_data = substrates[
        (substrates['Kinase'].isin(top_kinases)) &
        (substrates['Significant'] == True)
    ].copy()

    print(f"  Significant K-S pairs for top kinases: {len(chord_data)}")

    if len(chord_data) == 0:
        print("  WARNING: No significant substrate data for chord diagram")
        print("  Falling back to all substrates (regardless of significance)")
        chord_data = substrates[substrates['Kinase'].isin(top_kinases)].copy()
        if len(chord_data) == 0:
            print("  ERROR: No substrate data at all for top kinases")
            return None

    # Aggregate by kinase-substrate pairs
    chord_agg = chord_data.groupby(['Kinase', 'Substrate']).agg({
        'logFC': 'first'
    }).reset_index()

    # Create from-to table for chord diagram
    fromto_table = pd.DataFrame({
        'from': chord_agg['Kinase'],
        'to': chord_agg['Substrate'],
        'value': np.abs(chord_agg['logFC'])
    })

    # Limit to top substrates per kinase for clarity
    fromto_filtered = fromto_table.groupby('from').apply(
        lambda x: x.nlargest(5, 'value') if len(x) > 5 else x
    ).reset_index(drop=True)

    print(f"  Final K-S pairs for chord: {len(fromto_filtered)}")

    if len(fromto_filtered) < 2:
        print("  ERROR: Not enough data for chord diagram")
        return None

    # Parse to matrix
    matrix = Matrix.parse_fromto_table(fromto_filtered)

    # Create Circos chord diagram
    circos = Circos.initialize_from_matrix(
        matrix,
        space=3,
        cmap="tab20",
        ticks_interval=1,
        label_kws=dict(size=12, r=108, fontweight='bold'),  # Increased font size from 8 to 12
        link_kws=dict(direction=1, ec="grey", lw=0.3),
    )

    fig = circos.plotfig(figsize=(10, 10))  # Explicit figure size
    fig.suptitle('Kinase-Substrate Chord Diagram',
                 fontsize=14, fontweight='bold', y=1.02)

    # Reduce margins
    fig.subplots_adjust(left=0.02, right=0.98, top=0.92, bottom=0.02)

    # Save
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    output_path = f"{OUTPUT_DIR}/figure_02_kinase_substrate_chord.png"
    fig.savefig(output_path, dpi=DPI, bbox_inches='tight', facecolor='white', pad_inches=0.1)
    plt.close()

    print(f"  Saved: {output_path}")
    return output_path


def main():
    """Main function."""
    print("=" * 70)
    print("FIGURE 02: KINASE-SUBSTRATE CHORD DIAGRAM")
    print("=" * 70)

    output_path = create_kinase_chord_diagram()

    print("\n" + "=" * 70)
    print("FIGURE 02 COMPLETE")
    if output_path:
        print(f"Output: {output_path}")
    else:
        print("WARNING: Figure could not be generated")
    print("=" * 70)

    return output_path


if __name__ == '__main__':
    main()
