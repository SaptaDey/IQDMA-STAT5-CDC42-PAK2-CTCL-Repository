#!/usr/bin/env python3
"""
Figure 01: Pathway-Kinase Circos Plot
PXD035699 IQDMA-SeAx Proteomics Project

Extracted from: generate_all_visualizations.py (lines 118-182)
Data Source: kinome_screen_data.tsv (% Inhibition only)
Data Status: CORRECT (uses only kinome data, no proteomics)
Biological Question: Which pathways have kinases most inhibited by IQDMA?
Reference: advanced_visualizations/static/01_pathway_circos.png
"""

import os
import warnings
warnings.filterwarnings('ignore')

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pycirclize import Circos

# Configuration
BASE_DIR = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration"
INPUT_FILE = f"{BASE_DIR}/data/raw/kinome_screen_data.tsv"
OUTPUT_DIR = f"{BASE_DIR}/figures"
DPI = 300

# Pathway colors (from original script)
PATHWAY_COLORS = {
    'JAK_STAT': '#E41A1C',
    'PAK': '#377EB8',
    'MAPK_ERK': '#4DAF4A',
    'RTK': '#984EA3',
    'PI3K_AKT_mTOR': '#FF7F00',
    'Cell_Cycle': '#FFFF33',
    'Aurora': '#A65628',
    'PKC': '#F781BF',
    'IKK_NFkB': '#999999',
    'PIM': '#66C2A5',
    'SRC_Family': '#FC8D62',
    'Rho_GTPase': '#8DA0CB',
    'Autophagy': '#E78AC3'
}


def create_pathway_circos():
    """
    Figure 1: Pathway-Kinase Circos Plot
    Sectors: 12 pathways, Track: kinases colored by inhibition %

    EXTRACTED FROM generate_all_visualizations.py lines 118-182
    """
    print("\nCreating Figure 1: Pathway Circos Plot...")

    # Load kinome data
    kinome = pd.read_csv(INPUT_FILE, sep='\t')
    print(f"  Loaded {len(kinome)} kinases from {INPUT_FILE}")

    # Calculate pathway sizes (number of kinases)
    pathway_counts = kinome.groupby('Pathway').size().to_dict()

    # Sort pathways by total inhibition for better visual
    pathway_order = kinome.groupby('Pathway')['Inhibition_Percent'].mean().sort_values(ascending=False).index.tolist()

    # Create sectors dictionary
    sectors = {p: pathway_counts.get(p, 1) for p in pathway_order}

    # Initialize Circos
    circos = Circos(sectors, space=3)

    for sector in circos.sectors:
        pathway = sector.name
        pathway_kinases = kinome[kinome['Pathway'] == pathway].sort_values('Inhibition_Percent', ascending=False)

        # Track 1: Pathway labels (outer)
        track1 = sector.add_track((88, 100))
        track1.axis(fc=PATHWAY_COLORS.get(pathway, '#CCCCCC'), ec='white', lw=0.5)

        # Track 2: Kinase inhibition bars (middle)
        track2 = sector.add_track((58, 85))
        track2.axis(fc='#f0f0f0', ec='gray', lw=0.3)

        # Track 3: Kinase labels - pushed outward for larger circumference
        track3 = sector.add_track((38, 56))
        track3.axis(fc='none')  # Transparent background for labels

        # Add bars for each kinase using bar method
        n_kinases = len(pathway_kinases)
        if n_kinases > 0:
            x_positions = np.linspace(sector.start + 0.5, sector.end - 0.5, n_kinases)
            heights = pathway_kinases['Inhibition_Percent'].values / 100 * 27
            colors = []
            for inhib in pathway_kinases['Inhibition_Percent'].values:
                if inhib >= 50:
                    colors.append('#d62728')
                elif inhib >= 30:
                    colors.append('#ff7f0e')
                else:
                    colors.append('#2ca02c')
            track2.bar(x_positions, heights, width=0.6, color=colors, ec='white', lw=0.2)

            # Add kinase names - 6pt bold, closer to bars
            kinase_names = pathway_kinases['Kinase'].values
            for i, (x_pos, kinase_name) in enumerate(zip(x_positions, kinase_names)):
                track3.text(kinase_name, x=x_pos, r=47, fontsize=6,
                           orientation='vertical', ha='center', va='center',
                           color='#333333', fontweight='bold')

        # Add pathway name (centered)
        track1.text(sector.name.replace('_', '\n'), r=94, fontsize=9,
                   orientation='horizontal', ha='center', fontweight='bold')

    # Add title and legend
    fig = circos.plotfig()
    fig.suptitle('Kinome Profiling: Pathway-Kinase Inhibition Map\nIQDMA Treatment of SeAx CTCL Cells',
                 fontsize=14, fontweight='bold', y=0.98)

    # Save
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    output_path = f"{OUTPUT_DIR}/figure_01_pathway_circos.png"
    fig.savefig(output_path, dpi=DPI, bbox_inches='tight', facecolor='white')
    plt.close()

    print(f"  Saved: {output_path}")
    return output_path


def main():
    """Main function."""
    print("=" * 70)
    print("FIGURE 01: PATHWAY-KINASE CIRCOS PLOT")
    print("=" * 70)

    output_path = create_pathway_circos()

    print("\n" + "=" * 70)
    print("FIGURE 01 COMPLETE")
    print(f"Output: {output_path}")
    print("=" * 70)

    return output_path


if __name__ == '__main__':
    main()
