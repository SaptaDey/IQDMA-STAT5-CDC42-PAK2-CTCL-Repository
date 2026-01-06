#!/usr/bin/env python3
"""
Figure 13: Multi-Omics Integration Circos
PXD035699 IQDMA-SeAx Proteomics Project

This creates the central multi-omics integration circos plot showing:
- Track 1: Pathway labels (outer)
- Track 2: Kinome inhibition % (bars)
- Track 3: Detection status (detected vs not)
- Track 4: Hedges' g effect size (bars)

Data Source: kinome_28kinase_union.tsv (28 detected kinases)
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pycirclize import Circos
import warnings
warnings.filterwarnings('ignore')

# Configuration
INPUT_FILE = '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration/data/processed/kinome_28kinase_union.tsv'
OUTPUT_DIR = '/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration/figures/'
DPI = 300

# Pathway color mapping (consistent with RULES_AND_DECISIONS.md)
PATHWAY_COLORS = {
    'JAK_STAT': '#E53935',      # Red
    'PAK': '#1E88E5',           # Blue
    'MAPK_ERK': '#43A047',      # Green
    'PI3K_AKT_mTOR': '#FB8C00', # Orange
    'RTK': '#8E24AA',           # Purple
    'PIM': '#00ACC1',           # Cyan
    'Cell_Cycle': '#FFB300',    # Amber
    'IKK_NFkB': '#6D4C41',      # Brown
    'PKC': '#EC407A',           # Pink
    'SRC_Family': '#7CB342',    # Light Green
    'Aurora': '#5E35B1',        # Deep Purple
    'Autophagy': '#00897B',     # Teal
    'Rho_GTPase': '#D81B60',    # Pink-Red
    'Other': '#9E9E9E'          # Gray
}

# Effect size colors
EFFECT_COLORS = {
    'Definitive': '#8B0000',   # Dark red
    'Strong': '#D62728',       # Red
    'Notable': '#FF7F0E',      # Orange
    'Small': '#1F77B4',        # Blue
    'Not_Detected': '#CCCCCC'  # Gray
}

def load_data():
    """Load the 28-kinase union dataset."""
    df = pd.read_csv(INPUT_FILE, sep='\t')
    print(f"Loaded {len(df)} total kinases")

    # All 97 kinases for the full circos plot
    return df

def create_multiomics_circos(df):
    """Create the multi-omics integration circos plot."""
    print("\nCreating Figure 13: Multi-Omics Integration Circos...")

    # Group by pathway, order by mean inhibition
    pathway_order = df.groupby('Kinome_Pathway')['Kinome_Inhibition_Pct'].mean().sort_values(ascending=False).index.tolist()

    # Create sectors by pathway (sized by number of kinases)
    pathway_counts = df.groupby('Kinome_Pathway').size().to_dict()
    sectors = {p: pathway_counts.get(p, 1) for p in pathway_order}

    print(f"Pathways: {list(sectors.keys())}")

    # Initialize Circos
    circos = Circos(sectors, space=4)

    for sector in circos.sectors:
        pathway = sector.name
        pathway_data = df[df['Kinome_Pathway'] == pathway].sort_values('Kinome_Inhibition_Pct', ascending=False)
        n_kinases = len(pathway_data)

        if n_kinases == 0:
            continue

        # Track 1: Pathway label (outer)
        track1 = sector.add_track((92, 100))
        track1.axis(fc=PATHWAY_COLORS.get(pathway, '#CCCCCC'), ec='white', lw=0.5)
        track1.text(pathway.replace('_', '\n'), r=96, fontsize=5, orientation='horizontal')

        # Calculate x positions (CRITICAL: use sector.start and sector.end)
        x_positions = np.linspace(sector.start + 0.3, sector.end - 0.3, n_kinases)

        # Track 2: Kinome inhibition heatmap
        track2 = sector.add_track((75, 90))
        track2.axis(fc='#f0f0f0', ec='none')

        heights2 = pathway_data['Kinome_Inhibition_Pct'].values / 100 * 15
        colors2 = []
        for inhib in pathway_data['Kinome_Inhibition_Pct'].values:
            if inhib >= 50:
                colors2.append('#d62728')  # Red - high inhibition
            elif inhib >= 30:
                colors2.append('#ff7f0e')  # Orange - medium inhibition
            else:
                colors2.append('#2ca02c')  # Green - low inhibition
        track2.bar(x_positions, heights2, width=0.5, color=colors2, ec='white', lw=0.1)

        # Track 3: Detection status
        track3 = sector.add_track((60, 73))
        track3.axis(fc='#f8f8f8', ec='none')

        heights3 = [12] * n_kinases
        colors3 = ['#3498db' if d != 'Not_Detected' else '#EEEEEE'
                   for d in pathway_data['Detection_Source'].values]
        track3.bar(x_positions, heights3, width=0.5, color=colors3, ec='white', lw=0.1)

        # Track 4: Hedges' g effect size
        track4 = sector.add_track((40, 58))
        track4.axis(fc='#f0f0f0', ec='none')

        heights4 = []
        colors4 = []
        for hedges_g in pathway_data['Hedges_g'].values:
            if pd.notna(hedges_g):
                if hedges_g < 0:
                    colors4.append('#d62728')  # Red - downregulation
                    # Scale to track height (max ~18)
                    heights4.append(min(abs(hedges_g) / 3 * 18, 18))
                else:
                    colors4.append('#2ca02c')  # Green - upregulation
                    heights4.append(min(hedges_g / 3 * 18, 18))
            else:
                heights4.append(0)
                colors4.append('#EEEEEE')
        track4.bar(x_positions, heights4, width=0.5, color=colors4, ec='white', lw=0.1)

    # Create figure
    fig = circos.plotfig()
    fig.suptitle("Multi-Omics Integration Circos\nKinome Inhibition | Detection | Hedges' g Effect Size",
                 fontsize=11, y=0.98)

    # Add legend
    import matplotlib.patches as mpatches
    legend_elements = [
        mpatches.Patch(facecolor='#d62728', label='High Inhib (≥50%)'),
        mpatches.Patch(facecolor='#ff7f0e', label='Med Inhib (30-50%)'),
        mpatches.Patch(facecolor='#2ca02c', label='Low Inhib (<30%)'),
        mpatches.Patch(facecolor='#3498db', label='Detected'),
        mpatches.Patch(facecolor='#EEEEEE', edgecolor='gray', label='Not Detected'),
    ]
    fig.legend(handles=legend_elements, loc='lower right', fontsize=7,
               framealpha=0.9, title='Tracks')

    # Save PNG only
    import os
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    output_path = f"{OUTPUT_DIR}figure_13_circos_multiomics.png"
    fig.savefig(output_path, dpi=DPI, bbox_inches='tight', facecolor='white')
    plt.close()

    print(f"Saved: {output_path}")
    return output_path

def main():
    """Main function."""
    print("=" * 70)
    print("FIGURE 13: MULTI-OMICS INTEGRATION CIRCOS")
    print("=" * 70)

    # Load data
    df = load_data()

    # Create figure
    output_path = create_multiomics_circos(df)

    print("\n" + "=" * 70)
    print("FIGURE 13 COMPLETE")
    print(f"Output: {output_path}")
    print("=" * 70)

    return output_path

if __name__ == '__main__':
    main()
