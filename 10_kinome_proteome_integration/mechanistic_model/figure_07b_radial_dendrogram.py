#!/usr/bin/env python3
"""
Figure 07b: Radial Butterfly Chart - Kinome vs Proteomics
PXD035699 IQDMA-SeAx Proteomics Project

Design (TRUE BUTTERFLY using matplotlib polar projection):
- CENTER ring: Kinase names at baseline radius
- OUTER bars: Kinome Inhibition % - POSITIVE heights from baseline (pathway colors)
- INNER bars: Proteomics Hedges' g - NEGATIVE heights from baseline (effect colors)

Key technique: matplotlib ax.bar() with bottom=baseline_radius
- Positive height = outward (toward edge)
- Negative height = inward (toward center)

Data Sources: kinome_28kinase_union.tsv (97 kinases with inhibition + Hedges' g)
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# PATHS
# =============================================================================
BASE_DIR = Path('/mnt/storage_4t/pxdo35699_SPS_deep_2025')
INTEGRATION_DIR = BASE_DIR / 'Kinome_Proteomics_Integration'
DATA_DIR = INTEGRATION_DIR / 'data'
OUTPUT_DIR = INTEGRATION_DIR / 'figures'

# Data files
UNION_28_FILE = DATA_DIR / 'processed' / 'kinome_28kinase_union.tsv'

# =============================================================================
# CONSTANTS
# =============================================================================

# Pathway color palette (13 pathways) - UNIFIED across all figures
PATHWAY_COLORS = {
    'JAK_STAT': '#E63946',      # Vibrant red
    'PAK': '#2A9D8F',           # Teal
    'MAPK_ERK': '#E9C46A',      # Gold/amber
    'RTK': '#457B9D',           # Steel blue
    'PI3K_AKT_mTOR': '#9B59B6', # Purple
    'Cell_Cycle': '#F4A261',    # Sandy orange
    'Aurora': '#F77F00',        # Bright orange
    'PKC': '#81B29A',           # Sage green
    'SRC_Family': '#264653',    # Dark slate
    'IKK_NFkB': '#D62828',      # Deep red
    'PIM': '#90BE6D',           # Light green
    'Rho_GTPase': '#577590',    # Blue gray
    'Autophagy': '#6D6875',     # Mauve
}

# Effect size colors for proteomics bars
EFFECT_COLORS = {
    'Definitive': '#1a1a2e',    # Very dark blue (|g| >= 3.0)
    'Strong': '#16213e',        # Dark navy (|g| >= 1.5)
    'Notable': '#0f3460',       # Navy (|g| >= 0.8)
    'Small': '#e94560',         # Coral/pink (|g| < 0.8)
}

# Priority kinases
PRIORITY_KINASES = ['STAT3', 'STAT5A', 'STAT5B', 'PAK1', 'PAK2', 'PAK4', 'CDC42', 'RAC1']

DPI = 300


def get_effect_color(hedges_g):
    """Get color based on Hedges' g magnitude."""
    if pd.isna(hedges_g):
        return '#cccccc'
    abs_g = abs(hedges_g)
    if abs_g >= 3.0:
        return EFFECT_COLORS['Definitive']
    elif abs_g >= 1.5:
        return EFFECT_COLORS['Strong']
    elif abs_g >= 0.8:
        return EFFECT_COLORS['Notable']
    else:
        return EFFECT_COLORS['Small']


def create_figure_07b_butterfly():
    """
    Create TRUE Butterfly Chart using matplotlib polar projection.

    Key technique:
    - baseline_radius = where kinase labels sit
    - Kinome bars: positive height from baseline (outward)
    - Proteomics bars: negative height from baseline (inward)
    """
    print("\n[07b] Creating Radial Butterfly Chart (matplotlib polar)...")

    # Load data
    df = pd.read_csv(UNION_28_FILE, sep='\t')
    print(f"  Loaded {len(df)} kinases")

    # Sort by pathway and inhibition
    pathway_order = df.groupby('Kinome_Pathway')['Kinome_Inhibition_Pct'].mean().sort_values(ascending=False).index.tolist()

    # Create ordered dataframe
    df_ordered = pd.DataFrame()
    for pathway in pathway_order:
        pathway_df = df[df['Kinome_Pathway'] == pathway].sort_values('Kinome_Inhibition_Pct', ascending=False)
        df_ordered = pd.concat([df_ordered, pathway_df])
    df_ordered = df_ordered.reset_index(drop=True)

    n_kinases = len(df_ordered)
    print(f"  Ordered {n_kinases} kinases by pathway")

    # Calculate angles for each kinase
    angles = np.linspace(0, 2 * np.pi, n_kinases, endpoint=False)
    width = (2 * np.pi / n_kinases) * 0.85

    # Define radial structure
    baseline_radius = 5.0  # Where kinase names sit
    name_buffer = 0.5  # Buffer space around kinase names
    max_kinome_height = 3.0  # Maximum outward extent
    max_proteomics_height = 3.0  # Maximum inward extent

    # Scale data
    # Kinome: 0-80% maps to 0-3 units (positive = outward)
    kinome_heights = (df_ordered['Kinome_Inhibition_Pct'].clip(upper=80) / 80) * max_kinome_height

    # Proteomics: |g| 0-4 maps to 0-3 units (NEGATIVE = inward)
    proteomics_heights = df_ordered['Hedges_g'].abs().fillna(0).clip(upper=4) / 4 * max_proteomics_height
    proteomics_heights = -proteomics_heights  # NEGATIVE for inward direction

    # Get colors
    kinome_colors = [PATHWAY_COLORS.get(p, '#808080') for p in df_ordered['Kinome_Pathway']]
    proteomics_colors = [get_effect_color(g) for g in df_ordered['Hedges_g']]

    # Create figure with polar projection - ORIGINAL SIZE
    fig, ax = plt.subplots(figsize=(16, 16), subplot_kw={'projection': 'polar'})

    # =========================================================================
    # RING 1: OUTER PATHWAY COLOR RING (outermost) - wider for labels
    # =========================================================================
    outer_ring_inner = baseline_radius + name_buffer + max_kinome_height + 0.2
    outer_ring_outer = baseline_radius + name_buffer + max_kinome_height + 1.8

    idx = 0
    for pathway in pathway_order:
        pathway_kinases = df_ordered[df_ordered['Kinome_Pathway'] == pathway]
        n_in_pathway = len(pathway_kinases)
        if n_in_pathway == 0:
            continue

        # Calculate sector angles
        sector_start = angles[idx] - width/2
        sector_end = angles[idx + n_in_pathway - 1] + width/2
        sector_width = sector_end - sector_start

        # Draw pathway sector arc
        ax.bar([(sector_start + sector_end) / 2], [outer_ring_outer - outer_ring_inner],
               width=sector_width, bottom=outer_ring_inner,
               color=PATHWAY_COLORS.get(pathway, '#808080'),
               edgecolor='black', linewidth=1, alpha=1.0, zorder=1)

        idx += n_in_pathway

    # =========================================================================
    # RING 2: KINOME BAR BACKGROUND (light gray) - starts ABOVE name buffer
    # =========================================================================
    kinome_ring_inner = baseline_radius + name_buffer
    kinome_ring_outer = baseline_radius + name_buffer + max_kinome_height + 0.2
    theta_full = np.linspace(0, 2*np.pi, 100)
    ax.fill_between(theta_full, kinome_ring_inner, kinome_ring_outer,
                    color='#f5f5f5', alpha=0.8, zorder=0)

    # =========================================================================
    # RING 3: KINASE NAME RING (white middle ring with buffer on both sides)
    # =========================================================================
    name_ring_inner = baseline_radius - name_buffer
    name_ring_outer = baseline_radius + name_buffer
    ax.fill_between(theta_full, name_ring_inner, name_ring_outer,
                    color='white', alpha=1.0, zorder=1)
    # Ring borders
    ax.plot(theta_full, [name_ring_inner] * len(theta_full), color='gray', linewidth=1, zorder=2)
    ax.plot(theta_full, [name_ring_outer] * len(theta_full), color='gray', linewidth=1, zorder=2)

    # =========================================================================
    # RING 4: PROTEOMICS BAR BACKGROUND (light gray inner) - ends BELOW name buffer
    # =========================================================================
    proteomics_ring_inner = baseline_radius - name_buffer - max_proteomics_height - 0.2
    proteomics_ring_outer = baseline_radius - name_buffer
    ax.fill_between(theta_full, proteomics_ring_inner, proteomics_ring_outer,
                    color='#f0f0f0', alpha=0.8, zorder=0)

    # =========================================================================
    # DRAW BARS (with buffer from kinase names)
    # =========================================================================
    # Plot KINOME bars (OUTWARD - positive heights, starting ABOVE name ring)
    ax.bar(angles, kinome_heights, width=width, bottom=baseline_radius + name_buffer,
           color=kinome_colors, edgecolor='white', linewidth=0.3,
           alpha=0.9, zorder=3)

    # Plot PROTEOMICS bars (INWARD - negative heights, starting BELOW name ring)
    ax.bar(angles, proteomics_heights, width=width, bottom=baseline_radius - name_buffer,
           color=proteomics_colors, edgecolor='white', linewidth=0.3,
           alpha=0.9, zorder=3)

    # Note: Removed black baseline ring through kinase names - borders are on name_ring edges instead

    # =========================================================================
    # HIGHLIGHT PAK2 AND ROCK2 REGION (Main storyline kinases)
    # =========================================================================
    highlight_kinases = ['PAK2', 'ROCK2']
    for kinase in highlight_kinases:
        if kinase in df_ordered['Kinase'].values:
            idx_kinase = df_ordered[df_ordered['Kinase'] == kinase].index[0]
            kinase_angle = angles[idx_kinase]

            # Draw highlight wedge spanning from inner proteomics to outer kinome
            highlight_inner = proteomics_ring_inner - 0.1
            highlight_outer = outer_ring_outer + 0.1
            wedge_width = width * 1.8  # Slightly wider than the bar

            # Draw semi-transparent highlight arc
            ax.bar([kinase_angle], [highlight_outer - highlight_inner],
                   width=wedge_width, bottom=highlight_inner,
                   color='yellow', alpha=0.25, edgecolor='#FFD700',
                   linewidth=2, zorder=1)

            # Add a subtle glow effect with a second layer
            ax.bar([kinase_angle], [highlight_outer - highlight_inner],
                   width=wedge_width * 1.3, bottom=highlight_inner,
                   color='yellow', alpha=0.1, edgecolor='none',
                   linewidth=0, zorder=0)

    # =========================================================================
    # PATHWAY SECTOR BOUNDARIES AND LABELS
    # =========================================================================
    idx = 0
    for pathway in pathway_order:
        pathway_kinases = df_ordered[df_ordered['Kinome_Pathway'] == pathway]
        n_in_pathway = len(pathway_kinases)

        if n_in_pathway == 0:
            continue

        pathway_angles = angles[idx:idx + n_in_pathway]

        # Sector boundary line (through all rings)
        if idx > 0:
            ax.plot([angles[idx] - width/2, angles[idx] - width/2],
                    [proteomics_ring_inner, outer_ring_outer],
                    color='white', linewidth=2, alpha=1.0, zorder=4)

        # Pathway label INSIDE the colored ring - HORIZONTAL (no rotation)
        mid_angle = np.mean(pathway_angles)
        label_r = (outer_ring_inner + outer_ring_outer) / 2  # Center of colored ring

        # Wrap pathway names for better fit (replace _ with newline)
        pathway_label = pathway.replace('_', '\n')

        ax.text(mid_angle, label_r, pathway_label,
                ha='center', va='center', fontsize=12, fontweight='bold',
                rotation=0,  # HORIZONTAL - no rotation
                color='white', zorder=10)

        idx += n_in_pathway

    # =========================================================================
    # KINASE NAME LABELS (in middle white ring) - RADIAL
    # =========================================================================
    for i, (angle, row) in enumerate(zip(angles, df_ordered.itertuples())):
        kinase_name = row.Kinase
        fdr = row.FDR if hasattr(row, 'FDR') and pd.notna(row.FDR) else 1.0

        # Bold for significant or priority kinases
        weight = 'bold' if (fdr < 0.05 or kinase_name in PRIORITY_KINASES) else 'normal'
        text_color = 'black' if (fdr < 0.05 or kinase_name in PRIORITY_KINASES) else '#333333'

        # RADIAL: rotation = 90 - angle (text perpendicular to circle, pointing outward)
        # With theta_offset=π/2 and theta_direction=-1
        angle_deg = np.degrees(angle)

        # Right half: text points outward
        # Left half: flip 180° so text is readable (points inward but right-side up)
        if angle_deg <= 90 or angle_deg >= 270:
            rotation = 90 - angle_deg
        else:
            rotation = 270 - angle_deg

        # Place in the middle of the name ring
        ax.text(angle, baseline_radius, kinase_name,
                ha='center', va='center', fontsize=9, fontweight=weight,
                rotation=rotation,
                color=text_color, zorder=7)

    # Set limits - accommodate all rings and labels (with buffer)
    ax.set_ylim(baseline_radius - name_buffer - max_proteomics_height - 0.5,
                outer_ring_outer + 1.5)

    # Chart styling
    ax.set_theta_offset(np.pi / 2)  # Start at top (12 o'clock)
    ax.set_theta_direction(-1)       # Clockwise
    ax.set_frame_on(False)
    ax.xaxis.grid(False)
    ax.yaxis.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])

    # NO TITLE - will add in compilation

    # Save figure - NO MARGINS
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    output_file = OUTPUT_DIR / 'figure_07b_radial_dendrogram.png'
    fig.savefig(output_file, dpi=DPI, bbox_inches='tight', facecolor='white', pad_inches=0)
    plt.close(fig)
    print(f"  Saved: {output_file}")

    return str(output_file)


def main():
    """Main function."""
    print("=" * 70)
    print("FIGURE 07b: RADIAL BUTTERFLY CHART (MATPLOTLIB POLAR)")
    print("=" * 70)

    output_path = create_figure_07b_butterfly()

    print("\n" + "=" * 70)
    print("FIGURE 07b COMPLETE")
    print(f"Output: {output_path}")
    print("=" * 70)

    return output_path


if __name__ == '__main__':
    main()
