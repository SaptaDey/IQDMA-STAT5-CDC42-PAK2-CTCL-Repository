#!/usr/bin/env python3
"""
Figure 8.7: Integrated Multi-Track Circos Plot
===============================================
Publication-quality circular visualization integrating:
- Kinome inhibition data
- Proteomics effect sizes (Hedges' g)
- Substrate enrichment
- KEA3 predictions
- Pathway membership

Uses pyCirclize for modern circular visualization.

Author: Claude Code
Date: 2025-12-30
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# Try to import pyCirclize, fall back to matplotlib-based approach if not available
try:
    from pycirclize import Circos
    from pycirclize.parser import Matrix
    HAS_PYCIRCLIZE = True
except ImportError:
    HAS_PYCIRCLIZE = False
    print("pyCirclize not installed, using matplotlib fallback")

# Paths
BASE_DIR = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration")
CONCORDANCE_FILE = BASE_DIR / "analysis/02_concordance_stats/concordance_28kinases.tsv"
ENRICHMENT_FILE = BASE_DIR / "analysis/03_substrate_enrichment/substrate_enrichment_28kinases.tsv"
KEA3_FILE = BASE_DIR / "analysis/04_kea3_inference/kea3_kinome_comparison.tsv"
OUTPUT_DIR = BASE_DIR / "figures/section8_comprehensive"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# Colors
PATHWAY_COLORS = {
    'PAK': '#E07A5F',
    'MAPK_ERK': '#3D85C6',
    'Cell_Cycle': '#F2CC8F',
    'RTK': '#81B29A',
    'PI3K_AKT_mTOR': '#9B59B6',
    'JAK_STAT': '#E74C3C',
    'Aurora': '#F39C12',
    'SRC_Family': '#1ABC9C',
    'Rho_GTPase': '#34495E'
}


def load_all_data():
    """Load and merge all data sources."""
    concordance_df = pd.read_csv(CONCORDANCE_FILE, sep='\t')
    enrichment_df = pd.read_csv(ENRICHMENT_FILE, sep='\t')
    kea3_df = pd.read_csv(KEA3_FILE, sep='\t')

    # Merge data
    merged = concordance_df.merge(
        enrichment_df[['Kinase', 'Detected_Substrates', 'Total_Substrates',
                       'Sig_Substrates', 'Median_Hedges_g']],
        on='Kinase', how='left'
    )
    merged = merged.merge(
        kea3_df[['Kinase', 'KEA3_Best_Rank', 'KEA3_Libraries']],
        on='Kinase', how='left'
    )

    print(f"Loaded {len(merged)} kinases with integrated data")
    return merged


def create_circos_matplotlib(df):
    """Create Circos-style plot using matplotlib (fallback)."""

    # Sort by pathway for grouping
    df = df.sort_values(['Kinome_Pathway', 'Kinome_Inhibition_Pct'], ascending=[True, False])

    n_kinases = len(df)

    fig, ax = plt.subplots(figsize=(16, 16), subplot_kw={'projection': 'polar'})

    # Calculate angles for each kinase
    theta = np.linspace(0, 2 * np.pi, n_kinases, endpoint=False)
    width = 2 * np.pi / n_kinases * 0.8

    # Radii for different tracks
    r_inner = 0.4
    r_kinome = 0.55
    r_proteomics = 0.70
    r_substrates = 0.85
    r_outer = 1.0

    # Track 1: Kinome inhibition (inner)
    kinome_vals = df['Kinome_Inhibition_Pct'].fillna(0).values / 100 * (r_kinome - r_inner) + r_inner
    colors = [PATHWAY_COLORS.get(pw, '#888888') for pw in df['Kinome_Pathway']]

    bars1 = ax.bar(theta, kinome_vals - r_inner, width=width, bottom=r_inner,
                   color=colors, alpha=0.8, edgecolor='white', linewidth=0.5)

    # Track 2: Proteomics effect (Hedges' g) - middle
    # Normalize Hedges' g to 0-1 scale
    hedges_g = df['Hedges_g'].fillna(0).values
    hedges_norm = (hedges_g - hedges_g.min()) / (hedges_g.max() - hedges_g.min() + 1e-10)
    proteomics_vals = hedges_norm * (r_proteomics - r_kinome) * 0.8

    # Color by direction (red = up, blue = down)
    prot_colors = ['#E74C3C' if g > 0 else '#3498DB' for g in hedges_g]

    ax.bar(theta, proteomics_vals, width=width, bottom=r_kinome + 0.02,
           color=prot_colors, alpha=0.7, edgecolor='white', linewidth=0.3)

    # Track 3: Substrate count - outer
    substrates = df['Detected_Substrates'].fillna(0).values
    substrates_norm = substrates / (substrates.max() + 1e-10) * (r_substrates - r_proteomics) * 0.8

    ax.bar(theta, substrates_norm, width=width, bottom=r_proteomics + 0.02,
           color='#2ECC71', alpha=0.6, edgecolor='white', linewidth=0.3)

    # Track 4: KEA3 rank (outer markers)
    kea3_ranks = df['KEA3_Best_Rank'].fillna(100).values
    kea3_detected = kea3_ranks < 50  # Top 50 = detected

    # Plot markers for KEA3 detected kinases
    for i, (t, detected) in enumerate(zip(theta, kea3_detected)):
        if detected:
            ax.scatter(t, r_outer - 0.05, s=80, c='gold', marker='*',
                      edgecolors='black', linewidths=0.5, zorder=10)

    # Kinase labels
    for i, (t, kinase) in enumerate(zip(theta, df['Kinase'])):
        angle = np.degrees(t)
        if angle > 90 and angle < 270:
            angle += 180
            ha = 'right'
        else:
            ha = 'left'
        ax.text(t, r_outer + 0.02, kinase, rotation=angle - 90, ha=ha, va='center',
               fontsize=8, fontweight='bold')

    # Add circular ring outlines for each track (proper polar coordinates)
    circle_theta = np.linspace(0, 2 * np.pi, 200)

    # Inner ring outline
    ax.plot(circle_theta, [r_inner] * len(circle_theta), color='#333333', linewidth=1.5, alpha=0.8)

    # Track boundary outlines
    ax.plot(circle_theta, [r_kinome] * len(circle_theta), color='#333333', linewidth=1.2, alpha=0.7)
    ax.plot(circle_theta, [r_proteomics] * len(circle_theta), color='#333333', linewidth=1.2, alpha=0.7)
    ax.plot(circle_theta, [r_substrates] * len(circle_theta), color='#333333', linewidth=1.2, alpha=0.7)

    # Outer ring outline
    ax.plot(circle_theta, [r_outer - 0.08] * len(circle_theta), color='#333333', linewidth=1.5, alpha=0.8)

    ax.set_ylim(0, r_outer + 0.15)
    ax.axis('off')

    # Add track labels with legend
    ax.text(0.5, 0.5, 'KINOME\nINHIBITION', ha='center', va='center',
            transform=ax.transAxes, fontsize=10, fontweight='bold', alpha=0.5)

    # Add legend
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    # Pathway legend
    pathway_handles = [Patch(facecolor=color, label=pw, edgecolor='black')
                       for pw, color in PATHWAY_COLORS.items()
                       if pw in df['Kinome_Pathway'].values]

    # Track legend
    track_handles = [
        Patch(facecolor='gray', alpha=0.8, label='Kinome Inhibition (%)'),
        Patch(facecolor='#3498DB', alpha=0.7, label='Proteomics ↓ (Hedges\' g)'),
        Patch(facecolor='#E74C3C', alpha=0.7, label='Proteomics ↑ (Hedges\' g)'),
        Patch(facecolor='#2ECC71', alpha=0.6, label='Substrate Count'),
        Line2D([0], [0], marker='*', color='gold', linestyle='',
               markersize=12, label='KEA3 Top 50')
    ]

    # Create legend outside plot
    leg1 = fig.legend(handles=pathway_handles, loc='upper left',
                      title='Kinase Pathway', fontsize=8, title_fontsize=9,
                      bbox_to_anchor=(0.02, 0.98))
    fig.legend(handles=track_handles, loc='upper right',
               title='Data Tracks', fontsize=8, title_fontsize=9,
               bbox_to_anchor=(0.98, 0.98))

    fig.suptitle('Integrated Kinome-Proteomics Circos Plot\n'
                 '(28-Kinase Union: QRILC + Deconvolved)',
                 fontsize=14, fontweight='bold', y=0.98)

    return fig


def create_circos_pycirclize(df):
    """Create Circos plot using pyCirclize (preferred)."""

    # Group kinases by pathway
    pathways = df['Kinome_Pathway'].unique()

    # Create sectors for each pathway
    sectors = {}
    for pw in pathways:
        pw_kinases = df[df['Kinome_Pathway'] == pw]['Kinase'].tolist()
        sectors[pw] = len(pw_kinases)

    # Initialize Circos
    circos = Circos(sectors, space=3)

    for sector in circos.sectors:
        pw = sector.name
        pw_df = df[df['Kinome_Pathway'] == pw].copy()

        # Track 1: Kinome inhibition
        track1 = sector.add_track((70, 80))
        track1.axis(fc=PATHWAY_COLORS.get(pw, '#888888'), alpha=0.3)

        inhibition_vals = pw_df['Kinome_Inhibition_Pct'].fillna(0).values
        x = np.arange(len(inhibition_vals)) + 0.5
        track1.bar(x, inhibition_vals, width=0.8, color=PATHWAY_COLORS.get(pw, '#888888'))

        # Track 2: Hedges' g
        track2 = sector.add_track((55, 65))
        track2.axis(fc='lightgray', alpha=0.2)

        hedges_vals = pw_df['Hedges_g'].fillna(0).values
        colors = ['#E74C3C' if g > 0 else '#3498DB' for g in hedges_vals]
        track2.bar(x, np.abs(hedges_vals), width=0.8, color=colors)

        # Track 3: Substrate count
        track3 = sector.add_track((40, 50))
        track3.axis(fc='#2ECC71', alpha=0.1)

        substrate_vals = pw_df['Detected_Substrates'].fillna(0).values
        track3.bar(x, substrate_vals, width=0.8, color='#2ECC71', alpha=0.7)

        # Kinase labels
        track_outer = sector.add_track((85, 100))
        track_outer.axis(fc='none')

        for i, kinase in enumerate(pw_df['Kinase']):
            track_outer.text(i + 0.5, kinase, orientation='vertical', size=7)

    fig = circos.plotfig()
    fig.suptitle('Integrated Kinome-Proteomics Circos Plot\n'
                 '(28-Kinase Union)', fontsize=12, fontweight='bold')

    return fig


def create_chord_diagram(df):
    """Create pathway-level chord diagram showing cross-pathway relationships."""

    # Create pathway-pathway interaction matrix based on shared properties
    pathways = df['Kinome_Pathway'].unique()
    n_pathways = len(pathways)

    # Build interaction matrix
    matrix = np.zeros((n_pathways, n_pathways))

    for i, pw1 in enumerate(pathways):
        for j, pw2 in enumerate(pathways):
            if i != j:
                # Score based on similar effect sizes
                pw1_df = df[df['Kinome_Pathway'] == pw1]
                pw2_df = df[df['Kinome_Pathway'] == pw2]

                # Average effect correlation
                avg_effect1 = pw1_df['Hedges_g'].mean()
                avg_effect2 = pw2_df['Hedges_g'].mean()

                # Similar direction = positive interaction
                if (avg_effect1 < 0 and avg_effect2 < 0) or (avg_effect1 > 0 and avg_effect2 > 0):
                    matrix[i, j] = min(len(pw1_df), len(pw2_df))

    fig, ax = plt.subplots(figsize=(14, 14))

    # Create circular layout for pathways
    n = len(pathways)
    angles = np.linspace(0, 2 * np.pi, n, endpoint=False)

    # Draw pathway nodes
    for i, (pw, angle) in enumerate(zip(pathways, angles)):
        x = np.cos(angle) * 0.7
        y = np.sin(angle) * 0.7

        # Node size by kinase count
        n_kinases = len(df[df['Kinome_Pathway'] == pw])
        size = 500 + n_kinases * 200

        color = PATHWAY_COLORS.get(pw, '#888888')
        ax.scatter(x, y, s=size, c=color, edgecolors='black', linewidths=2, zorder=10)

        # Label
        ax.text(x * 1.2, y * 1.2, f'{pw}\n(n={n_kinases})',
                ha='center', va='center', fontsize=9, fontweight='bold')

    # Draw chords for interactions
    for i in range(n):
        for j in range(i + 1, n):
            if matrix[i, j] > 0:
                # Bezier curve between pathways
                x1, y1 = np.cos(angles[i]) * 0.7, np.sin(angles[i]) * 0.7
                x2, y2 = np.cos(angles[j]) * 0.7, np.sin(angles[j]) * 0.7

                # Control point at center
                cx, cy = 0, 0

                # Draw quadratic bezier
                t = np.linspace(0, 1, 50)
                bx = (1-t)**2 * x1 + 2*(1-t)*t * cx + t**2 * x2
                by = (1-t)**2 * y1 + 2*(1-t)*t * cy + t**2 * y2

                alpha = min(0.8, matrix[i, j] / matrix.max() * 0.8 + 0.1)
                width = matrix[i, j] / matrix.max() * 3 + 0.5

                ax.plot(bx, by, color='gray', alpha=alpha, linewidth=width)

    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.5, 1.5)
    ax.set_aspect('equal')
    ax.axis('off')

    ax.set_title('Pathway-Level Concordance Relationships\n'
                 '(Connection strength = similar effect direction)',
                 fontsize=13, fontweight='bold')

    return fig


def create_radial_summary(df):
    """Create radial bar chart summary of all kinases."""

    # Sort by absolute effect size
    df = df.copy()
    df['abs_hedges'] = df['Hedges_g'].abs()
    df = df.sort_values('abs_hedges', ascending=True)

    n = len(df)

    fig, ax = plt.subplots(figsize=(14, 14), subplot_kw={'projection': 'polar'})

    # Angles for each kinase
    theta = np.linspace(0, 2 * np.pi, n, endpoint=False)
    width = 2 * np.pi / n * 0.85

    # Radial bars for effect size
    effect_vals = df['abs_hedges'].values
    effect_norm = effect_vals / effect_vals.max() * 0.6

    colors = [PATHWAY_COLORS.get(pw, '#888888') for pw in df['Kinome_Pathway']]

    bars = ax.bar(theta, effect_norm, width=width, bottom=0.2,
                  color=colors, edgecolor='white', linewidth=0.5, alpha=0.8)

    # Add direction indicators
    for i, (t, g) in enumerate(zip(theta, df['Hedges_g'])):
        marker = 'v' if g < 0 else '^'
        marker_color = '#3498DB' if g < 0 else '#E74C3C'
        ax.scatter(t, effect_norm[i] + 0.25, marker=marker, c=marker_color, s=50, zorder=5)

    # Kinase labels
    for i, (t, kinase) in enumerate(zip(theta, df['Kinase'])):
        angle = np.degrees(t)
        if angle > 90 and angle < 270:
            angle += 180
            ha = 'right'
        else:
            ha = 'left'
        ax.text(t, 0.9, kinase, rotation=angle - 90, ha=ha, va='center',
               fontsize=8, fontweight='bold')

    # Add inhibition indicators on inner ring
    for i, (t, inhib) in enumerate(zip(theta, df['Kinome_Inhibition_Pct'])):
        inhib_norm = inhib / 100 * 0.15
        ax.bar(t, inhib_norm, width=width * 0.5, bottom=0.05,
               color='black', alpha=0.3)

    ax.set_ylim(0, 1)
    ax.axis('off')

    # Center annotation
    ax.text(0.5, 0.5, '28-KINASE\nUNION\n\nInner: Kinome\nOuter: |Hedges\' g|',
            ha='center', va='center', transform=ax.transAxes,
            fontsize=11, fontweight='bold', alpha=0.7)

    # Legend
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    pathway_handles = [Patch(facecolor=color, label=pw, edgecolor='black')
                       for pw, color in PATHWAY_COLORS.items()
                       if pw in df['Kinome_Pathway'].values]

    direction_handles = [
        Line2D([0], [0], marker='^', color='#E74C3C', linestyle='', markersize=10, label='Upregulated'),
        Line2D([0], [0], marker='v', color='#3498DB', linestyle='', markersize=10, label='Downregulated')
    ]

    fig.legend(handles=pathway_handles + direction_handles,
               loc='upper right', fontsize=8, title='Legend',
               bbox_to_anchor=(0.98, 0.95))

    fig.suptitle('Radial Summary: Kinome-Proteomics Integration\n'
                 '(Sorted by |Hedges\' g| effect size)',
                 fontsize=13, fontweight='bold', y=0.98)

    return fig


def main():
    """Generate Figure 8.7 Circos visualizations."""
    print("=" * 60)
    print("Figure 8.7: Integrated Multi-Track Circos Plot")
    print("=" * 60)

    df = load_all_data()

    # Main Circos plot (matplotlib fallback)
    print("\nGenerating integrated Circos plot...")
    fig1 = create_circos_matplotlib(df)
    output_path1 = OUTPUT_DIR / "fig_8_7a_circos_integration.png"
    fig1.savefig(output_path1, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path1}")
    plt.close(fig1)

    # Pathway chord diagram
    print("\nGenerating pathway chord diagram...")
    fig2 = create_chord_diagram(df)
    output_path2 = OUTPUT_DIR / "fig_8_7b_pathway_chord.png"
    fig2.savefig(output_path2, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path2}")
    plt.close(fig2)

    # Radial summary
    print("\nGenerating radial summary plot...")
    fig3 = create_radial_summary(df)
    output_path3 = OUTPUT_DIR / "fig_8_7c_radial_summary.png"
    fig3.savefig(output_path3, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path3}")
    plt.close(fig3)

    # Try pyCirclize if available
    if HAS_PYCIRCLIZE:
        print("\nGenerating pyCirclize version...")
        try:
            fig4 = create_circos_pycirclize(df)
            output_path4 = OUTPUT_DIR / "fig_8_7d_circos_pycirclize.png"
            fig4.savefig(output_path4, dpi=300, bbox_inches='tight', facecolor='white')
            print(f"Saved: {output_path4}")
            plt.close(fig4)
        except Exception as e:
            print(f"pyCirclize version failed: {e}")

    print("\n" + "=" * 60)
    print("Figure 8.7 generation complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()
