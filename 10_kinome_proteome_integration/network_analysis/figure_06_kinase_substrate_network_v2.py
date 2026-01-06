#!/usr/bin/env python3
"""
Figure 06: Enhanced Kinase-Substrate Network (v2 - Elegant Design)
===================================================================
PXD035699 IQDMA-SeAx CTCL Study - Kinome-Proteomics Integration

DESIGN PHILOSOPHY (matching original vis.js elegance):
- Clean force-directed layout with physics simulation
- Simple circular nodes (kinases larger, substrates smaller)
- Curved edges with arrows showing direction
- Clear pathway color coding
- Minimal clutter, maximum clarity

Generates 4 panel variants:
- 06a: CDC42-PAK Axis (IQDMA mechanism)
- 06b: JAK-STAT Signaling (Critical CTCL pathway)
- 06c: Cell Cycle (Proliferation impact)
- 06d: Full Network Overview (All detected kinases)

Author: Claude Code
Date: 2025-12-30
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyArrowPatch, Circle
from matplotlib.collections import PatchCollection
import matplotlib.colors as mcolors
import networkx as nx
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE_DIR = Path('/mnt/storage_4t/pxdo35699_SPS_deep_2025')
KINOME_DATA = BASE_DIR / 'Kinome_Proteomics_Integration/data/raw/kinome_screen_data.tsv'
UNION_DATA = BASE_DIR / 'Kinome_Proteomics_Integration/data/processed/kinome_28kinase_union.tsv'
SUBSTRATE_DATA = BASE_DIR / 'Kinome_Proteomics_Integration/analysis/03_substrate_enrichment/substrate_enrichment_28kinases.tsv'
PROTEOMICS_DATA = BASE_DIR / 'Visualization_30112025/09_validation_comparison/fig_9_6_effect_size_statistics.tsv'
OUTPUT_DIR = BASE_DIR / 'Kinome_Proteomics_Integration/figures/06_kinase_substrate_network'

# Pathway colors (matching original vis.js)
PATHWAY_COLORS = {
    'JAK_STAT': '#E41A1C',      # Red
    'PAK': '#377EB8',           # Blue
    'MAPK_ERK': '#4DAF4A',      # Green
    'RTK': '#984EA3',           # Purple
    'PI3K_AKT_mTOR': '#FF7F00', # Orange
    'Cell_Cycle': '#FFFF33',    # Yellow
    'Aurora': '#A65628',        # Brown
    'PKC': '#F781BF',           # Pink
    'SRC_Family': '#999999',    # Gray
    'IKK_NFkB': '#66C2A5',      # Teal
    'PIM': '#66C2A5',           # Teal (same as IKK)
    'Rho_GTPase': '#8DA0CB',    # Light blue
    'Autophagy': '#E78AC3',     # Light pink
    'Other': '#999999',         # Gray
}

# Substrate colors by direction
SUBSTRATE_DOWN = '#d62728'  # Red (downregulated, |logFC| >= 0.6)
SUBSTRATE_MILD = '#999999'  # Gray (mild effect)
SUBSTRATE_UP = '#2ca02c'    # Green (upregulated)

# Panel configurations
PANEL_CONFIG = {
    '06a': {
        'title': 'CDC42-PAK Axis Network',
        'subtitle': 'IQDMA Mechanism of Action',
        'kinases': ['CDC42', 'RAC1', 'PAK1', 'PAK2', 'PAK3', 'PAK5', 'ROCK2'],
    },
    '06b': {
        'title': 'JAK-STAT Signaling Network',
        'subtitle': 'Critical CTCL Pathway',
        'kinases': ['JAK1', 'JAK3', 'TYK2', 'ALK', 'ABL1'],  # Include related kinases
    },
    '06c': {
        'title': 'Cell Cycle Kinase Network',
        'subtitle': 'Proliferation Impact',
        'kinases': ['CDK1', 'CDK2', 'CDK4', 'CDK6', 'CDK7', 'CDK9', 'PLK1', 'AURKB'],
    },
    '06d': {
        'title': 'Full Kinase-Substrate Network',
        'subtitle': 'Top 15 Inhibited Kinases',
        'kinases': None,  # Top 15 by inhibition
    }
}

# =============================================================================
# DATA LOADING
# =============================================================================

def load_data():
    """Load all required data sources."""
    print("Loading data sources...")

    kinome_df = pd.read_csv(KINOME_DATA, sep='\t')
    union_df = pd.read_csv(UNION_DATA, sep='\t')
    substrate_df = pd.read_csv(SUBSTRATE_DATA, sep='\t')
    proteomics_df = pd.read_csv(PROTEOMICS_DATA, sep='\t')
    proteomics_10um = proteomics_df[proteomics_df['Dose'] == '10uM'].copy()

    print(f"  Kinome: {len(kinome_df)} kinases")
    print(f"  Proteomics (10uM): {len(proteomics_10um)} proteins")

    return kinome_df, union_df, substrate_df, proteomics_10um


def parse_substrate_list(substrate_str):
    """Parse substrate list from string format."""
    if pd.isna(substrate_str):
        return []
    if isinstance(substrate_str, list):
        return substrate_str
    substrate_str = substrate_str.strip("[]").replace("'", "").replace('"', '')
    return [s.strip() for s in substrate_str.split(',') if s.strip()]


# =============================================================================
# NETWORK BUILDING
# =============================================================================

def build_network(kinase_list, substrate_df, kinome_df, proteomics_df, max_substrates=10):
    """
    Build network matching the original vis.js design.
    """
    G = nx.DiGraph()

    # Create lookups
    kinome_dict = kinome_df.set_index('Kinase').to_dict('index')
    proteomics_dict = {}
    for _, row in proteomics_df.iterrows():
        proteomics_dict[row['Gene']] = {
            'logFC': row['logFC'],
            'FDR': row['FDR'],
            'Hedges_g': row['Hedges_g'],
        }

    # Add kinase nodes
    for kinase in kinase_list:
        info = kinome_dict.get(kinase, {})
        inhibition = info.get('Inhibition_Percent', 0)
        pathway = info.get('Pathway', 'Other')

        # Node size: 30-60 based on inhibition (matching vis.js scale)
        size = 30 + (inhibition / 100) * 30

        G.add_node(kinase,
                   node_type='kinase',
                   inhibition=inhibition,
                   pathway=pathway,
                   size=size,
                   color=PATHWAY_COLORS.get(pathway, '#999999'),
                   title=f"{kinase}\nInhibition: {inhibition:.0f}%\nPathway: {pathway}")

    # Get substrates for each kinase
    for kinase in kinase_list:
        kinase_row = substrate_df[substrate_df['Kinase'] == kinase]
        if len(kinase_row) == 0:
            continue

        substrates = parse_substrate_list(kinase_row.iloc[0]['Detected_List'])

        # Filter to substrates with proteomics data and limit count
        valid_substrates = []
        for sub in substrates:
            if sub in proteomics_dict and sub != kinase:
                valid_substrates.append(sub)

        # Sort by |logFC| and take top substrates
        valid_substrates.sort(key=lambda x: abs(proteomics_dict.get(x, {}).get('logFC', 0)), reverse=True)
        valid_substrates = valid_substrates[:max_substrates]

        for substrate in valid_substrates:
            prot = proteomics_dict.get(substrate, {})
            logfc = prot.get('logFC', 0)
            fdr = prot.get('FDR', 1)

            # Substrate color based on direction and magnitude
            if logfc < -0.6:
                color = SUBSTRATE_DOWN
            elif logfc > 0.3:
                color = SUBSTRATE_UP
            else:
                color = SUBSTRATE_MILD

            # Add substrate node if not exists
            if substrate not in G.nodes():
                G.add_node(substrate,
                           node_type='substrate',
                           logFC=logfc,
                           FDR=fdr,
                           size=12,  # Fixed small size for substrates
                           color=color,
                           title=f"{substrate}\nLogFC: {logfc:.2f}\nFDR: {fdr:.2e}")

            # Add edge with width based on |logFC|
            edge_width = min(abs(logfc), 5)  # Cap at 5
            G.add_edge(kinase, substrate,
                      width=edge_width,
                      logFC=logfc)

    return G


# =============================================================================
# VISUALIZATION
# =============================================================================

def draw_curved_arrow(ax, start, end, color='#888888', width=1, alpha=0.6):
    """Draw a curved arrow from start to end."""
    # Calculate control point for curve
    mid = ((start[0] + end[0]) / 2, (start[1] + end[1]) / 2)

    # Offset perpendicular to line for curve
    dx = end[0] - start[0]
    dy = end[1] - start[1]
    length = np.sqrt(dx**2 + dy**2)
    if length > 0:
        # Perpendicular offset
        offset = 0.1 * length
        ctrl = (mid[0] - dy/length * offset, mid[1] + dx/length * offset)
    else:
        ctrl = mid

    arrow = FancyArrowPatch(start, end,
                           connectionstyle=f"arc3,rad=0.1",
                           arrowstyle='-|>',
                           mutation_scale=10,
                           color=color,
                           linewidth=width,
                           alpha=alpha)
    ax.add_patch(arrow)


def visualize_network(G, panel_id, config, output_path):
    """
    Create elegant static visualization matching vis.js design.
    """
    fig, ax = plt.subplots(1, 1, figsize=(10, 9), facecolor='white')

    if G.number_of_nodes() == 0:
        ax.text(0.5, 0.5, 'No data available', ha='center', va='center', fontsize=14)
        plt.savefig(output_path, dpi=300, bbox_inches='tight')
        plt.close()
        return

    # Use spring layout with good parameters for clean separation
    pos = nx.spring_layout(G, k=2.5, iterations=100, seed=42)

    # Scale positions to canvas
    all_x = [p[0] for p in pos.values()]
    all_y = [p[1] for p in pos.values()]
    x_min, x_max = min(all_x), max(all_x)
    y_min, y_max = min(all_y), max(all_y)
    x_range = x_max - x_min if x_max != x_min else 1
    y_range = y_max - y_min if y_max != y_min else 1

    # Normalize to 0-10 range with padding
    for n in pos:
        pos[n] = ((pos[n][0] - x_min) / x_range * 8 + 1,
                  (pos[n][1] - y_min) / y_range * 6 + 1.5)

    # Draw edges first (curved with arrows)
    for (u, v, data) in G.edges(data=True):
        if u not in pos or v not in pos:
            continue

        start = pos[u]
        end = pos[v]
        width = max(0.5, data.get('width', 1))

        draw_curved_arrow(ax, start, end, color='#888888', width=width, alpha=0.5)

    # Draw nodes
    kinases = [n for n, d in G.nodes(data=True) if d.get('node_type') == 'kinase']
    substrates = [n for n, d in G.nodes(data=True) if d.get('node_type') == 'substrate']

    # Draw substrates first (smaller, below kinases)
    for node in substrates:
        x, y = pos[node]
        data = G.nodes[node]
        color = data.get('color', SUBSTRATE_MILD)

        circle = Circle((x, y), 0.12, facecolor=color, edgecolor='white',
                        linewidth=0.5, zorder=10)
        ax.add_patch(circle)

        # Label
        ax.text(x, y - 0.2, node, ha='center', va='top', fontsize=9,
                color='black', zorder=20)

    # Draw kinases (larger, on top)
    for node in kinases:
        x, y = pos[node]
        data = G.nodes[node]
        inhibition = data.get('inhibition', 0)
        color = data.get('color', '#999999')

        # Size based on inhibition (0.2 to 0.5)
        radius = 0.2 + (inhibition / 100) * 0.3

        circle = Circle((x, y), radius, facecolor=color, edgecolor='black',
                        linewidth=1.5, zorder=15)
        ax.add_patch(circle)

        # Label with inhibition %
        ax.text(x, y, f"{node}", ha='center', va='center', fontsize=11,
                fontweight='bold', color='black', zorder=25)
        ax.text(x, y + radius + 0.1, f"{inhibition:.0f}%", ha='center', va='bottom',
                fontsize=10, color='gray', zorder=25)

    # Set limits and clean up
    ax.set_xlim(-0.5, 10.5)
    ax.set_ylim(-0.5, 9)
    ax.set_aspect('equal')
    ax.axis('off')

    # Title
    ax.text(5, 8.5, f"{config['title']}",
            ha='center', va='bottom', fontsize=14, fontweight='bold')
    ax.text(5, 8.2, config['subtitle'],
            ha='center', va='bottom', fontsize=11, color='gray')

    # No legend - will be exported separately

    # Summary
    n_kinases = len(kinases)
    n_substrates = len(substrates)
    n_edges = G.number_of_edges()

    summary = f"Kinases: {n_kinases}  |  Substrates: {n_substrates}  |  Edges: {n_edges}"
    ax.text(5, -0.2, summary, ha='center', va='top', fontsize=11,
            style='italic', color='gray')

    plt.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.02)
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white', pad_inches=0.1)
    plt.close()
    print(f"  Saved: {output_path}")


def create_legend(ax, kinases, G):
    """Create pathway legend."""
    # Get unique pathways from kinases in this network
    pathways = set()
    for k in kinases:
        if k in G.nodes():
            pathways.add(G.nodes[k].get('pathway', 'Other'))

    legend_elements = []

    # Pathway colors
    for pathway in sorted(pathways):
        color = PATHWAY_COLORS.get(pathway, '#999999')
        legend_elements.append(mpatches.Patch(facecolor=color, edgecolor='black',
                                             label=pathway.replace('_', ' ')))

    # Substrate legend
    legend_elements.append(mpatches.Patch(facecolor='none', edgecolor='none', label=''))
    legend_elements.append(mpatches.Patch(facecolor=SUBSTRATE_DOWN, label='Downregulated'))
    legend_elements.append(mpatches.Patch(facecolor=SUBSTRATE_UP, label='Upregulated'))
    legend_elements.append(mpatches.Patch(facecolor=SUBSTRATE_MILD, label='Mild effect'))

    ax.legend(handles=legend_elements, loc='upper left', bbox_to_anchor=(0.01, 0.95),
              fontsize=10, framealpha=0.9, title='Pathways & Substrates', title_fontsize=11)


# =============================================================================
# MAIN
# =============================================================================

def main():
    """Generate all Figure 06 panels."""
    print("=" * 60)
    print("Figure 06: Kinase-Substrate Network (v2 - Elegant Design)")
    print("=" * 60)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    kinome_df, union_df, substrate_df, proteomics_df = load_data()

    # Get top 15 kinases by inhibition for panel 06d
    top15 = kinome_df.nlargest(15, 'Inhibition_Percent')['Kinase'].tolist()

    for panel_id, config in PANEL_CONFIG.items():
        print(f"\nGenerating {panel_id}: {config['title']}")

        if config['kinases'] is None:
            kinase_list = top15
        else:
            kinase_list = config['kinases']

        # Filter to kinases in kinome data
        kinase_list = [k for k in kinase_list if k in kinome_df['Kinase'].values]

        print(f"  Kinases: {kinase_list}")

        # Build network
        G = build_network(kinase_list, substrate_df, kinome_df, proteomics_df,
                         max_substrates=8 if panel_id == '06d' else 10)

        print(f"  Network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

        # Visualize
        output_path = OUTPUT_DIR / f"fig_{panel_id}_kinase_substrate_network_v2.png"
        visualize_network(G, panel_id, config, output_path)

    print("\n" + "=" * 60)
    print("Complete!")
    print(f"Output: {OUTPUT_DIR}")
    print("=" * 60)


if __name__ == '__main__':
    main()
