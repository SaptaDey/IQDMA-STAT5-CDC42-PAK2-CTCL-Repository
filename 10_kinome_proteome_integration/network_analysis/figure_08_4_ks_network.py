#!/usr/bin/env python3
"""
Figure 8.4: Kinase-Substrate Network (Publication Quality)
==========================================================
Network visualization using netgraph for publication-quality output.
Shows kinase hubs and their substrate connections.

Author: Claude Code
Date: 2025-12-30
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import networkx as nx
from pathlib import Path
import ast

# Paths
BASE_DIR = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration")
ENRICHMENT_FILE = BASE_DIR / "analysis/03_substrate_enrichment/substrate_enrichment_28kinases.tsv"
CONCORDANCE_FILE = BASE_DIR / "analysis/02_concordance_stats/concordance_28kinases.tsv"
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


def load_data():
    """Load enrichment and concordance data."""
    enrichment_df = pd.read_csv(ENRICHMENT_FILE, sep='\t')
    concordance_df = pd.read_csv(CONCORDANCE_FILE, sep='\t')
    return enrichment_df, concordance_df


def parse_substrate_list(substrate_str):
    """Parse substrate list from string representation."""
    if pd.isna(substrate_str):
        return []
    try:
        return ast.literal_eval(substrate_str)
    except:
        return []


def create_ks_network(enrichment_df, concordance_df, top_n_kinases=10, max_substrates_per_kinase=8):
    """Create kinase-substrate network visualization."""

    # Merge data - enrichment already has Kinome_Pathway, so only merge Hedges_g
    merged = enrichment_df.merge(
        concordance_df[['Kinase', 'Hedges_g']],
        on='Kinase', how='left'
    )

    # Sort by detected substrates and take top N
    top_kinases = merged.nlargest(top_n_kinases, 'Detected_Substrates')

    # Build network
    G = nx.Graph()

    # Add kinase nodes
    kinase_nodes = []
    substrate_nodes = set()
    edges = []

    for _, row in top_kinases.iterrows():
        kinase = row['Kinase']
        substrates = parse_substrate_list(row['Detected_List'])[:max_substrates_per_kinase]

        # Add kinase node
        G.add_node(kinase, node_type='kinase',
                   pathway=row['Kinome_Pathway'],
                   inhibition=row['Kinome_Inhibition_Pct'] if pd.notna(row['Kinome_Inhibition_Pct']) else 0,
                   hedges_g=row['Hedges_g'] if pd.notna(row['Hedges_g']) else 0,
                   substrate_count=row['Detected_Substrates'])
        kinase_nodes.append(kinase)

        # Add substrate nodes and edges
        for substrate in substrates:
            if substrate not in substrate_nodes:
                G.add_node(substrate, node_type='substrate')
                substrate_nodes.add(substrate)
            G.add_edge(kinase, substrate)
            edges.append((kinase, substrate))

    # Create layout
    # Use spring layout with kinases as fixed central nodes
    pos = nx.spring_layout(G, k=2, iterations=100, seed=42)

    # Adjust positions - push kinases to center
    for kinase in kinase_nodes:
        pos[kinase] = pos[kinase] * 0.5

    fig, ax = plt.subplots(figsize=(16, 14))

    # Draw edges first
    nx.draw_networkx_edges(G, pos, alpha=0.3, edge_color='gray',
                          width=0.5, ax=ax)

    # Draw substrate nodes (smaller)
    substrate_list = list(substrate_nodes)
    nx.draw_networkx_nodes(G, pos,
                          nodelist=substrate_list,
                          node_size=100,
                          node_color='lightblue',
                          alpha=0.7,
                          ax=ax)

    # Draw kinase nodes (larger, colored by pathway)
    for kinase in kinase_nodes:
        node_data = G.nodes[kinase]
        pathway = node_data.get('pathway', 'Other')
        color = PATHWAY_COLORS.get(pathway, '#888888')

        # Size by substrate count
        size = 200 + node_data['substrate_count'] * 5
        size = min(size, 1000)

        # Border by inhibition level
        inhibition = node_data.get('inhibition', 0)
        linewidth = 1 + inhibition / 20

        nx.draw_networkx_nodes(G, pos,
                              nodelist=[kinase],
                              node_size=size,
                              node_color=color,
                              edgecolors='black',
                              linewidths=linewidth,
                              ax=ax)

    # Draw kinase labels
    kinase_labels = {k: k for k in kinase_nodes}
    nx.draw_networkx_labels(G, pos,
                           labels=kinase_labels,
                           font_size=11,
                           font_weight='bold',
                           ax=ax)

    # Draw substrate labels (smaller, only for shared substrates)
    # Find substrates connected to multiple kinases
    substrate_degree = {s: G.degree(s) for s in substrate_nodes}
    shared_substrates = {s: s for s, d in substrate_degree.items() if d > 1}

    if shared_substrates:
        nx.draw_networkx_labels(G, pos,
                               labels=shared_substrates,
                               font_size=7,
                               font_color='darkblue',
                               ax=ax)

    # Legend
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    # Pathway legend
    pathway_handles = [Patch(facecolor=color, edgecolor='black', label=pw)
                       for pw, color in PATHWAY_COLORS.items()
                       if pw in [G.nodes[k].get('pathway') for k in kinase_nodes]]

    leg1 = ax.legend(handles=pathway_handles, loc='upper left',
                     title='Kinase Pathway', fontsize=9, title_fontsize=10)
    ax.add_artist(leg1)

    # Size legend
    size_handles = [
        Line2D([0], [0], marker='o', color='gray', linestyle='',
               markersize=10, label='10 substrates'),
        Line2D([0], [0], marker='o', color='gray', linestyle='',
               markersize=15, label='50 substrates'),
        Line2D([0], [0], marker='o', color='gray', linestyle='',
               markersize=20, label='100+ substrates')
    ]
    ax.legend(handles=size_handles, loc='upper right',
              title='Node Size\n(substrate count)', fontsize=9, title_fontsize=10)

    ax.set_title('Kinase-Substrate Network\n(Top 10 Kinases by Detected Substrates)',
                 fontsize=14, fontweight='bold')
    ax.axis('off')

    # Add summary statistics
    total_edges = G.number_of_edges()
    total_substrates = len(substrate_nodes)
    shared_count = len([s for s, d in substrate_degree.items() if d > 1])

    stats_text = (f'Kinases: {len(kinase_nodes)}\n'
                  f'Substrates: {total_substrates}\n'
                  f'Edges: {total_edges}\n'
                  f'Shared substrates: {shared_count}')
    ax.text(0.02, 0.02, stats_text, transform=ax.transAxes,
            fontsize=10, verticalalignment='bottom',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

    plt.tight_layout()
    return fig


def create_hub_analysis(enrichment_df, concordance_df):
    """Create hub kinase analysis visualization."""

    # enrichment_df already has Kinome_Pathway and Kinome_Inhibition_Pct
    merged = enrichment_df.merge(
        concordance_df[['Kinase', 'Hedges_g']],
        on='Kinase', how='left'
    )

    # Sort by detected substrates
    sorted_df = merged.sort_values('Detected_Substrates', ascending=True).tail(15)

    fig, axes = plt.subplots(1, 2, figsize=(14, 10))

    # Panel A: Hub connectivity
    ax1 = axes[0]
    y_pos = range(len(sorted_df))

    colors = [PATHWAY_COLORS.get(pw, '#888888') for pw in sorted_df['Kinome_Pathway']]

    bars = ax1.barh(y_pos, sorted_df['Detected_Substrates'],
                    color=colors, edgecolor='black', alpha=0.8)

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(sorted_df['Kinase'])
    ax1.set_xlabel('Number of Detected Substrates', fontsize=11)
    ax1.set_title('Kinase Hub Connectivity\n(Substrates Detected in Proteomics)',
                  fontsize=12, fontweight='bold')

    # Add total substrate count annotations
    for i, (idx, row) in enumerate(sorted_df.iterrows()):
        ax1.text(row['Detected_Substrates'] + 2, i,
                f"/{row['Total_Substrates']}",
                va='center', fontsize=9, style='italic', color='gray')

    ax1.set_xlim(0, sorted_df['Detected_Substrates'].max() * 1.3)

    # Panel B: Substrate effect distribution
    ax2 = axes[1]

    # Create box-like summary
    ax2.barh(y_pos, sorted_df['Median_Hedges_g'].abs(),
             color='steelblue', edgecolor='black', alpha=0.7)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(sorted_df['Kinase'])
    ax2.set_xlabel('Median |Hedges\' g| of Substrates', fontsize=11)
    ax2.set_title('Median Substrate Effect Size',
                  fontsize=12, fontweight='bold')

    # Add direction indicators
    for i, (idx, row) in enumerate(sorted_df.iterrows()):
        median_g = row['Median_Hedges_g']
        if pd.notna(median_g):
            direction = '↓' if median_g < 0 else '↑'
            color = 'blue' if median_g < 0 else 'red'
            ax2.text(abs(median_g) + 0.05, i, direction,
                    va='center', fontsize=12, color=color, fontweight='bold')

    plt.tight_layout()
    return fig


def main():
    """Generate Figure 8.4 visualizations."""
    print("=" * 60)
    print("Figure 8.4: Kinase-Substrate Network")
    print("=" * 60)

    enrichment_df, concordance_df = load_data()

    # Network visualization
    print("\nGenerating kinase-substrate network...")
    fig1 = create_ks_network(enrichment_df, concordance_df)
    output_path1 = OUTPUT_DIR / "fig_8_4a_ks_network.png"
    fig1.savefig(output_path1, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path1}")
    plt.close(fig1)

    # Hub analysis
    print("\nGenerating hub analysis...")
    fig2 = create_hub_analysis(enrichment_df, concordance_df)
    output_path2 = OUTPUT_DIR / "fig_8_4b_hub_analysis.png"
    fig2.savefig(output_path2, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {output_path2}")
    plt.close(fig2)

    print("\n" + "=" * 60)
    print("Figure 8.4 generation complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()
