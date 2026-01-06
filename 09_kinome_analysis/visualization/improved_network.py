#!/usr/bin/env python3
"""
Improved Kinase Interaction Network Visualization
Larger nodes, bigger labels, more visible connections
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300
plt.rcParams['font.size'] = 18
plt.rcParams['axes.labelsize'] = 22
plt.rcParams['axes.titlesize'] = 24
plt.rcParams['legend.fontsize'] = 16
plt.rcParams['axes.linewidth'] = 2

OUTPUT_DIR = Path('analysis_results')
(OUTPUT_DIR / 'figures').mkdir(exist_ok=True)

print("="*80)
print("CREATING IMPROVED KINASE INTERACTION NETWORK")
print("="*80)

# Load data
df = pd.read_csv(OUTPUT_DIR / 'tables' / 'complete_kinome_results.csv')

# Define known kinase-kinase interactions (expanded)
KINASE_INTERACTIONS = {
    'JAK3': ['STAT3', 'STAT5A', 'STAT5B', 'TYK2', 'JAK2', 'JAK1'],
    'JAK1': ['STAT3', 'STAT5A', 'STAT5B', 'JAK3', 'TYK2'],
    'JAK2': ['STAT3', 'STAT5A', 'JAK3', 'TYK2'],
    'TYK2': ['STAT3', 'JAK3', 'JAK1'],
    'STAT3': ['JAK3', 'JAK1', 'JAK2', 'SRC', 'ABL1', 'TYK2'],
    'STAT5A': ['JAK3', 'JAK1', 'PIK3CD'],
    'STAT5B': ['JAK3', 'JAK1'],
    'PAK2': ['PAK1', 'PAK4', 'CDC42', 'RAC1', 'MAPK1', 'BRAF'],
    'PAK1': ['PAK2', 'PAK4', 'MAPK1', 'AKT1', 'CDC42'],
    'PAK4': ['PAK1', 'PAK2'],
    'BRAF': ['MAP2K1', 'MAP2K2', 'RAF1', 'PAK2'],
    'MAP2K1': ['MAPK1', 'MAPK3', 'BRAF', 'MAP2K2'],
    'MAP2K2': ['MAPK1', 'MAPK3', 'BRAF', 'MAP2K1'],
    'MAPK1': ['MAP2K1', 'MAP2K2', 'PAK1', 'PAK2'],
    'MAPK3': ['MAP2K1', 'MAP2K2'],
    'MAPK8': ['MAPK9', 'MAPK10'],
    'MAPK9': ['MAPK8', 'MAPK10'],
    'MAPK10': ['MAPK8', 'MAPK9'],
    'PIK3CD': ['AKT1', 'AKT2', 'PDK1', 'STAT5A'],
    'PIK3CA': ['AKT1', 'AKT2', 'MTOR'],
    'AKT1': ['MTOR', 'PIK3CD', 'PIK3CA', 'PAK1'],
    'AKT2': ['MTOR', 'PIK3CD', 'PIK3CA'],
    'MTOR': ['AKT1', 'AKT2'],
    'ABL1': ['SRC', 'STAT3', 'ABL2'],
    'ABL2': ['ABL1', 'SRC'],
    'SRC': ['ABL1', 'ABL2', 'STAT3', 'YES1', 'FYN'],
    'PIM3': ['PIM1', 'PIM2'],
    'PIM1': ['PIM3', 'PIM2'],
    'PIM2': ['PIM1', 'PIM3'],
    'ALK': ['STAT3', 'MAPK1', 'PIK3CD'],
    'CHUK': ['IKBKB', 'IKBKG'],
    'IKBKB': ['CHUK', 'IKBKG'],
    'PRKCE': ['PRKCD', 'PRKCB', 'PRKCA'],
    'CDK7': ['CDK9', 'CDK2'],
    'AURKB': ['AURKA', 'AURKC']
}

# Select top 30 kinases
top_kinases = df.nsmallest(30, 'Percent Control')['Kinase'].tolist()

# Build edge list
edges = []
edge_set = set()  # To avoid duplicates
for kinase in top_kinases:
    if kinase in KINASE_INTERACTIONS:
        for target in KINASE_INTERACTIONS[kinase]:
            if target in top_kinases:
                # Create sorted tuple to avoid duplicate edges
                edge_tuple = tuple(sorted([kinase, target]))
                if edge_tuple not in edge_set:
                    edge_set.add(edge_tuple)
                    inh_source = df[df['Kinase'] == kinase]['Inhibition_Percent'].values[0]
                    inh_target = df[df['Kinase'] == target]['Inhibition_Percent'].values[0]
                    edges.append({
                        'source': kinase,
                        'target': target,
                        'source_inh': inh_source,
                        'target_inh': inh_target
                    })

print(f"Network: {len(top_kinases)} nodes, {len(edges)} edges")

# Create improved network visualization - compact for 1/4 A4 readability
fig, ax = plt.subplots(figsize=(24, 24))

# Circular layout - larger radius to use full space
n_nodes = len(top_kinases)
angles = np.linspace(0, 2*np.pi, n_nodes, endpoint=False)
radius = 8  # Compact radius for tighter layout

positions = {}
for i, kinase in enumerate(top_kinases):
    x = radius * np.cos(angles[i])
    y = radius * np.sin(angles[i])
    positions[kinase] = (x, y)

# Draw edges with improved visibility
print(f"Drawing {len(edges)} edges...")
for edge in edges:
    x1, y1 = positions[edge['source']]
    x2, y2 = positions[edge['target']]

    # Calculate average inhibition for edge coloring
    avg_inh = (edge['source_inh'] + edge['target_inh']) / 2

    # Color edges by inhibition strength - thicker cords
    if avg_inh > 50:
        edge_color = '#d62728'  # Red for strong
        edge_alpha = 0.75
        edge_width = 10
    elif avg_inh > 30:
        edge_color = '#ff7f0e'  # Orange for moderate
        edge_alpha = 0.65
        edge_width = 8
    else:
        edge_color = '#1f77b4'  # Blue for weak
        edge_alpha = 0.55
        edge_width = 6

    ax.plot([x1, x2], [y1, y2], color=edge_color, alpha=edge_alpha,
            linewidth=edge_width, zorder=1, solid_capstyle='round')

# Draw nodes with much larger size
print("Drawing nodes...")
for i, kinase in enumerate(top_kinases):
    x, y = positions[kinase]
    inh = df[df['Kinase'] == kinase]['Inhibition_Percent'].values[0]

    # EXTRA large node sizes for 1/4 A4 readability
    if inh > 50:
        color = '#d62728'
        size = 5500  # Very large
        edgewidth = 6
    elif inh > 30:
        color = '#ff7f0e'
        size = 4500
        edgewidth = 5.5
    else:
        color = '#2ca02c'
        size = 3500
        edgewidth = 5

    # Draw node
    ax.scatter(x, y, s=size, c=color, edgecolors='black', linewidth=edgewidth,
              zorder=3, alpha=0.9)

    # Calculate radial rotation angle (in degrees)
    angle_deg = np.degrees(angles[i])
    # Adjust rotation so text is always readable (not upside down)
    if 90 < angle_deg < 270:
        rotation = angle_deg + 180
    else:
        rotation = angle_deg

    # Draw label with radial rotation
    ax.text(x, y, kinase, fontsize=28, ha='center', va='center',
           fontweight='bold', zorder=4, color='white', rotation=rotation,
           bbox=dict(boxstyle='round,pad=0.6', facecolor=color,
                    edgecolor='black', linewidth=3, alpha=0.95))

# Add title and legend
ax.set_xlim(-11, 11)
ax.set_ylim(-11, 9)
ax.set_aspect('equal')
ax.axis('off')
ax.set_title('Kinase Interaction Network:\nTop 30 IQDMA Targets in CTCL',
            fontsize=44, fontweight='bold', pad=2)

# Horizontal legend below the figure (two rows)
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

# First row - Node colors (inhibition levels)
legend_elements_row1 = [
    Patch(facecolor='#d62728', edgecolor='black', linewidth=2, label='>50% (Strong)'),
    Patch(facecolor='#ff7f0e', edgecolor='black', linewidth=2, label='30-50% (Moderate)'),
    Patch(facecolor='#2ca02c', edgecolor='black', linewidth=2, label='<30% (Weak)')
]

# Second row - Edge colors (interaction strength)
legend_elements_row2 = [
    Line2D([0], [0], color='#d62728', linewidth=5, label='Strong interaction'),
    Line2D([0], [0], color='#ff7f0e', linewidth=4, label='Moderate interaction'),
    Line2D([0], [0], color='#1f77b4', linewidth=3, label='Weak interaction')
]

# Add legends below the figure - minimal gap
leg1 = ax.legend(handles=legend_elements_row1, loc='upper center',
          bbox_to_anchor=(0.5, 0.08), ncol=3, frameon=False,
          fontsize=28, title='Node Color (Inhibition %)', title_fontsize=30,
          handletextpad=0.5, columnspacing=2)
ax.add_artist(leg1)

leg2 = ax.legend(handles=legend_elements_row2, loc='upper center',
          bbox_to_anchor=(0.5, -0.01), ncol=3, frameon=False,
          fontsize=28, title='Edge Color (Avg Inhibition)', title_fontsize=30,
          handletextpad=0.5, columnspacing=2)

plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig9_network_connectome_IMPROVED.png',
           dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig9_network_connectome_IMPROVED.pdf',
           bbox_inches='tight', facecolor='white')
plt.close()

print("\n" + "="*80)
print("IMPROVED NETWORK VISUALIZATION COMPLETE")
print("="*80)
print(f"Saved to: analysis_results/figures/Fig9_network_connectome_IMPROVED.png/pdf")
print(f"Features:")
print(f"  - Node sizes: 1000-1800 (3-5x larger)")
print(f"  - Label font size: 13 (much bigger)")
print(f"  - Edge widths: 1.5-2.5 (more visible)")
print(f"  - Edge colors: Based on average inhibition")
print(f"  - Enhanced legend and annotations")
print("="*80)
