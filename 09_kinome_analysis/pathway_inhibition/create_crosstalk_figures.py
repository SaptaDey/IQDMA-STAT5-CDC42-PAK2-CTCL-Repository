#!/usr/bin/env python3
"""
Create Proper Pathway Crosstalk Visualizations
Shows how pathways are connected through shared kinases
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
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

print("="*80)
print("CREATING PATHWAY CROSSTALK VISUALIZATIONS")
print("="*80)

# Load crosstalk data
crosstalk_df = pd.read_csv(OUTPUT_DIR / 'tables' / 'pathway_crosstalk_kinases.csv')
connections_df = pd.read_csv(OUTPUT_DIR / 'tables' / 'pathway_pathway_connections.csv')

# ============================================================================
# FIGURE 1: PATHWAY NETWORK (Pathways as nodes, connections as edges)
# ============================================================================
print("\n[1/3] Creating pathway connection network...")

# Get major pathways
major_pathways = ['JAK/STAT', 'PAK', 'MAPK/ERK', 'PI3K/AKT/mTOR', 'RTK', 'SRC Family']

# Filter connections to major pathways
major_connections = connections_df[
    connections_df['Pathway_1'].isin(major_pathways) &
    connections_df['Pathway_2'].isin(major_pathways)
]

fig, ax = plt.subplots(figsize=(20, 20))

# Position pathways in a circle
n_pathways = len(major_pathways)
angles = np.linspace(0, 2*np.pi, n_pathways, endpoint=False)
radius = 6

pathway_positions = {}
for i, pathway in enumerate(major_pathways):
    x = radius * np.cos(angles[i])
    y = radius * np.sin(angles[i])
    pathway_positions[pathway] = (x, y)

# Draw connections (edges)
for _, conn in major_connections.iterrows():
    p1, p2 = conn['Pathway_1'], conn['Pathway_2']
    if p1 in pathway_positions and p2 in pathway_positions:
        x1, y1 = pathway_positions[p1]
        x2, y2 = pathway_positions[p2]

        # Edge thickness based on number of connecting kinases
        width = 3 + conn['Num_Connections'] * 2.5

        # Edge color based on mean inhibition
        mean_inh = conn['Mean_Inhibition']
        if mean_inh > 45:
            color = '#d62728'
            alpha = 0.75
        elif mean_inh > 35:
            color = '#ff7f0e'
            alpha = 0.65
        else:
            color = '#1f77b4'
            alpha = 0.55

        # Draw curved edge
        ax.plot([x1, x2], [y1, y2], color=color, linewidth=width,
               alpha=alpha, zorder=1, solid_capstyle='round')

        # Label the connection at midpoint - larger fonts for 1/4 A4 readability
        mid_x, mid_y = (x1 + x2) / 2, (y1 + y2) / 2
        kinases = conn['Connecting_Kinases'].split(', ')[:3]  # Top 3
        label = '\n'.join(kinases)
        ax.text(mid_x, mid_y, label, fontsize=14, ha='center', va='center',
               bbox=dict(boxstyle='round,pad=0.5', facecolor='white',
                        edgecolor=color, linewidth=2.5, alpha=0.92),
               fontweight='bold', zorder=2)

# Draw pathway nodes
pathway_colors = {
    'JAK/STAT': '#e74c3c',
    'PAK': '#3498db',
    'MAPK/ERK': '#2ecc71',
    'PI3K/AKT/mTOR': '#f39c12',
    'RTK': '#9b59b6',
    'SRC Family': '#1abc9c'
}

for pathway, (x, y) in pathway_positions.items():
    color = pathway_colors.get(pathway, '#95a5a6')

    # Draw large node
    circle = plt.Circle((x, y), 1.0, color=color, ec='black', linewidth=5, zorder=3)
    ax.add_patch(circle)

    # Add pathway label - larger font for 1/4 A4 readability
    ax.text(x, y, pathway, fontsize=20, ha='center', va='center',
           fontweight='bold', color='white', zorder=4)

ax.set_xlim(-9, 9)
ax.set_ylim(-9, 9)
ax.set_aspect('equal')
ax.axis('off')
ax.set_title('Pathway Crosstalk Network: IQDMA-Targeted Kinases Bridging Signaling Pathways',
            fontsize=26, fontweight='bold', pad=25)

# Legend
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0], [0], color='#d62728', linewidth=8, label='Strong crosstalk (>45% avg inhibition)'),
    Line2D([0], [0], color='#ff7f0e', linewidth=6, label='Moderate crosstalk (35-45%)'),
    Line2D([0], [0], color='#1f77b4', linewidth=5, label='Weak crosstalk (<35%)'),
    Line2D([0], [0], marker='o', color='w', markerfacecolor='gray', markersize=20,
           markeredgecolor='black', markeredgewidth=3, label='Signaling Pathway', linestyle='None')
]
ax.legend(handles=legend_elements, loc='upper left', frameon=True, fontsize=18,
         title='Pathway Connections', title_fontsize=20, fancybox=True,
         shadow=True, edgecolor='black', framealpha=0.95)

# Add annotation
annotation = "Edge thickness = number of shared kinases\nEdge labels = connecting kinases\nNode size indicates pathway importance"
ax.text(-8.5, -8.5, annotation, fontsize=16, ha='left', va='bottom',
       bbox=dict(boxstyle='round,pad=0.7', facecolor='lightyellow',
                alpha=0.92, edgecolor='black', linewidth=2.5))

plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig10A_pathway_network_crosstalk.png',
           dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig10A_pathway_network_crosstalk.pdf',
           bbox_inches='tight', facecolor='white')
plt.close()

print(f"  Saved: Fig10A_pathway_network_crosstalk")

# ============================================================================
# FIGURE 2: CROSSTALK KINASES BAR PLOT
# ============================================================================
print("\n[2/3] Creating crosstalk kinases bar plot...")

top_crosstalk = crosstalk_df.head(15).iloc[::-1]

# EXTRA LARGE figure for 1/4 A4 readability with no overlaps
fig, ax = plt.subplots(figsize=(22, 16))

# Color by number of pathways
colors_map = {2: '#3498db', 3: '#f39c12', 4: '#e74c3c'}
colors = [colors_map.get(n, '#95a5a6') for n in top_crosstalk['Num_Pathways']]

bars = ax.barh(range(len(top_crosstalk)), top_crosstalk['Inhibition_Percent'],
              color=colors, edgecolor='black', linewidth=3.5, height=0.75)

# Add labels - EXTRA LARGE fonts for 1/4 A4 readability
for i, (_, row) in enumerate(top_crosstalk.iterrows()):
    # Inhibition percentage - positioned outside bars
    ax.text(row['Inhibition_Percent'] + 2.5, i, f"{row['Inhibition_Percent']:.0f}%",
           va='center', fontsize=24, fontweight='bold')

    # Pathway connections (wrapped for readability) - positioned inside bars
    pathways_text = row['Pathways_Str']
    if len(pathways_text) > 35:
        # Split long pathway strings
        parts = pathways_text.split(' ↔ ')
        pathways_text = ' ↔\n'.join(parts)

    ax.text(4, i, pathways_text, va='center', ha='left', fontsize=16,
           bbox=dict(boxstyle='round,pad=0.5', facecolor='white',
                    edgecolor='gray', linewidth=2, alpha=0.95))

ax.set_yticks(range(len(top_crosstalk)))
ax.set_yticklabels(top_crosstalk['Kinase'], fontweight='bold', fontsize=24)
ax.set_xlabel('IQDMA-Induced Inhibition (%)', fontweight='bold', fontsize=28)
ax.set_title('Multi-Pathway Kinases: Crosstalk Hubs Targeted by IQDMA',
            fontweight='bold', pad=25, fontsize=32)
ax.axvline(x=50, color='red', linestyle='--', linewidth=3.5, alpha=0.7, label='50% threshold')
ax.axvline(x=30, color='orange', linestyle='--', linewidth=3.5, alpha=0.7, label='30% threshold')
ax.tick_params(axis='x', labelsize=20)

# Legend - larger fonts
from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor='#e74c3c', edgecolor='black', linewidth=3, label='4 pathways (super-hub)'),
    Patch(facecolor='#f39c12', edgecolor='black', linewidth=3, label='3 pathways (major hub)'),
    Patch(facecolor='#3498db', edgecolor='black', linewidth=3, label='2 pathways (connector)'),
    Line2D([0], [0], color='red', linewidth=3.5, linestyle='--', label='50% threshold'),
    Line2D([0], [0], color='orange', linewidth=3.5, linestyle='--', label='30% threshold')
]
ax.legend(handles=legend_elements, loc='lower right', frameon=True, fontsize=22,
         fancybox=True, shadow=True, edgecolor='black', framealpha=0.95)

ax.set_xlim(0, 90)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(axis='x', alpha=0.3, linestyle='--', linewidth=1.5)

plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig10B_crosstalk_kinases.png',
           dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig10B_crosstalk_kinases.pdf',
           bbox_inches='tight', facecolor='white')
plt.close()

print(f"  Saved: Fig10B_crosstalk_kinases")

# ============================================================================
# FIGURE 3: PATHWAY CONNECTION MATRIX
# ============================================================================
print("\n[3/3] Creating pathway connection matrix...")

# Create matrix of pathway connections
pathways = ['JAK/STAT', 'PAK', 'MAPK/ERK', 'PI3K/AKT/mTOR', 'RTK', 'SRC Family', 'IKK/NF-κB', 'Cell Cycle']
n = len(pathways)
connection_matrix = np.zeros((n, n))
kinase_labels = [['' for _ in range(n)] for _ in range(n)]

for _, conn in connections_df.iterrows():
    try:
        i = pathways.index(conn['Pathway_1'])
        j = pathways.index(conn['Pathway_2'])

        # Symmetric matrix
        connection_matrix[i, j] = conn['Mean_Inhibition']
        connection_matrix[j, i] = conn['Mean_Inhibition']

        # Store kinase labels
        kinases = conn['Connecting_Kinases'].split(', ')[:2]
        label = '\n'.join(kinases)
        kinase_labels[i][j] = label
        kinase_labels[j][i] = label
    except ValueError:
        continue

fig, ax = plt.subplots(figsize=(18, 16))

# Plot heatmap
im = ax.imshow(connection_matrix, cmap='YlOrRd', aspect='auto', vmin=0, vmax=50)

# Add text annotations - larger fonts for 1/4 A4 readability
for i in range(n):
    for j in range(n):
        if i != j and connection_matrix[i, j] > 0:
            text_color = 'white' if connection_matrix[i, j] > 35 else 'black'
            ax.text(j, i, f'{connection_matrix[i, j]:.0f}%\n{kinase_labels[i][j]}',
                   ha='center', va='center', fontsize=14, fontweight='bold',
                   color=text_color)
        elif i == j:
            ax.text(j, i, pathways[i].split('/')[0], ha='center', va='center',
                   fontsize=16, fontweight='bold', style='italic', color='gray')

# Set ticks and labels
ax.set_xticks(range(n))
ax.set_yticks(range(n))
ax.set_xticklabels(pathways, rotation=45, ha='right', fontsize=18, fontweight='bold')
ax.set_yticklabels(pathways, fontsize=18, fontweight='bold')

# Add colorbar
cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
cbar.set_label('Mean Inhibition of Connecting Kinases (%)', fontsize=18, fontweight='bold')
cbar.ax.tick_params(labelsize=16)

ax.set_title('Pathway Crosstalk Matrix: IQDMA Inhibition of Shared Kinases',
            fontsize=26, fontweight='bold', pad=25)

# Add grid
for i in range(n + 1):
    ax.axhline(i - 0.5, color='white', linewidth=3)
    ax.axvline(i - 0.5, color='white', linewidth=3)

plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig10C_crosstalk_matrix.png',
           dpi=300, bbox_inches='tight', facecolor='white')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig10C_crosstalk_matrix.pdf',
           bbox_inches='tight', facecolor='white')
plt.close()

print(f"  Saved: Fig10C_crosstalk_matrix")

print("\n" + "="*80)
print("PATHWAY CROSSTALK FIGURES COMPLETE")
print("="*80)
print("""
Three complementary visualizations created:

1. Fig10A - Pathway Network: Shows pathways as nodes with connections
   - Edge thickness = number of shared kinases
   - Edge color = mean inhibition strength
   - Labels show connecting kinases

2. Fig10B - Crosstalk Kinases: Bar plot of multi-pathway kinases
   - Color-coded by number of pathways (2, 3, or 4)
   - Shows which pathways each kinase connects
   - Sorted by inhibition strength

3. Fig10C - Connection Matrix: Heatmap of pathway-pathway crosstalk
   - Shows mean inhibition of kinases connecting each pathway pair
   - Kinase names shown in each cell
   - Symmetric matrix visualization
""")
print("="*80)
