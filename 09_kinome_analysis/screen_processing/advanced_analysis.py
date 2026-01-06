#!/usr/bin/env python3
"""
Advanced Kinome Analysis: Network/Connectome and Correlation Analysis
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300
plt.rcParams['font.size'] = 18
plt.rcParams['axes.labelsize'] = 22
plt.rcParams['axes.titlesize'] = 24
plt.rcParams['xtick.labelsize'] = 16
plt.rcParams['ytick.labelsize'] = 16
plt.rcParams['legend.fontsize'] = 16
plt.rcParams['axes.linewidth'] = 2
plt.rcParams['xtick.major.width'] = 2
plt.rcParams['ytick.major.width'] = 2
plt.rcParams['lines.linewidth'] = 2.5

OUTPUT_DIR = Path('analysis_results')
(OUTPUT_DIR / 'figures').mkdir(exist_ok=True)

print("="*80)
print("ADVANCED KINOME ANALYSIS - NETWORK & CORRELATION")
print("="*80)

# Load data
df = pd.read_csv(OUTPUT_DIR / 'tables' / 'complete_kinome_results.csv')
pathway_map_df = pd.read_csv(OUTPUT_DIR / 'tables' / 'kinase_pathway_mapping.csv')

# ============================================================================
# 1. NETWORK/CONNECTOME VISUALIZATION
# ============================================================================
print("\n[1/5] Creating kinase interaction network...")

# Define known kinase-kinase interactions (simplified)
KINASE_INTERACTIONS = {
    'JAK3': ['STAT3', 'STAT5A', 'STAT5B', 'TYK2'],
    'JAK1': ['STAT3', 'STAT5A', 'STAT5B'],
    'TYK2': ['STAT3', 'JAK3'],
    'STAT3': ['JAK3', 'JAK1', 'SRC', 'ABL1'],
    'STAT5A': ['JAK3', 'PIK3CD'],
    'STAT5B': ['JAK3'],
    'PAK2': ['PAK1', 'RAC1', 'CDC42', 'MAPK1'],
    'PAK1': ['PAK2', 'MAPK1', 'AKT1'],
    'BRAF': ['MAP2K1', 'MAP2K2', 'RAF1'],
    'MAP2K1': ['MAPK1', 'MAPK3', 'BRAF'],
    'MAP2K2': ['MAPK1', 'MAPK3', 'BRAF'],
    'MAPK1': ['MAP2K1', 'MAP2K2', 'RSK1'],
    'MAPK3': ['MAP2K1', 'MAP2K2'],
    'PIK3CD': ['AKT1', 'AKT2', 'PDK1'],
    'AKT1': ['MTOR', 'PIK3CD', 'PDK1'],
    'AKT2': ['MTOR', 'PIK3CD'],
    'MTOR': ['AKT1', 'AKT2'],
    'ABL1': ['SRC', 'STAT3'],
    'SRC': ['ABL1', 'STAT3', 'FAK'],
    'PIM3': ['PIM1', 'PIM2'],
    'ALK': ['STAT3', 'MAPK1', 'PIK3CD'],
    'CHUK': ['IKBKB', 'NFKB1'],
    'PRKCE': ['PRKCD', 'PRKCB']
}

# Select top inhibited kinases for network
top_kinases = df.nsmallest(30, 'Percent Control')['Kinase'].tolist()

# Build edge list
edges = []
for kinase in top_kinases:
    if kinase in KINASE_INTERACTIONS:
        for target in KINASE_INTERACTIONS[kinase]:
            if target in top_kinases:
                inh_source = df[df['Kinase'] == kinase]['Inhibition_Percent'].values[0]
                inh_target = df[df['Kinase'] == target]['Inhibition_Percent'].values[0]
                edges.append({
                    'source': kinase,
                    'target': target,
                    'source_inh': inh_source,
                    'target_inh': inh_target
                })

# Create network visualization using matplotlib
fig, ax = plt.subplots(figsize=(20, 20))

# Circular layout
n_nodes = len(top_kinases)
angles = np.linspace(0, 2*np.pi, n_nodes, endpoint=False)
radius = 6

positions = {}
for i, kinase in enumerate(top_kinases):
    x = radius * np.cos(angles[i])
    y = radius * np.sin(angles[i])
    positions[kinase] = (x, y)

# Draw edges
for edge in edges:
    x1, y1 = positions[edge['source']]
    x2, y2 = positions[edge['target']]
    ax.plot([x1, x2], [y1, y2], 'gray', alpha=0.4, linewidth=2, zorder=1)

# Draw nodes
for kinase in top_kinases:
    x, y = positions[kinase]
    inh = df[df['Kinase'] == kinase]['Inhibition_Percent'].values[0]

    # Color by inhibition - MUCH larger sizes
    if inh > 50:
        color = '#d62728'
        size = 1800
    elif inh > 30:
        color = '#ff7f0e'
        size = 1400
    else:
        color = '#2ca02c'
        size = 1000

    ax.scatter(x, y, s=size, c=color, edgecolors='black', linewidth=2.5, zorder=3, alpha=0.85)
    ax.text(x, y, kinase, fontsize=14, ha='center', va='center', fontweight='bold', zorder=4, color='white')

# Annotate key pathways around the circle
pathway_labels = {
    'JAK/STAT': 0,
    'PAK': 60,
    'MAPK': 120,
    'PI3K/AKT': 180,
    'RTK': 240,
    'Other': 300
}
for label, angle_deg in pathway_labels.items():
    angle_rad = np.radians(angle_deg)
    x = (radius + 2) * np.cos(angle_rad)
    y = (radius + 2) * np.sin(angle_rad)
    ax.text(x, y, label, fontsize=18, ha='center', va='center',
            bbox=dict(boxstyle='round,pad=0.6', facecolor='lightgray', alpha=0.85, edgecolor='black', linewidth=2),
            fontweight='bold')

ax.set_xlim(-10, 10)
ax.set_ylim(-10, 10)
ax.set_aspect('equal')
ax.axis('off')
ax.set_title('Kinase Interaction Network: Top 30 IQDMA Targets', fontsize=26, fontweight='bold', pad=25)

# Legend
from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor='#d62728', edgecolor='black', linewidth=2, label='>50% inhibition'),
    Patch(facecolor='#ff7f0e', edgecolor='black', linewidth=2, label='30-50% inhibition'),
    Patch(facecolor='#2ca02c', edgecolor='black', linewidth=2, label='<30% inhibition')
]
ax.legend(handles=legend_elements, loc='upper left', frameon=True, fontsize=16, fancybox=True, shadow=True)

plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig9_network_connectome.png', dpi=300, bbox_inches='tight')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig9_network_connectome.pdf', bbox_inches='tight')
plt.close()

print(f"  Network created with {len(top_kinases)} nodes and {len(edges)} edges")

# ============================================================================
# 2. PATHWAY CROSSTALK ANALYSIS
# ============================================================================
print("\n[2/5] Analyzing pathway crosstalk...")

# Identify kinases belonging to multiple pathways
multi_pathway = pathway_map_df[pathway_map_df['Num_Pathways'] > 1].sort_values('Num_Pathways', ascending=False)

fig, ax = plt.subplots(figsize=(14, 10))
top_multi = multi_pathway.head(15).iloc[::-1]
colors = plt.cm.viridis(top_multi['Num_Pathways'] / top_multi['Num_Pathways'].max())

bars = ax.barh(range(len(top_multi)), top_multi['Inhibition_Percent'],
               color=colors, edgecolor='black', linewidth=2)

# Add labels
for i, (_, row) in enumerate(top_multi.iterrows()):
    ax.text(row['Inhibition_Percent'] + 1, i, f"{row['Inhibition_Percent']:.0f}%",
            va='center', fontsize=16, fontweight='bold')
    ax.text(3, i, f"({row['Num_Pathways']} pathways)",
            va='center', fontsize=14, color='white', fontweight='bold')

ax.set_yticks(range(len(top_multi)))
ax.set_yticklabels(top_multi['Kinase'], fontweight='bold', fontsize=16)
ax.set_xlabel('IQDMA-Induced Inhibition (%)', fontsize=22, fontweight='bold')
ax.set_title('Multi-Pathway Kinases: Crosstalk Nodes Inhibited by IQDMA', fontsize=24, fontweight='bold', pad=20)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig10_pathway_crosstalk.png', dpi=300, bbox_inches='tight')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig10_pathway_crosstalk.pdf', bbox_inches='tight')
plt.close()

# ============================================================================
# 3. DOSE-RESPONSE SUMMARY (SINGLE DOSE BUT SHOW CONTEXT)
# ============================================================================
print("\n[3/5] Creating inhibition distribution analysis...")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18, 7))

# Histogram
ax1.hist(df['Inhibition_Percent'], bins=20, color='#3498db', edgecolor='black', alpha=0.7, linewidth=1.5)
ax1.axvline(df['Inhibition_Percent'].mean(), color='red', linestyle='--', linewidth=3, label=f'Mean: {df["Inhibition_Percent"].mean():.1f}%')
ax1.axvline(df['Inhibition_Percent'].median(), color='orange', linestyle='--', linewidth=3, label=f'Median: {df["Inhibition_Percent"].median():.1f}%')
ax1.set_xlabel('Inhibition (%)', fontsize=22, fontweight='bold')
ax1.set_ylabel('Number of Kinases', fontsize=22, fontweight='bold')
ax1.set_title('Distribution of IQDMA Inhibition (10 μM)', fontsize=22, fontweight='bold')
ax1.legend(frameon=True, fontsize=16, fancybox=True, shadow=True)
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)
ax1.tick_params(axis='both', labelsize=16)

# Cumulative distribution
sorted_inh = np.sort(df['Inhibition_Percent'])
cumulative = np.arange(1, len(sorted_inh) + 1) / len(sorted_inh) * 100
ax2.plot(sorted_inh, cumulative, linewidth=3, color='#e74c3c')
ax2.axhline(50, color='gray', linestyle='--', alpha=0.5, linewidth=2)
ax2.axvline(30, color='orange', linestyle='--', alpha=0.5, linewidth=2.5, label='30% threshold')
ax2.axvline(50, color='red', linestyle='--', alpha=0.5, linewidth=2.5, label='50% threshold')
ax2.set_xlabel('Inhibition (%)', fontsize=22, fontweight='bold')
ax2.set_ylabel('Cumulative % of Kinases', fontsize=22, fontweight='bold')
ax2.set_title('Cumulative Distribution of Inhibition', fontsize=22, fontweight='bold')
ax2.legend(frameon=True, fontsize=16, fancybox=True, shadow=True)
ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)
ax2.tick_params(axis='both', labelsize=16)
ax2.grid(alpha=0.3, linewidth=1.5)

plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig11_inhibition_distribution.png', dpi=300, bbox_inches='tight')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig11_inhibition_distribution.pdf', bbox_inches='tight')
plt.close()

# ============================================================================
# 4. KEY TARGETS COMPARISON PLOT
# ============================================================================
print("\n[4/5] Creating key therapeutic targets comparison...")

# Focus on clinically relevant kinases in CTCL
clinical_kinases = ['JAK3', 'STAT3', 'STAT5A', 'STAT5B', 'PAK2', 'PAK1', 'BRAF',
                    'MAP2K1', 'AKT1', 'PIK3CD', 'SRC', 'ABL1', 'PIM3', 'ALK']

clinical_df = df[df['Kinase'].isin(clinical_kinases)].copy()
clinical_df = clinical_df.sort_values('Inhibition_Percent', ascending=False)

fig, ax = plt.subplots(figsize=(12, 10))

# Define therapeutic relevance categories
therapeutic_categories = {
    'JAK3': 'FDA-Approved Target (CTCL)',
    'STAT3': 'Clinical Development',
    'STAT5A': 'Clinical Development',
    'STAT5B': 'Clinical Development',
    'PAK2': 'Preclinical (CTCL)',
    'PAK1': 'Preclinical (CTCL)',
    'BRAF': 'FDA-Approved (Other)',
    'MAP2K1': 'FDA-Approved (Other)',
    'AKT1': 'Clinical Development',
    'PIK3CD': 'FDA-Approved (Lymphoma)',
    'SRC': 'Clinical Development',
    'ABL1': 'FDA-Approved (Leukemia)',
    'PIM3': 'Preclinical',
    'ALK': 'FDA-Approved (Other)'
}

category_colors = {
    'FDA-Approved Target (CTCL)': '#e74c3c',
    'Clinical Development': '#f39c12',
    'Preclinical (CTCL)': '#3498db',
    'FDA-Approved (Other)': '#9b59b6',
    'FDA-Approved (Lymphoma)': '#e67e22',
    'FDA-Approved (Leukemia)': '#1abc9c',
    'Preclinical': '#95a5a6'
}

colors = [category_colors[therapeutic_categories.get(k, 'Preclinical')] for k in clinical_df['Kinase']]

clinical_df_plot = clinical_df.iloc[::-1]
colors_rev = colors[::-1]

bars = ax.barh(range(len(clinical_df_plot)), clinical_df_plot['Inhibition_Percent'],
               color=colors_rev, edgecolor='black', linewidth=2)

# Add value labels
for i, (_, row) in enumerate(clinical_df_plot.iterrows()):
    ax.text(row['Inhibition_Percent'] + 1.5, i, f"{row['Inhibition_Percent']:.0f}%",
            va='center', fontsize=16, fontweight='bold')

ax.set_yticks(range(len(clinical_df_plot)))
ax.set_yticklabels(clinical_df_plot['Kinase'], fontweight='bold', fontsize=16)
ax.set_xlabel('IQDMA-Induced Inhibition (%)', fontsize=22, fontweight='bold')
ax.set_title('Clinically Relevant Kinases: IQDMA Inhibition Profile', fontsize=24, fontweight='bold', pad=20)
ax.axvline(x=50, color='red', linestyle='--', linewidth=2.5, alpha=0.6, label='50% threshold')
ax.set_xlim(0, 85)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# Legend
from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor='#e74c3c', edgecolor='black', linewidth=2, label='FDA Target (CTCL)'),
    Patch(facecolor='#f39c12', edgecolor='black', linewidth=2, label='Clinical Development'),
    Patch(facecolor='#3498db', edgecolor='black', linewidth=2, label='Preclinical (CTCL)'),
    Patch(facecolor='#9b59b6', edgecolor='black', linewidth=2, label='FDA (Other Cancer)')
]
ax.legend(handles=legend_elements, loc='lower right', frameon=True, fontsize=16, fancybox=True, shadow=True)
plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig12_clinical_targets.png', dpi=300, bbox_inches='tight')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig12_clinical_targets.pdf', bbox_inches='tight')
plt.close()

# ============================================================================
# 5. COMPARATIVE PATHWAY RADAR PLOT
# ============================================================================
print("\n[5/5] Creating pathway comparison radar plot...")

pathway_enrichment = pd.read_csv(OUTPUT_DIR / 'tables' / 'pathway_enrichment.csv')
top_pathways = pathway_enrichment.head(8)

# Radar plot
fig, ax = plt.subplots(figsize=(12, 12), subplot_kw=dict(projection='polar'))

angles = np.linspace(0, 2*np.pi, len(top_pathways), endpoint=False).tolist()
values = top_pathways['Mean_Inhibition'].tolist()

# Close the plot
angles += angles[:1]
values += values[:1]

ax.plot(angles, values, 'o-', linewidth=3, color='#e74c3c', markersize=12)
ax.fill(angles, values, alpha=0.25, color='#e74c3c')

ax.set_xticks(angles[:-1])
ax.set_xticklabels(top_pathways['Pathway'], fontsize=16, fontweight='bold')
ax.set_ylim(0, max(values) * 1.2)
ax.set_title('Pathway-Level IQDMA Inhibition Profile', fontweight='bold', pad=25, fontsize=24)
ax.grid(True, alpha=0.3, linewidth=1.5)
ax.tick_params(axis='y', labelsize=14)

# Add value labels
for angle, value, pathway in zip(angles[:-1], values[:-1], top_pathways['Pathway']):
    ax.text(angle, value + 3, f'{value:.1f}%', ha='center', va='center',
            fontsize=14, fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.4', facecolor='white', alpha=0.9, edgecolor='black', linewidth=1.5))

plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig13_pathway_radar.png', dpi=300, bbox_inches='tight')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig13_pathway_radar.pdf', bbox_inches='tight')
plt.close()

# ============================================================================
# SAVE MULTI-PATHWAY KINASES TABLE
# ============================================================================
multi_pathway.to_csv(OUTPUT_DIR / 'tables' / 'multi_pathway_kinases.csv', index=False)

# Create clinical annotations table
clinical_annotations = []
for _, row in clinical_df.iterrows():
    clinical_annotations.append({
        'Kinase': row['Kinase'],
        'Inhibition_Percent': row['Inhibition_Percent'],
        'Therapeutic_Status': therapeutic_categories.get(row['Kinase'], 'Preclinical'),
        'CTCL_Relevance': 'High' if 'CTCL' in therapeutic_categories.get(row['Kinase'], '') else 'Moderate'
    })

clinical_table = pd.DataFrame(clinical_annotations).sort_values('Inhibition_Percent', ascending=False)
clinical_table.to_csv(OUTPUT_DIR / 'tables' / 'clinical_targets_annotation.csv', index=False)

print("\n" + "="*80)
print("ADVANCED ANALYSIS COMPLETE")
print("="*80)
print(f"\nAdditional figures generated: 5")
print(f"Additional tables generated: 2")
print(f"Total network edges: {len(edges)}")
print(f"Multi-pathway kinases identified: {len(multi_pathway)}")
print("="*80)
