#!/usr/bin/env python3
"""
AGENT 3: VISUALIZATION AGENT
Multi-Agent Coordinator: Generate publication-quality figures for kinome screen analysis
Purpose: Create comprehensive visualizations for manuscript rebuttal
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# Configuration
OUTPUT_DIR = "/mnt/storage_1t/rebuttal_iqdma/kinomescreen_raw_data_iqdma/analysis_results"
DATA_FILE = f"{OUTPUT_DIR}/data/cleaned_kinome_data.csv"

# Create output directories
Path(f"{OUTPUT_DIR}/figures").mkdir(parents=True, exist_ok=True)
Path(f"{OUTPUT_DIR}/figures/png").mkdir(parents=True, exist_ok=True)
Path(f"{OUTPUT_DIR}/figures/pdf").mkdir(parents=True, exist_ok=True)

# Set publication-quality plotting parameters
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300
plt.rcParams['font.size'] = 10
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['axes.linewidth'] = 1.5
plt.rcParams['xtick.major.width'] = 1.5
plt.rcParams['ytick.major.width'] = 1.5

# Color schemes
COLORS = {
    'strong': '#d62728',      # Red - strong inhibition
    'moderate': '#ff7f0e',    # Orange - moderate
    'mild': '#2ca02c',        # Green - mild
    'minimal': '#1f77b4',     # Blue - minimal
    'PAK': '#e74c3c',
    'MAPK': '#3498db',
    'PI3K': '#2ecc71',
    'JAK': '#9b59b6',
    'PIM': '#f39c12',
    'other': '#95a5a6'
}

print("=" * 80)
print("AGENT 3: VISUALIZATION - PUBLICATION-QUALITY FIGURE GENERATION")
print("=" * 80)

# Load data
print(f"\n[1/8] Loading processed data...")
df = pd.read_csv(DATA_FILE)
gene_col = 'DiscoveRx Gene Symbol' if 'DiscoveRx Gene Symbol' in df.columns else 'Entrez Gene Symbol'
print(f"   ✓ Loaded {len(df)} kinases")

# ============================================================================
# FIGURE 1: Ranked Waterfall Plot of All Kinases
# ============================================================================
print(f"\n[2/8] Creating Figure 1: Ranked waterfall plot...")

fig, ax = plt.subplots(figsize=(16, 8))

# Assign colors based on inhibition levels
colors = []
for inh in df['Inhibition_Percent']:
    if inh >= 50:
        colors.append(COLORS['strong'])
    elif inh >= 30:
        colors.append(COLORS['moderate'])
    elif inh >= 20:
        colors.append(COLORS['mild'])
    else:
        colors.append(COLORS['minimal'])

x_pos = np.arange(len(df))
bars = ax.bar(x_pos, df['Inhibition_Percent'], color=colors, edgecolor='black', linewidth=0.5)

# Add horizontal threshold lines
ax.axhline(y=50, color='red', linestyle='--', linewidth=2, alpha=0.7, label='Strong inhibition (50%)')
ax.axhline(y=30, color='orange', linestyle='--', linewidth=1.5, alpha=0.7, label='Moderate inhibition (30%)')
ax.axhline(y=20, color='green', linestyle='--', linewidth=1, alpha=0.7, label='Mild inhibition (20%)')

# Annotate top hits
top_n = 10
for i in range(top_n):
    gene = df.iloc[i][gene_col]
    inh = df.iloc[i]['Inhibition_Percent']
    ax.text(i, inh + 2, gene, rotation=90, ha='center', va='bottom', fontsize=9, fontweight='bold')

ax.set_xlabel('Kinases (Ranked by Inhibition)', fontsize=14, fontweight='bold')
ax.set_ylabel('Inhibition (%)', fontsize=14, fontweight='bold')
ax.set_title('IQDMA Kinome Screen: Ranked Kinase Inhibition at 10 μM', fontsize=16, fontweight='bold', pad=20)
ax.set_xlim(-1, len(df))
ax.set_ylim(-5, max(df['Inhibition_Percent']) + 10)
ax.legend(loc='upper right', fontsize=10, frameon=True, fancybox=True, shadow=True)
ax.grid(axis='y', alpha=0.3, linestyle='--')

plt.tight_layout()
plt.savefig(f"{OUTPUT_DIR}/figures/png/fig1_kinase_waterfall_plot.png", dpi=300, bbox_inches='tight')
plt.savefig(f"{OUTPUT_DIR}/figures/pdf/fig1_kinase_waterfall_plot.pdf", bbox_inches='tight')
plt.close()
print(f"   ✓ Figure 1 saved")

# ============================================================================
# FIGURE 2: Scatter Plot with Annotation
# ============================================================================
print(f"\n[3/8] Creating Figure 2: Scatter plot with top hits annotated...")

fig, ax = plt.subplots(figsize=(12, 10))

# Scatter plot
scatter = ax.scatter(range(len(df)), df['Inhibition_Percent'],
                    c=colors, s=80, alpha=0.7, edgecolors='black', linewidth=0.5)

# Annotate top 15 hits
top_n = 15
for i in range(top_n):
    gene = df.iloc[i][gene_col]
    inh = df.iloc[i]['Inhibition_Percent']
    ax.annotate(gene, (i, inh), xytext=(5, 5), textcoords='offset points',
               fontsize=9, fontweight='bold',
               bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', alpha=0.7),
               arrowprops=dict(arrowstyle='->', connectionstyle='arc3,rad=0', lw=1))

# Threshold lines
ax.axhline(y=50, color='red', linestyle='--', linewidth=2, alpha=0.7, label='Strong (50%)')
ax.axhline(y=30, color='orange', linestyle='--', linewidth=1.5, alpha=0.7, label='Moderate (30%)')
ax.axhline(y=20, color='green', linestyle='--', linewidth=1, alpha=0.7, label='Mild (20%)')

ax.set_xlabel('Kinase Rank', fontsize=14, fontweight='bold')
ax.set_ylabel('Inhibition (%)', fontsize=14, fontweight='bold')
ax.set_title('IQDMA Kinome Screen: Top Inhibited Kinases', fontsize=16, fontweight='bold', pad=20)
ax.legend(loc='upper right', fontsize=10)
ax.grid(True, alpha=0.3, linestyle='--')

plt.tight_layout()
plt.savefig(f"{OUTPUT_DIR}/figures/png/fig2_scatter_plot_annotated.png", dpi=300, bbox_inches='tight')
plt.savefig(f"{OUTPUT_DIR}/figures/pdf/fig2_scatter_plot_annotated.pdf", bbox_inches='tight')
plt.close()
print(f"   ✓ Figure 2 saved")

# ============================================================================
# FIGURE 3: Heatmap of Kinases Grouped by Pathway
# ============================================================================
print(f"\n[3/8] Creating Figure 3: Pathway-grouped heatmap...")

# Load pathway mapping
pathway_file = f"{OUTPUT_DIR}/tables/pathway_kinase_mapping.csv"
if Path(pathway_file).exists():
    pathway_df = pd.read_csv(pathway_file)

    # Focus on priority pathways
    priority_pathways = ['PAK Signaling', 'Mapk Erk Signaling', 'Pi3K Akt Mtor Signaling', 'Jak Stat Signaling']
    pathway_subset = pathway_df[pathway_df['Pathway'].isin(priority_pathways)].copy()

    # Create pivot table for heatmap
    pivot_data = pathway_subset.pivot_table(
        index='Kinase',
        columns='Pathway',
        values='Inhibition_Percent',
        fill_value=0
    )

    fig, ax = plt.subplots(figsize=(12, max(8, len(pivot_data) * 0.4)))
    sns.heatmap(pivot_data, annot=True, fmt='.1f', cmap='RdYlGn_r',
               cbar_kws={'label': 'Inhibition (%)'},
               linewidths=0.5, linecolor='gray',
               vmin=0, vmax=100, ax=ax)

    ax.set_xlabel('Signaling Pathway', fontsize=12, fontweight='bold')
    ax.set_ylabel('Kinase', fontsize=12, fontweight='bold')
    ax.set_title('IQDMA Effects on Key Signaling Pathways', fontsize=14, fontweight='bold', pad=20)

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/figures/png/fig3_pathway_heatmap.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{OUTPUT_DIR}/figures/pdf/fig3_pathway_heatmap.pdf", bbox_inches='tight')
    plt.close()
    print(f"   ✓ Figure 3 saved")
else:
    print(f"   ⚠ Pathway mapping file not found, skipping heatmap")

# ============================================================================
# FIGURE 4-7: Pathway-Specific Bar Plots
# ============================================================================
print(f"\n[4/8] Creating Figures 4-7: Pathway-specific plots...")

priority_pathways = {
    'PAK_signaling': ('PAK Signaling', COLORS['PAK']),
    'MAPK_ERK_signaling': ('MAPK/ERK Signaling', COLORS['MAPK']),
    'PI3K_AKT_mTOR_signaling': ('PI3K/AKT/mTOR Signaling', COLORS['PI3K']),
    'JAK_STAT_signaling': ('JAK/STAT Signaling', COLORS['JAK'])
}

fig_num = 4
for pathway_key, (pathway_name, color) in priority_pathways.items():
    pathway_file = f"{OUTPUT_DIR}/tables/pathway_{pathway_key.lower()}.csv"

    if Path(pathway_file).exists():
        pathway_data = pd.read_csv(pathway_file)

        fig, ax = plt.subplots(figsize=(10, max(6, len(pathway_data) * 0.4)))

        y_pos = np.arange(len(pathway_data))
        bars = ax.barh(y_pos, pathway_data['Inhibition_Percent'],
                      color=color, edgecolor='black', linewidth=1.5, alpha=0.8)

        ax.set_yticks(y_pos)
        ax.set_yticklabels(pathway_data['Gene_Symbol'], fontsize=10)
        ax.set_xlabel('Inhibition (%)', fontsize=12, fontweight='bold')
        ax.set_ylabel('Kinase', fontsize=12, fontweight='bold')
        ax.set_title(f'IQDMA Effects on {pathway_name}', fontsize=14, fontweight='bold', pad=20)

        # Add threshold line
        ax.axvline(x=50, color='red', linestyle='--', linewidth=2, alpha=0.7, label='Strong inhibition')
        ax.axvline(x=30, color='orange', linestyle='--', linewidth=1.5, alpha=0.7, label='Moderate inhibition')

        ax.legend(loc='lower right', fontsize=9)
        ax.grid(axis='x', alpha=0.3, linestyle='--')
        ax.set_xlim(0, max(pathway_data['Inhibition_Percent']) + 10)

        plt.tight_layout()
        plt.savefig(f"{OUTPUT_DIR}/figures/png/fig{fig_num}_{pathway_key.lower()}.png", dpi=300, bbox_inches='tight')
        plt.savefig(f"{OUTPUT_DIR}/figures/pdf/fig{fig_num}_{pathway_key.lower()}.pdf", bbox_inches='tight')
        plt.close()
        print(f"   ✓ Figure {fig_num} saved: {pathway_name}")
        fig_num += 1

# ============================================================================
# FIGURE 8: Top 20 Kinases Bar Chart
# ============================================================================
print(f"\n[5/8] Creating Figure 8: Top 20 kinases bar chart...")

top_20 = df.head(20).copy()

fig, ax = plt.subplots(figsize=(12, 10))

# Color-code by pathway family
bar_colors = []
for gene in top_20[gene_col]:
    gene_upper = gene.upper()
    if 'PAK' in gene_upper:
        bar_colors.append(COLORS['PAK'])
    elif any(x in gene_upper for x in ['BRAF', 'RAF', 'MAP', 'MEK', 'ERK']):
        bar_colors.append(COLORS['MAPK'])
    elif any(x in gene_upper for x in ['PI3K', 'AKT', 'MTOR']):
        bar_colors.append(COLORS['PI3K'])
    elif any(x in gene_upper for x in ['JAK', 'TYK', 'STAT']):
        bar_colors.append(COLORS['JAK'])
    elif 'PIM' in gene_upper:
        bar_colors.append(COLORS['PIM'])
    else:
        bar_colors.append(COLORS['other'])

y_pos = np.arange(len(top_20))
bars = ax.barh(y_pos, top_20['Inhibition_Percent'],
              color=bar_colors, edgecolor='black', linewidth=1.5, alpha=0.85)

ax.set_yticks(y_pos)
ax.set_yticklabels(top_20[gene_col], fontsize=11, fontweight='bold')
ax.set_xlabel('Inhibition (%)', fontsize=14, fontweight='bold')
ax.set_ylabel('Kinase', fontsize=14, fontweight='bold')
ax.set_title('Top 20 Kinases Inhibited by IQDMA (10 μM)', fontsize=16, fontweight='bold', pad=20)

# Add value labels
for i, (idx, row) in enumerate(top_20.iterrows()):
    ax.text(row['Inhibition_Percent'] + 1, i, f"{row['Inhibition_Percent']:.1f}%",
           va='center', fontsize=9, fontweight='bold')

# Legend
legend_elements = [
    mpatches.Patch(color=COLORS['PAK'], label='PAK Signaling'),
    mpatches.Patch(color=COLORS['MAPK'], label='MAPK/ERK Signaling'),
    mpatches.Patch(color=COLORS['PI3K'], label='PI3K/AKT/mTOR'),
    mpatches.Patch(color=COLORS['JAK'], label='JAK/STAT Signaling'),
    mpatches.Patch(color=COLORS['PIM'], label='PIM Kinases'),
    mpatches.Patch(color=COLORS['other'], label='Other')
]
ax.legend(handles=legend_elements, loc='lower right', fontsize=9, frameon=True, fancybox=True, shadow=True)

ax.grid(axis='x', alpha=0.3, linestyle='--')
ax.set_xlim(0, max(top_20['Inhibition_Percent']) + 10)

plt.tight_layout()
plt.savefig(f"{OUTPUT_DIR}/figures/png/fig8_top20_kinases.png", dpi=300, bbox_inches='tight')
plt.savefig(f"{OUTPUT_DIR}/figures/pdf/fig8_top20_kinases.pdf", bbox_inches='tight')
plt.close()
print(f"   ✓ Figure 8 saved")

# ============================================================================
# FIGURE 9: Summary Statistics Panel
# ============================================================================
print(f"\n[6/8] Creating Figure 9: Summary statistics panel...")

fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# Panel A: Distribution histogram
ax = axes[0, 0]
ax.hist(df['Inhibition_Percent'], bins=30, color='skyblue', edgecolor='black', alpha=0.7)
ax.axvline(df['Inhibition_Percent'].mean(), color='red', linestyle='--', linewidth=2, label=f"Mean: {df['Inhibition_Percent'].mean():.1f}%")
ax.axvline(df['Inhibition_Percent'].median(), color='green', linestyle='--', linewidth=2, label=f"Median: {df['Inhibition_Percent'].median():.1f}%")
ax.set_xlabel('Inhibition (%)', fontsize=11, fontweight='bold')
ax.set_ylabel('Frequency', fontsize=11, fontweight='bold')
ax.set_title('A. Distribution of Kinase Inhibition', fontsize=12, fontweight='bold')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

# Panel B: Box plot by inhibition category
ax = axes[0, 1]
categories = []
for inh in df['Inhibition_Percent']:
    if inh >= 50:
        categories.append('Strong\n(≥50%)')
    elif inh >= 30:
        categories.append('Moderate\n(30-49%)')
    elif inh >= 20:
        categories.append('Mild\n(20-29%)')
    else:
        categories.append('Minimal\n(<20%)')

df_plot = df.copy()
df_plot['Category'] = categories

sns.boxplot(data=df_plot, x='Category', y='Inhibition_Percent', ax=ax,
           palette=[COLORS['strong'], COLORS['moderate'], COLORS['mild'], COLORS['minimal']])
ax.set_xlabel('Inhibition Category', fontsize=11, fontweight='bold')
ax.set_ylabel('Inhibition (%)', fontsize=11, fontweight='bold')
ax.set_title('B. Inhibition by Category', fontsize=12, fontweight='bold')
ax.grid(True, alpha=0.3, axis='y')

# Panel C: Pie chart of categories
ax = axes[1, 0]
category_counts = df_plot['Category'].value_counts()
ax.pie(category_counts, labels=category_counts.index, autopct='%1.1f%%',
      colors=[COLORS['strong'], COLORS['moderate'], COLORS['mild'], COLORS['minimal']],
      startangle=90, textprops={'fontsize': 10, 'fontweight': 'bold'})
ax.set_title('C. Proportion of Kinases by Category', fontsize=12, fontweight='bold')

# Panel D: Cumulative distribution
ax = axes[1, 1]
sorted_inh = np.sort(df['Inhibition_Percent'])[::-1]
cumulative = np.arange(1, len(sorted_inh) + 1)
ax.plot(sorted_inh, cumulative, linewidth=2.5, color='darkblue')
ax.axhline(y=len(df[df['Inhibition_Percent'] >= 50]), color='red', linestyle='--', linewidth=1.5,
          label=f"≥50%: {len(df[df['Inhibition_Percent'] >= 50])} kinases")
ax.axhline(y=len(df[df['Inhibition_Percent'] >= 30]), color='orange', linestyle='--', linewidth=1.5,
          label=f"≥30%: {len(df[df['Inhibition_Percent'] >= 30])} kinases")
ax.set_xlabel('Inhibition (%)', fontsize=11, fontweight='bold')
ax.set_ylabel('Cumulative Number of Kinases', fontsize=11, fontweight='bold')
ax.set_title('D. Cumulative Distribution', fontsize=12, fontweight='bold')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

plt.suptitle('IQDMA Kinome Screen: Statistical Summary', fontsize=14, fontweight='bold', y=1.00)
plt.tight_layout()
plt.savefig(f"{OUTPUT_DIR}/figures/png/fig9_summary_statistics.png", dpi=300, bbox_inches='tight')
plt.savefig(f"{OUTPUT_DIR}/figures/pdf/fig9_summary_statistics.pdf", bbox_inches='tight')
plt.close()
print(f"   ✓ Figure 9 saved")

# ============================================================================
# FIGURE 10: Pathway Enrichment Bar Chart
# ============================================================================
print(f"\n[7/8] Creating Figure 10: Pathway enrichment summary...")

enrichment_file = f"{OUTPUT_DIR}/tables/pathway_enrichment_summary.csv"
if Path(enrichment_file).exists():
    enrichment_df = pd.read_csv(enrichment_file)
    enrichment_df = enrichment_df.sort_values('Mean_Inhibition_Percent', ascending=True).tail(15)

    fig, ax = plt.subplots(figsize=(12, 8))

    y_pos = np.arange(len(enrichment_df))
    bars = ax.barh(y_pos, enrichment_df['Mean_Inhibition_Percent'],
                  color='teal', edgecolor='black', linewidth=1.5, alpha=0.8)

    # Color bars by inhibition level
    for i, bar in enumerate(bars):
        val = enrichment_df.iloc[i]['Mean_Inhibition_Percent']
        if val >= 40:
            bar.set_color('#d62728')
        elif val >= 30:
            bar.set_color('#ff7f0e')
        elif val >= 20:
            bar.set_color('#2ca02c')
        else:
            bar.set_color('#1f77b4')

    ax.set_yticks(y_pos)
    ax.set_yticklabels(enrichment_df['Pathway'], fontsize=10)
    ax.set_xlabel('Mean Inhibition (%)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Pathway', fontsize=12, fontweight='bold')
    ax.set_title('Pathway Enrichment: Mean Kinase Inhibition by Pathway', fontsize=14, fontweight='bold', pad=20)

    # Add value labels with kinase counts
    for i, (idx, row) in enumerate(enrichment_df.iterrows()):
        label = f"{row['Mean_Inhibition_Percent']:.1f}% (n={row['Kinases_Found']})"
        ax.text(row['Mean_Inhibition_Percent'] + 1, i, label, va='center', fontsize=8, fontweight='bold')

    ax.grid(axis='x', alpha=0.3, linestyle='--')
    ax.set_xlim(0, max(enrichment_df['Mean_Inhibition_Percent']) + 15)

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/figures/png/fig10_pathway_enrichment.png", dpi=300, bbox_inches='tight')
    plt.savefig(f"{OUTPUT_DIR}/figures/pdf/fig10_pathway_enrichment.pdf", bbox_inches='tight')
    plt.close()
    print(f"   ✓ Figure 10 saved")

# ============================================================================
# FIGURE 11: Network-style visualization of top kinases
# ============================================================================
print(f"\n[8/8] Creating Figure 11: Top kinases network-style visualization...")

top_30 = df.head(30).copy()

fig, ax = plt.subplots(figsize=(14, 14))

# Create circular layout
n_kinases = len(top_30)
angles = np.linspace(0, 2 * np.pi, n_kinases, endpoint=False)
radius = 10

x_pos = radius * np.cos(angles)
y_pos = radius * np.sin(angles)

# Size by inhibition strength
sizes = (top_30['Inhibition_Percent'] ** 2) * 5

# Color by pathway
node_colors = []
for gene in top_30[gene_col]:
    gene_upper = gene.upper()
    if 'PAK' in gene_upper:
        node_colors.append(COLORS['PAK'])
    elif any(x in gene_upper for x in ['BRAF', 'RAF', 'MAP', 'MEK', 'ERK']):
        node_colors.append(COLORS['MAPK'])
    elif any(x in gene_upper for x in ['PI3K', 'AKT', 'MTOR']):
        node_colors.append(COLORS['PI3K'])
    elif any(x in gene_upper for x in ['JAK', 'TYK', 'STAT']):
        node_colors.append(COLORS['JAK'])
    elif 'PIM' in gene_upper:
        node_colors.append(COLORS['PIM'])
    else:
        node_colors.append(COLORS['other'])

# Plot nodes
scatter = ax.scatter(x_pos, y_pos, s=sizes, c=node_colors, alpha=0.7,
                    edgecolors='black', linewidth=2)

# Add labels
for i, (x, y, gene, inh) in enumerate(zip(x_pos, y_pos, top_30[gene_col], top_30['Inhibition_Percent'])):
    ax.annotate(f"{gene}\n{inh:.1f}%", (x, y), ha='center', va='center',
               fontsize=8, fontweight='bold',
               bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='black'))

# Add title and legend
ax.set_title('Top 30 IQDMA-Inhibited Kinases: Network View', fontsize=16, fontweight='bold', pad=20)
ax.set_xlim(-15, 15)
ax.set_ylim(-15, 15)
ax.set_aspect('equal')
ax.axis('off')

# Legend
legend_elements = [
    mpatches.Patch(color=COLORS['PAK'], label='PAK Signaling'),
    mpatches.Patch(color=COLORS['MAPK'], label='MAPK/ERK'),
    mpatches.Patch(color=COLORS['PI3K'], label='PI3K/AKT/mTOR'),
    mpatches.Patch(color=COLORS['JAK'], label='JAK/STAT'),
    mpatches.Patch(color=COLORS['PIM'], label='PIM Kinases'),
    mpatches.Patch(color=COLORS['other'], label='Other')
]
ax.legend(handles=legend_elements, loc='upper right', fontsize=10, frameon=True, fancybox=True, shadow=True)

plt.tight_layout()
plt.savefig(f"{OUTPUT_DIR}/figures/png/fig11_network_visualization.png", dpi=300, bbox_inches='tight')
plt.savefig(f"{OUTPUT_DIR}/figures/pdf/fig11_network_visualization.pdf", bbox_inches='tight')
plt.close()
print(f"   ✓ Figure 11 saved")

print("\n" + "=" * 80)
print("AGENT 3: VISUALIZATION COMPLETE")
print("=" * 80)
print(f"\nGENERATED FIGURES:")
print(f"  Figure 1: Ranked waterfall plot (all kinases)")
print(f"  Figure 2: Scatter plot with top hits annotated")
print(f"  Figure 3: Pathway-grouped heatmap")
print(f"  Figures 4-7: Pathway-specific bar plots (PAK, MAPK, PI3K, JAK)")
print(f"  Figure 8: Top 20 kinases bar chart")
print(f"  Figure 9: Summary statistics panel (4 subplots)")
print(f"  Figure 10: Pathway enrichment summary")
print(f"  Figure 11: Network visualization of top 30 kinases")
print(f"\n✓ All figures saved in PNG (300 DPI) and PDF formats")
print(f"✓ Location: {OUTPUT_DIR}/figures/")
