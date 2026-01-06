#!/usr/bin/env python3
"""
Comprehensive Kinome Screen Analysis for IQDMA Treatment in L-CTCL Cells
Analyzing pathway mapping, correlation, and connectome for manuscript rebuttal
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# Set publication-quality defaults - LARGE FONTS for 1/4 A4 print readability
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300
plt.rcParams['font.size'] = 18
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['axes.labelsize'] = 22
plt.rcParams['axes.titlesize'] = 24
plt.rcParams['xtick.labelsize'] = 16
plt.rcParams['ytick.labelsize'] = 16
plt.rcParams['legend.fontsize'] = 16
plt.rcParams['axes.linewidth'] = 2
plt.rcParams['xtick.major.width'] = 2
plt.rcParams['ytick.major.width'] = 2
plt.rcParams['lines.linewidth'] = 2.5

# Create output directory
OUTPUT_DIR = Path('analysis_results')
OUTPUT_DIR.mkdir(exist_ok=True)
(OUTPUT_DIR / 'figures').mkdir(exist_ok=True)
(OUTPUT_DIR / 'tables').mkdir(exist_ok=True)
(OUTPUT_DIR / 'data').mkdir(exist_ok=True)

print("="*80)
print("IQDMA KINOME SCREEN ANALYSIS")
print("="*80)

# ============================================================================
# 1. DATA LOADING AND PROCESSING
# ============================================================================
print("\n[1/8] Loading and processing data...")

df = pd.read_excel('emm202115200-sup-0012-datasetev4.xlsx',
                   sheet_name='Kinome screen raw data')

# Calculate inhibition percentage
df['Inhibition_Percent'] = 100 - df['Percent Control']
df['Kinase'] = df['Entrez Gene Symbol']

# Sort by inhibition
df_sorted = df.sort_values('Inhibition_Percent', ascending=False).reset_index(drop=True)

# Remove duplicates, keep strongest inhibition
df_unique = df_sorted.groupby('Kinase').first().reset_index()
df_unique = df_unique.sort_values('Inhibition_Percent', ascending=False).reset_index(drop=True)

print(f"  Total kinases analyzed: {len(df_unique)}")
print(f"  Mean inhibition: {df_unique['Inhibition_Percent'].mean():.1f}%")
print(f"  Kinases with >50% inhibition: {(df_unique['Inhibition_Percent'] > 50).sum()}")
print(f"  Kinases with >30% inhibition: {(df_unique['Inhibition_Percent'] > 30).sum()}")

# Save processed data
df_unique.to_csv(OUTPUT_DIR / 'tables' / 'complete_kinome_results.csv', index=False)

# ============================================================================
# 2. PATHWAY MAPPING
# ============================================================================
print("\n[2/8] Mapping kinases to signaling pathways...")

# Define pathway-kinase associations based on well-established biology
PATHWAY_MAP = {
    'JAK/STAT': ['JAK1', 'JAK2', 'JAK3', 'TYK2', 'STAT1', 'STAT2', 'STAT3', 'STAT4', 'STAT5A', 'STAT5B', 'STAT6'],
    'PAK': ['PAK1', 'PAK2', 'PAK3', 'PAK4', 'PAK6', 'PAK7', 'CDC42', 'RAC1', 'RAC2'],
    'MAPK/ERK': ['BRAF', 'RAF1', 'ARAF', 'MAP2K1', 'MAP2K2', 'MAPK1', 'MAPK3', 'MAPK8', 'MAPK9', 'MAPK10', 'MAPK11', 'MAPK12', 'MAPK13', 'MAPK14'],
    'PI3K/AKT/mTOR': ['PIK3CA', 'PIK3CB', 'PIK3CD', 'PIK3CG', 'AKT1', 'AKT2', 'AKT3', 'MTOR', 'PTEN', 'PDK1', 'TSC1', 'TSC2'],
    'Cell Cycle': ['CDK1', 'CDK2', 'CDK4', 'CDK6', 'CDK7', 'CDK9', 'CCNA1', 'CCNA2', 'CCNB1', 'CCND1', 'CCNE1'],
    'Apoptosis': ['BCL2', 'BCL2L1', 'BAX', 'BAK1', 'CASP3', 'CASP8', 'CASP9', 'FADD', 'FAS'],
    'Tyrosine Kinases': ['ABL1', 'ABL2', 'SRC', 'FYN', 'YES1', 'LCK', 'LYN', 'FGR', 'HCK', 'BLK'],
    'Receptor Tyrosine Kinases': ['EGFR', 'ERBB2', 'ERBB3', 'ERBB4', 'FGFR1', 'FGFR2', 'FGFR3', 'PDGFRA', 'PDGFRB', 'KIT', 'FLT3', 'ALK', 'RET', 'MET', 'INSR', 'IGF1R'],
    'PIM': ['PIM1', 'PIM2', 'PIM3'],
    'VEGF': ['VEGFA', 'VEGFR1', 'VEGFR2', 'KDR', 'FLT1'],
    'IKK/NFκB': ['CHUK', 'IKBKB', 'IKBKG', 'NFKB1', 'NFKB2', 'RELA', 'RELB'],
    'Aurora': ['AURKA', 'AURKB', 'AURKC'],
    'PLK': ['PLK1', 'PLK2', 'PLK3', 'PLK4'],
    'Autophagy': ['ULK1', 'ULK2', 'ATG1', 'ATG5', 'ATG7', 'BECN1'],
    'PKC': ['PRKCA', 'PRKCB', 'PRKCD', 'PRKCE', 'PRKCG', 'PRKCH', 'PRKCI', 'PRKCQ', 'PRKCZ']
}

# Map each kinase to pathways
pathway_data = []
for kinase in df_unique['Kinase']:
    kinase_pathways = []
    for pathway, members in PATHWAY_MAP.items():
        if kinase in members:
            kinase_pathways.append(pathway)

    kinase_row = df_unique[df_unique['Kinase'] == kinase].iloc[0]
    pathway_data.append({
        'Kinase': kinase,
        'Inhibition_Percent': kinase_row['Inhibition_Percent'],
        'Percent_Control': kinase_row['Percent Control'],
        'Pathways': '; '.join(kinase_pathways) if kinase_pathways else 'Other',
        'Num_Pathways': len(kinase_pathways)
    })

df_pathways = pd.DataFrame(pathway_data)
df_pathways.to_csv(OUTPUT_DIR / 'tables' / 'kinase_pathway_mapping.csv', index=False)

# Calculate pathway enrichment
pathway_enrichment = []
for pathway, members in PATHWAY_MAP.items():
    tested_members = [k for k in members if k in df_unique['Kinase'].values]
    if tested_members:
        pathway_df = df_unique[df_unique['Kinase'].isin(tested_members)]
        pathway_enrichment.append({
            'Pathway': pathway,
            'Kinases_Tested': len(tested_members),
            'Mean_Inhibition': pathway_df['Inhibition_Percent'].mean(),
            'Max_Inhibition': pathway_df['Inhibition_Percent'].max(),
            'Strong_Hits': (pathway_df['Inhibition_Percent'] > 50).sum(),
            'Kinases': ', '.join(tested_members[:5]) + ('...' if len(tested_members) > 5 else '')
        })

df_enrichment = pd.DataFrame(pathway_enrichment).sort_values('Mean_Inhibition', ascending=False)
df_enrichment.to_csv(OUTPUT_DIR / 'tables' / 'pathway_enrichment.csv', index=False)

print(f"  Kinases mapped to pathways: {(df_pathways['Num_Pathways'] > 0).sum()}")
print(f"  Top enriched pathway: {df_enrichment.iloc[0]['Pathway']} ({df_enrichment.iloc[0]['Mean_Inhibition']:.1f}%)")

# ============================================================================
# 3. IDENTIFY TOP HITS AND KEY PATHWAY MEMBERS
# ============================================================================
print("\n[3/8] Identifying key targets and pathway-specific hits...")

# Extract key pathway members
key_pathways_data = {}
for pathway_name in ['JAK/STAT', 'PAK', 'MAPK/ERK', 'PI3K/AKT/mTOR']:
    members = PATHWAY_MAP[pathway_name]
    pathway_kinases = df_unique[df_unique['Kinase'].isin(members)].copy()
    pathway_kinases = pathway_kinases.sort_values('Inhibition_Percent', ascending=False)
    key_pathways_data[pathway_name] = pathway_kinases
    pathway_kinases.to_csv(OUTPUT_DIR / 'tables' / f'{pathway_name.replace("/", "_")}_kinases.csv', index=False)
    print(f"  {pathway_name}: {len(pathway_kinases)} kinases, mean inhibition = {pathway_kinases['Inhibition_Percent'].mean():.1f}%")

# Top hits overall
top_hits = df_unique[df_unique['Inhibition_Percent'] > 30].copy()
top_hits.to_csv(OUTPUT_DIR / 'tables' / 'top_hits_above30pct.csv', index=False)

# ============================================================================
# 4. VISUALIZATION 1: WATERFALL PLOT
# ============================================================================
print("\n[4/8] Generating waterfall plot of all kinases...")

fig, ax = plt.subplots(figsize=(14, 8))
colors = ['#d62728' if x > 50 else '#ff7f0e' if x > 30 else '#2ca02c' if x > 20 else '#1f77b4'
          for x in df_unique['Inhibition_Percent']]
bars = ax.bar(range(len(df_unique)), df_unique['Inhibition_Percent'], color=colors, edgecolor='black', linewidth=0.5)

# Highlight key targets
key_targets = ['ALK', 'PAK2', 'JAK3', 'BRAF', 'PIM3', 'TYK2', 'PAK1', 'STAT3', 'STAT5A', 'STAT5B']
for i, row in df_unique.iterrows():
    if row['Kinase'] in key_targets:
        ax.text(i, row['Inhibition_Percent'] + 2, row['Kinase'],
                rotation=90, ha='center', va='bottom', fontsize=14, fontweight='bold')

ax.axhline(y=50, color='red', linestyle='--', linewidth=2.5, alpha=0.7, label='50% inhibition')
ax.axhline(y=30, color='orange', linestyle='--', linewidth=2.5, alpha=0.7, label='30% inhibition')
ax.set_xlabel('Kinase Rank', fontsize=22, fontweight='bold')
ax.set_ylabel('IQDMA-Induced Inhibition (%)', fontsize=22, fontweight='bold')
ax.set_title('Kinome-Wide Screen: IQDMA (10 μM) Inhibition Profile in L-CTCL Cells', fontsize=24, fontweight='bold', pad=20)
ax.legend(frameon=True, fontsize=16, fancybox=True, shadow=True)
ax.set_ylim(0, 85)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig1_waterfall_all_kinases.png', dpi=300, bbox_inches='tight')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig1_waterfall_all_kinases.pdf', bbox_inches='tight')
plt.close()

# ============================================================================
# 5. VISUALIZATION 2: TOP 20 KINASES WITH PATHWAY ANNOTATIONS
# ============================================================================
print("\n[5/8] Creating top 20 kinases plot with pathway colors...")

top20 = df_unique.head(20).copy()
top20 = top20.iloc[::-1]  # Reverse for horizontal plot

# Assign colors based on primary pathway
def get_pathway_color(kinase):
    for pathway, color in [('JAK/STAT', '#e74c3c'), ('PAK', '#3498db'),
                          ('MAPK/ERK', '#2ecc71'), ('PI3K/AKT/mTOR', '#f39c12'),
                          ('Receptor Tyrosine Kinases', '#9b59b6'), ('PIM', '#e67e22')]:
        if kinase in PATHWAY_MAP.get(pathway, []):
            return color
    return '#95a5a6'

colors = [get_pathway_color(k) for k in top20['Kinase']]

fig, ax = plt.subplots(figsize=(10, 8))
bars = ax.barh(range(len(top20)), top20['Inhibition_Percent'], color=colors, edgecolor='black', linewidth=0.8)

# Add value labels
for i, (idx, row) in enumerate(top20.iterrows()):
    ax.text(row['Inhibition_Percent'] + 1, i, f"{row['Inhibition_Percent']:.0f}%",
            va='center', fontsize=16, fontweight='bold')

ax.set_yticks(range(len(top20)))
ax.set_yticklabels(top20['Kinase'], fontweight='bold', fontsize=16)
ax.set_xlabel('IQDMA-Induced Inhibition (%)', fontsize=22, fontweight='bold')
ax.set_title('Top 20 Kinases Inhibited by IQDMA (10 μM)', fontsize=24, fontweight='bold', pad=20)
ax.axvline(x=50, color='red', linestyle='--', linewidth=2.5, alpha=0.6)
ax.set_xlim(0, 85)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

# Legend
from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor='#e74c3c', label='JAK/STAT'),
    Patch(facecolor='#3498db', label='PAK'),
    Patch(facecolor='#2ecc71', label='MAPK/ERK'),
    Patch(facecolor='#f39c12', label='PI3K/AKT/mTOR'),
    Patch(facecolor='#9b59b6', label='RTK'),
    Patch(facecolor='#e67e22', label='PIM'),
    Patch(facecolor='#95a5a6', label='Other')
]
ax.legend(handles=legend_elements, loc='lower right', frameon=True, ncol=2, fontsize=14, fancybox=True, shadow=True)
plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig2_top20_pathway_colored.png', dpi=300, bbox_inches='tight')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig2_top20_pathway_colored.pdf', bbox_inches='tight')
plt.close()

# ============================================================================
# 6. VISUALIZATION 3: HEATMAP OF KEY PATHWAYS
# ============================================================================
print("\n[6/8] Creating pathway-grouped heatmap...")

# Select kinases from key pathways
heatmap_kinases = []
for pathway in ['JAK/STAT', 'PAK', 'MAPK/ERK', 'PI3K/AKT/mTOR']:
    pathway_data = key_pathways_data[pathway]
    if len(pathway_data) > 0:
        heatmap_kinases.extend(pathway_data['Kinase'].tolist())

heatmap_df = df_unique[df_unique['Kinase'].isin(heatmap_kinases)].copy()
heatmap_df = heatmap_df.set_index('Kinase')

# Create matrix for heatmap - VERTICAL orientation (kinases as rows)
heatmap_matrix = heatmap_df[['Inhibition_Percent']]
heatmap_matrix.columns = ['Inhibition (%)']

# Sort by inhibition - highest to lowest (descending)
heatmap_matrix = heatmap_matrix.sort_values('Inhibition (%)', ascending=False)

# Compact vertical figure with larger fonts
fig, ax = plt.subplots(figsize=(6, 14))
sns.heatmap(heatmap_matrix, cmap='RdYlGn_r', annot=True, fmt='.0f',
            annot_kws={'size': 20, 'weight': 'bold'},
            cbar_kws={'label': 'Inhibition (%)', 'shrink': 0.6},
            linewidths=2, linecolor='white',
            vmin=0, vmax=80, ax=ax)

# Style adjustments
ax.set_ylabel('')
ax.set_xlabel('')
ax.set_title('IQDMA Inhibition\nKey Pathways', fontsize=26, fontweight='bold', pad=20)
ax.tick_params(axis='y', labelsize=18, labelrotation=0)
ax.tick_params(axis='x', labelsize=16)

# Make colorbar label larger
cbar = ax.collections[0].colorbar
cbar.ax.tick_params(labelsize=16)
cbar.set_label('Inhibition (%)', fontsize=18, fontweight='bold')

plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig3_heatmap_key_pathways.png', dpi=300, bbox_inches='tight')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig3_heatmap_key_pathways.pdf', bbox_inches='tight')
plt.close()

# ============================================================================
# 7. VISUALIZATION 4-7: PATHWAY-SPECIFIC PLOTS
# ============================================================================
print("\n[7/8] Creating pathway-specific plots...")

pathway_colors = {
    'JAK/STAT': '#e74c3c',
    'PAK': '#3498db',
    'MAPK/ERK': '#2ecc71',
    'PI3K/AKT/mTOR': '#f39c12'
}

for idx, (pathway, pathway_df) in enumerate(key_pathways_data.items(), start=4):
    if len(pathway_df) == 0:
        continue

    pathway_df_plot = pathway_df.iloc[::-1]  # Reverse for horizontal
    color = pathway_colors[pathway]

    fig, ax = plt.subplots(figsize=(12, max(8, len(pathway_df_plot) * 0.5)))
    bars = ax.barh(range(len(pathway_df_plot)), pathway_df_plot['Inhibition_Percent'],
                   color=color, edgecolor='black', linewidth=1.5, alpha=0.8)

    # Add value labels
    for i, (_, row) in enumerate(pathway_df_plot.iterrows()):
        ax.text(row['Inhibition_Percent'] + 1.5, i, f"{row['Inhibition_Percent']:.0f}%",
                va='center', fontsize=16, fontweight='bold')

    ax.set_yticks(range(len(pathway_df_plot)))
    ax.set_yticklabels(pathway_df_plot['Kinase'], fontweight='bold', fontsize=16)
    ax.set_xlabel('IQDMA-Induced Inhibition (%)', fontsize=22, fontweight='bold')
    ax.set_title(f'{pathway} Pathway Kinases: IQDMA Inhibition Profile', fontsize=24, fontweight='bold', pad=20)
    ax.axvline(x=50, color='red', linestyle='--', linewidth=2.5, alpha=0.6, label='50% threshold')
    ax.axvline(x=30, color='orange', linestyle='--', linewidth=2.5, alpha=0.6, label='30% threshold')
    ax.legend(frameon=True, fontsize=14, fancybox=True, shadow=True)
    ax.set_xlim(0, max(80, pathway_df_plot['Inhibition_Percent'].max() + 10))
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    plt.tight_layout()

    safe_name = pathway.replace('/', '_')
    plt.savefig(OUTPUT_DIR / 'figures' / f'Fig{idx}_{safe_name}_pathway.png', dpi=300, bbox_inches='tight')
    plt.savefig(OUTPUT_DIR / 'figures' / f'Fig{idx}_{safe_name}_pathway.pdf', bbox_inches='tight')
    plt.close()

# ============================================================================
# 8. VISUALIZATION 8: PATHWAY ENRICHMENT PLOT
# ============================================================================
print("\n[8/8] Creating pathway enrichment and summary plots...")

fig, ax = plt.subplots(figsize=(12, 10))
pathways_plot = df_enrichment.head(10).iloc[::-1]
colors_enrich = plt.cm.RdYlGn_r(pathways_plot['Mean_Inhibition'] / 100)

bars = ax.barh(range(len(pathways_plot)), pathways_plot['Mean_Inhibition'],
               color=colors_enrich, edgecolor='black', linewidth=1.5)

for i, (_, row) in enumerate(pathways_plot.iterrows()):
    ax.text(row['Mean_Inhibition'] + 1, i, f"{row['Mean_Inhibition']:.1f}%",
            va='center', fontsize=16, fontweight='bold')
    ax.text(row['Mean_Inhibition'] - 1, i, f"n={row['Kinases_Tested']}",
            va='center', ha='right', fontsize=14, color='white', fontweight='bold')

ax.set_yticks(range(len(pathways_plot)))
ax.set_yticklabels(pathways_plot['Pathway'], fontweight='bold', fontsize=16)
ax.set_xlabel('Mean Inhibition (%)', fontsize=22, fontweight='bold')
ax.set_title('Pathway Enrichment Analysis: Mean IQDMA Inhibition', fontsize=24, fontweight='bold', pad=20)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig8_pathway_enrichment.png', dpi=300, bbox_inches='tight')
plt.savefig(OUTPUT_DIR / 'figures' / 'Fig8_pathway_enrichment.pdf', bbox_inches='tight')
plt.close()

# ============================================================================
# SUMMARY STATISTICS
# ============================================================================
print("\n" + "="*80)
print("ANALYSIS COMPLETE - SUMMARY STATISTICS")
print("="*80)

print(f"\nTop 10 Most Inhibited Kinases:")
for i, row in df_unique.head(10).iterrows():
    print(f"  {i+1}. {row['Kinase']:12s} - {row['Inhibition_Percent']:5.1f}% inhibition")

print(f"\nKey Pathway Statistics:")
for pathway in ['JAK/STAT', 'PAK', 'MAPK/ERK', 'PI3K/AKT/mTOR']:
    data = key_pathways_data[pathway]
    if len(data) > 0:
        print(f"  {pathway:20s} - {len(data):2d} kinases, mean: {data['Inhibition_Percent'].mean():5.1f}%, max: {data['Inhibition_Percent'].max():5.1f}%")

print(f"\nOutput Files Generated:")
print(f"  Figures: {len(list((OUTPUT_DIR / 'figures').glob('*')))}")
print(f"  Tables:  {len(list((OUTPUT_DIR / 'tables').glob('*')))}")
print(f"\nAll results saved to: {OUTPUT_DIR.absolute()}")
print("="*80)
