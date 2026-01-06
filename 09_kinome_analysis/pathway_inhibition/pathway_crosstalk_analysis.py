#!/usr/bin/env python3
"""
Proper Pathway Crosstalk Analysis
Identifies kinases that bridge between multiple pathways
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300

OUTPUT_DIR = Path('analysis_results')

print("="*80)
print("ANALYZING PATHWAY CROSSTALK")
print("="*80)

# Load data
df = pd.read_csv(OUTPUT_DIR / 'tables' / 'complete_kinome_results.csv')

# Define pathway memberships (a kinase can belong to multiple pathways)
PATHWAY_MEMBERS = {
    'JAK/STAT': ['JAK1', 'JAK2', 'JAK3', 'TYK2', 'STAT1', 'STAT2', 'STAT3', 'STAT4', 'STAT5A', 'STAT5B', 'STAT6'],
    'PAK': ['PAK1', 'PAK2', 'PAK3', 'PAK4', 'PAK6', 'PAK7'],
    'MAPK/ERK': ['BRAF', 'RAF1', 'ARAF', 'MAP2K1', 'MAP2K2', 'MAPK1', 'MAPK3', 'MAPK8', 'MAPK9', 'MAPK10', 'MAPK11', 'MAPK12', 'MAPK13', 'MAPK14'],
    'PI3K/AKT/mTOR': ['PIK3CA', 'PIK3CB', 'PIK3CD', 'PIK3CG', 'AKT1', 'AKT2', 'AKT3', 'MTOR', 'PDK1'],
    'RTK': ['EGFR', 'ERBB2', 'ERBB3', 'ERBB4', 'FGFR1', 'FGFR2', 'FGFR3', 'PDGFRA', 'PDGFRB', 'KIT', 'FLT3', 'ALK', 'RET', 'MET', 'INSR', 'IGF1R'],
    'SRC Family': ['SRC', 'FYN', 'YES1', 'LCK', 'LYN', 'FGR', 'HCK', 'BLK', 'ABL1', 'ABL2'],
    'Cell Cycle': ['CDK1', 'CDK2', 'CDK4', 'CDK6', 'CDK7', 'CDK9', 'AURKA', 'AURKB', 'AURKC', 'PLK1', 'PLK2', 'PLK3', 'PLK4'],
    'PIM': ['PIM1', 'PIM2', 'PIM3'],
    'IKK/NF-κB': ['CHUK', 'IKBKB', 'IKBKG'],
    'PKC': ['PRKCA', 'PRKCB', 'PRKCD', 'PRKCE', 'PRKCG', 'PRKCH', 'PRKCI', 'PRKCQ', 'PRKCZ']
}

# Crosstalk connections - kinases that participate in multiple pathways
CROSSTALK_KINASES = {
    'STAT3': ['JAK/STAT', 'RTK', 'SRC Family'],  # Activated by JAKs, RTKs, and SRC
    'STAT5A': ['JAK/STAT', 'PI3K/AKT/mTOR'],  # JAK activation + PI3K regulation
    'STAT5B': ['JAK/STAT', 'PI3K/AKT/mTOR'],
    'PIK3CD': ['PI3K/AKT/mTOR', 'RTK', 'JAK/STAT'],  # Activated by RTKs, regulated by JAK/STAT
    'PIK3CA': ['PI3K/AKT/mTOR', 'RTK', 'MAPK/ERK'],  # Cross-regulates with MAPK
    'AKT1': ['PI3K/AKT/mTOR', 'RTK', 'MAPK/ERK'],  # Crosstalk with MAPK pathway
    'AKT2': ['PI3K/AKT/mTOR', 'RTK'],
    'PAK1': ['PAK', 'MAPK/ERK', 'PI3K/AKT/mTOR'],  # Regulates both MAPK and PI3K pathways
    'PAK2': ['PAK', 'MAPK/ERK', 'PI3K/AKT/mTOR'],  # Major crosstalk hub
    'BRAF': ['MAPK/ERK', 'RTK'],  # Downstream of RTKs
    'RAF1': ['MAPK/ERK', 'RTK'],
    'MAP2K1': ['MAPK/ERK', 'RTK'],
    'MAP2K2': ['MAPK/ERK', 'RTK'],
    'MAPK1': ['MAPK/ERK', 'PAK', 'PI3K/AKT/mTOR'],  # ERK2 - major crosstalk node
    'MAPK3': ['MAPK/ERK', 'RTK'],  # ERK1
    'SRC': ['SRC Family', 'RTK', 'JAK/STAT'],  # Activates STATs, downstream of RTKs
    'ABL1': ['SRC Family', 'JAK/STAT', 'RTK'],
    'ALK': ['RTK', 'JAK/STAT', 'MAPK/ERK', 'PI3K/AKT/mTOR'],  # Major hub
    'INSR': ['RTK', 'PI3K/AKT/mTOR', 'MAPK/ERK'],
    'EGFR': ['RTK', 'MAPK/ERK', 'PI3K/AKT/mTOR', 'JAK/STAT'],
    'ERBB2': ['RTK', 'MAPK/ERK', 'PI3K/AKT/mTOR'],
    'CDK7': ['Cell Cycle', 'MAPK/ERK'],  # Regulates MAPKs
    'CHUK': ['IKK/NF-κB', 'RTK', 'JAK/STAT'],  # IKKα - multiple inputs
    'IKBKB': ['IKK/NF-κB', 'RTK'],
    'PRKCE': ['PKC', 'MAPK/ERK', 'PI3K/AKT/mTOR']  # PKC crosstalk
}

# Analyze crosstalk kinases in our dataset
crosstalk_data = []
for kinase in df['Kinase']:
    if kinase in CROSSTALK_KINASES:
        pathways = CROSSTALK_KINASES[kinase]
        inh = df[df['Kinase'] == kinase]['Inhibition_Percent'].values[0]
        crosstalk_data.append({
            'Kinase': kinase,
            'Inhibition_Percent': inh,
            'Pathways': pathways,
            'Num_Pathways': len(pathways),
            'Pathways_Str': ' ↔ '.join(pathways)
        })

crosstalk_df = pd.DataFrame(crosstalk_data).sort_values('Inhibition_Percent', ascending=False)

print(f"\nFound {len(crosstalk_df)} crosstalk kinases (kinases in multiple pathways)")
print(f"\nTop crosstalk kinases:")
for _, row in crosstalk_df.head(10).iterrows():
    print(f"  {row['Kinase']:12s} {row['Inhibition_Percent']:5.1f}% - connects {row['Num_Pathways']} pathways: {row['Pathways_Str']}")

# Save crosstalk table
crosstalk_df.to_csv(OUTPUT_DIR / 'tables' / 'pathway_crosstalk_kinases.csv', index=False)

# Analyze pathway-pathway connections
pathway_pairs = {}
for _, row in crosstalk_df.iterrows():
    pathways = row['Pathways']
    # Create all pairs of pathways this kinase connects
    for i in range(len(pathways)):
        for j in range(i+1, len(pathways)):
            pair = tuple(sorted([pathways[i], pathways[j]]))
            if pair not in pathway_pairs:
                pathway_pairs[pair] = {
                    'kinases': [],
                    'inhibitions': [],
                    'count': 0
                }
            pathway_pairs[pair]['kinases'].append(row['Kinase'])
            pathway_pairs[pair]['inhibitions'].append(row['Inhibition_Percent'])
            pathway_pairs[pair]['count'] += 1

# Create pathway connection summary
connections = []
for pair, data in pathway_pairs.items():
    connections.append({
        'Pathway_1': pair[0],
        'Pathway_2': pair[1],
        'Connecting_Kinases': ', '.join(data['kinases']),
        'Num_Connections': data['count'],
        'Mean_Inhibition': np.mean(data['inhibitions']),
        'Max_Inhibition': np.max(data['inhibitions'])
    })

connections_df = pd.DataFrame(connections).sort_values('Mean_Inhibition', ascending=False)
connections_df.to_csv(OUTPUT_DIR / 'tables' / 'pathway_pathway_connections.csv', index=False)

print(f"\n{len(connections)} pathway-pathway connections identified")
print(f"\nStrongest pathway connections (by mean inhibition):")
for _, row in connections_df.head(10).iterrows():
    print(f"  {row['Pathway_1']:20s} ↔ {row['Pathway_2']:20s}: {row['Num_Connections']} kinases, {row['Mean_Inhibition']:5.1f}% mean inh")

print("\n" + "="*80)
