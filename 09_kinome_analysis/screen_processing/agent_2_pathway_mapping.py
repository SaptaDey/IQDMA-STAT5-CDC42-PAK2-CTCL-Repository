#!/usr/bin/env python3
"""
AGENT 2: PATHWAY MAPPING AGENT
Multi-Agent Coordinator: Map kinases to biological pathways and perform enrichment analysis
Purpose: Identify pathway-specific effects of IQDMA on L-CTCL relevant signaling cascades
"""

import pandas as pd
import numpy as np
import os
from pathlib import Path
from collections import defaultdict

# Configuration
OUTPUT_DIR = "/mnt/storage_1t/rebuttal_iqdma/kinomescreen_raw_data_iqdma/analysis_results"
DATA_FILE = f"{OUTPUT_DIR}/data/cleaned_kinome_data.csv"

# Create output directories
Path(f"{OUTPUT_DIR}/tables").mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("AGENT 2: PATHWAY MAPPING - SIGNALING PATHWAY ANALYSIS")
print("=" * 80)

# Define pathway databases - comprehensive kinase-to-pathway mappings
PATHWAY_DATABASE = {
    'PAK_signaling': {
        'kinases': ['PAK1', 'PAK2', 'PAK3', 'PAK4', 'PAK5', 'PAK6', 'PAK7',
                    'RAC1', 'RAC2', 'RAC3', 'CDC42', 'RHOA', 'ARHGEF2', 'ARHGEF7',
                    'PIX', 'GIT1', 'GIT2', 'NCK1', 'NCK2'],
        'description': 'PAK (p21-activated kinase) signaling - regulates cytoskeleton, cell motility, and proliferation'
    },

    'MAPK_ERK_signaling': {
        'kinases': ['BRAF', 'RAF1', 'ARAF', 'MAP2K1', 'MAP2K2', 'MAPK1', 'MAPK3',
                    'MAP3K1', 'MAP3K2', 'MAP3K3', 'MAP3K4', 'MAP3K5', 'MAP3K7', 'MAP3K8',
                    'MAP2K3', 'MAP2K4', 'MAP2K5', 'MAP2K6', 'MAP2K7',
                    'MAPK7', 'MAPK8', 'MAPK9', 'MAPK10', 'MAPK11', 'MAPK12', 'MAPK13', 'MAPK14',
                    'MEK1', 'MEK2', 'ERK1', 'ERK2', 'JNK1', 'JNK2', 'JNK3', 'p38'],
        'description': 'MAPK/ERK signaling - central pathway for cell proliferation, differentiation, and survival'
    },

    'PI3K_AKT_mTOR_signaling': {
        'kinases': ['PIK3CA', 'PIK3CB', 'PIK3CD', 'PIK3CG', 'PIK3C2A', 'PIK3C2B', 'PIK3C2G', 'PIK3C3',
                    'AKT1', 'AKT2', 'AKT3', 'MTOR', 'RICTOR', 'RAPTOR',
                    'PDK1', 'PDPK1', 'PTEN', 'TSC1', 'TSC2',
                    'RPS6KB1', 'RPS6KB2', 'RPS6KA1', 'RPS6KA2', 'RPS6KA3', 'RPS6KA4', 'RPS6KA5', 'RPS6KA6',
                    'SGK1', 'SGK2', 'SGK3', 'GSK3A', 'GSK3B',
                    'p70S6K', 'S6K1', 'S6K2', 'P70S6K', '4EBP1'],
        'description': 'PI3K/AKT/mTOR pathway - master regulator of metabolism, growth, and survival'
    },

    'JAK_STAT_signaling': {
        'kinases': ['JAK1', 'JAK2', 'JAK3', 'TYK2',
                    'STAT1', 'STAT2', 'STAT3', 'STAT4', 'STAT5A', 'STAT5B', 'STAT6',
                    'SRC', 'LCK', 'FYN', 'YES1', 'HCK', 'LYN', 'FGR', 'BLK',
                    'SOCS1', 'SOCS2', 'SOCS3'],
        'description': 'JAK/STAT signaling - critical for cytokine signaling, immune responses, and hematopoiesis'
    },

    'Cell_cycle_regulation': {
        'kinases': ['CDK1', 'CDK2', 'CDK4', 'CDK6', 'CDK7', 'CDK8', 'CDK9',
                    'CCNA1', 'CCNA2', 'CCNB1', 'CCNB2', 'CCND1', 'CCND2', 'CCND3',
                    'CCNE1', 'CCNE2', 'AURKA', 'AURKB', 'AURKC',
                    'PLK1', 'PLK2', 'PLK3', 'PLK4', 'WEE1', 'WEE2',
                    'CHEK1', 'CHEK2', 'ATM', 'ATR', 'BUB1', 'BUB1B'],
        'description': 'Cell cycle regulation - controls cell division and proliferation'
    },

    'Apoptosis_signaling': {
        'kinases': ['BCL2', 'BCL2L1', 'BCL2L2', 'MCL1', 'BAX', 'BAK1',
                    'BID', 'CASP3', 'CASP8', 'CASP9', 'APAF1',
                    'RIPK1', 'RIPK2', 'RIPK3', 'MLKL',
                    'DAPK1', 'DAPK2', 'DAPK3', 'STK3', 'STK4'],
        'description': 'Apoptosis signaling - programmed cell death pathways'
    },

    'mTOR_signaling': {
        'kinases': ['MTOR', 'RPTOR', 'RICTOR', 'MLST8', 'AKT1S1', 'DEPTOR',
                    'RPS6KB1', 'RPS6KB2', 'EIF4EBP1', 'ULK1', 'ULK2'],
        'description': 'mTOR complex signaling - nutrient sensing and metabolic control'
    },

    'Receptor_tyrosine_kinases': {
        'kinases': ['EGFR', 'ERBB2', 'ERBB3', 'ERBB4', 'PDGFRA', 'PDGFRB',
                    'FGFR1', 'FGFR2', 'FGFR3', 'FGFR4', 'VEGFR1', 'VEGFR2', 'VEGFR3',
                    'KDR', 'FLT1', 'FLT3', 'FLT4', 'KIT', 'CSF1R',
                    'MET', 'ALK', 'ROS1', 'RET', 'AXL', 'MERTK', 'TYRO3',
                    'IGF1R', 'INSR', 'INSRR', 'DDR1', 'DDR2'],
        'description': 'Receptor tyrosine kinases - cell surface receptors for growth factors'
    },

    'Immune_checkpoint': {
        'kinases': ['CD274', 'PDCD1', 'CTLA4', 'CD80', 'CD86',
                    'LAG3', 'HAVCR2', 'TIGIT', 'BTLA', 'VISTA'],
        'description': 'Immune checkpoint signaling - regulation of T-cell responses'
    },

    'NF-kB_signaling': {
        'kinases': ['CHUK', 'IKBKB', 'IKBKG', 'IKBKE', 'TBK1',
                    'MAP3K7', 'MAP3K14', 'RIPK1', 'IRAK1', 'IRAK4'],
        'description': 'NF-kB signaling - inflammation and immune responses'
    },

    'WNT_signaling': {
        'kinases': ['GSK3A', 'GSK3B', 'CTNNB1', 'APC', 'AXIN1', 'AXIN2',
                    'CK1A', 'CSNK1A1', 'CSNK1D', 'CSNK1E', 'CSNK2A1', 'CSNK2A2'],
        'description': 'WNT signaling - cell fate determination and tissue homeostasis'
    },

    'DNA_damage_response': {
        'kinases': ['ATM', 'ATR', 'CHEK1', 'CHEK2', 'PRKDC', 'DNA-PK',
                    'ABL1', 'ABL2', 'BRCA1', 'BRCA2', 'TP53', 'MDM2'],
        'description': 'DNA damage response - genomic stability and repair'
    },

    'Metabolic_kinases': {
        'kinases': ['AMPK', 'PRKAA1', 'PRKAA2', 'PRKAB1', 'PRKAB2', 'PRKAG1', 'PRKAG2', 'PRKAG3',
                    'HK1', 'HK2', 'PFKL', 'PFKM', 'PFKP', 'PKM', 'LDHA', 'LDHB'],
        'description': 'Metabolic kinases - cellular energy and metabolic regulation'
    },

    'PIM_kinases': {
        'kinases': ['PIM1', 'PIM2', 'PIM3'],
        'description': 'PIM kinases - oncogenic serine/threonine kinases involved in cell survival and proliferation'
    },

    'SRC_family_kinases': {
        'kinases': ['SRC', 'YES1', 'FYN', 'FGR', 'LCK', 'HCK', 'BLK', 'LYN', 'YRK'],
        'description': 'SRC family kinases - non-receptor tyrosine kinases in multiple signaling pathways'
    }
}

# Load cleaned kinome data
print(f"\n[1/5] Loading cleaned kinome data from Agent 1...")
try:
    df = pd.read_csv(DATA_FILE)
    print(f"   ✓ Loaded {len(df)} kinases")
    gene_col = 'DiscoveRx Gene Symbol' if 'DiscoveRx Gene Symbol' in df.columns else 'Entrez Gene Symbol'
    print(f"   Using gene symbol column: {gene_col}")
except Exception as e:
    print(f"   ✗ Error loading data: {e}")
    raise

# Map kinases to pathways
print(f"\n[2/5] Mapping kinases to biological pathways...")

pathway_results = {}
kinase_to_pathways = defaultdict(list)

for pathway_name, pathway_info in PATHWAY_DATABASE.items():
    pathway_kinases = []

    for idx, row in df.iterrows():
        gene = str(row[gene_col]).strip().upper()

        # Check if kinase is in pathway
        matched = False
        for pathway_kinase in pathway_info['kinases']:
            pathway_kinase_upper = pathway_kinase.upper()
            if gene == pathway_kinase_upper or gene.startswith(pathway_kinase_upper):
                matched = True
                break

        if matched:
            kinase_data = {
                'Gene_Symbol': row[gene_col],
                'Percent_Control': row['Percent Control'],
                'Inhibition_Percent': row['Inhibition_Percent'],
                'Pathway': pathway_name
            }
            pathway_kinases.append(kinase_data)
            kinase_to_pathways[row[gene_col]].append(pathway_name)

    if pathway_kinases:
        pathway_df = pd.DataFrame(pathway_kinases)
        pathway_df = pathway_df.sort_values('Inhibition_Percent', ascending=False)
        pathway_results[pathway_name] = {
            'data': pathway_df,
            'count': len(pathway_df),
            'mean_inhibition': pathway_df['Inhibition_Percent'].mean(),
            'description': pathway_info['description']
        }

        print(f"\n   {pathway_name.replace('_', ' ').title()}:")
        print(f"      Kinases found: {len(pathway_df)}")
        print(f"      Mean inhibition: {pathway_df['Inhibition_Percent'].mean():.2f}%")
        if len(pathway_df) > 0:
            top_3 = pathway_df.head(3)
            for _, row in top_3.iterrows():
                print(f"         • {row['Gene_Symbol']}: {row['Inhibition_Percent']:.1f}%")

# Create comprehensive pathway mapping table
print(f"\n[3/5] Creating comprehensive pathway mapping tables...")

all_pathway_mappings = []
for pathway_name, result in pathway_results.items():
    for _, row in result['data'].iterrows():
        all_pathway_mappings.append({
            'Kinase': row['Gene_Symbol'],
            'Pathway': pathway_name.replace('_', ' ').title(),
            'Pathway_Description': result['description'],
            'Inhibition_Percent': row['Inhibition_Percent'],
            'Percent_Control': row['Percent_Control']
        })

pathway_mapping_df = pd.DataFrame(all_pathway_mappings)
pathway_mapping_df = pathway_mapping_df.sort_values(['Pathway', 'Inhibition_Percent'], ascending=[True, False])

output_file = f"{OUTPUT_DIR}/tables/pathway_kinase_mapping.csv"
pathway_mapping_df.to_csv(output_file, index=False)
print(f"   ✓ Complete pathway mapping: {output_file}")

# Export individual pathway tables
print(f"\n[4/5] Exporting pathway-specific tables...")

priority_pathways = ['PAK_signaling', 'MAPK_ERK_signaling', 'PI3K_AKT_mTOR_signaling', 'JAK_STAT_signaling']

for pathway_name in priority_pathways:
    if pathway_name in pathway_results:
        pathway_df = pathway_results[pathway_name]['data']
        output_file = f"{OUTPUT_DIR}/tables/pathway_{pathway_name.lower()}.csv"
        pathway_df.to_csv(output_file, index=False)
        print(f"   ✓ {pathway_name.replace('_', ' ')}: {output_file}")

# Pathway enrichment summary
print(f"\n[5/5] Creating pathway enrichment summary...")

enrichment_summary = []
for pathway_name, result in sorted(pathway_results.items(), key=lambda x: x[1]['mean_inhibition'], reverse=True):
    enrichment_summary.append({
        'Pathway': pathway_name.replace('_', ' ').title(),
        'Description': result['description'],
        'Kinases_Found': result['count'],
        'Mean_Inhibition_Percent': round(result['mean_inhibition'], 2),
        'Top_Hit': result['data'].iloc[0]['Gene_Symbol'] if len(result['data']) > 0 else 'N/A',
        'Top_Hit_Inhibition': round(result['data'].iloc[0]['Inhibition_Percent'], 2) if len(result['data']) > 0 else 0
    })

enrichment_df = pd.DataFrame(enrichment_summary)
output_file = f"{OUTPUT_DIR}/tables/pathway_enrichment_summary.csv"
enrichment_df.to_csv(output_file, index=False)
print(f"   ✓ Pathway enrichment summary: {output_file}")

# Export multi-pathway kinases (kinases in multiple pathways)
multi_pathway_kinases = []
for kinase, pathways in kinase_to_pathways.items():
    if len(pathways) > 1:
        kinase_data = df[df[gene_col] == kinase].iloc[0]
        multi_pathway_kinases.append({
            'Kinase': kinase,
            'Inhibition_Percent': kinase_data['Inhibition_Percent'],
            'Percent_Control': kinase_data['Percent Control'],
            'Number_of_Pathways': len(pathways),
            'Pathways': '; '.join([p.replace('_', ' ').title() for p in pathways])
        })

if multi_pathway_kinases:
    multi_pathway_df = pd.DataFrame(multi_pathway_kinases)
    multi_pathway_df = multi_pathway_df.sort_values('Inhibition_Percent', ascending=False)
    output_file = f"{OUTPUT_DIR}/tables/multi_pathway_kinases.csv"
    multi_pathway_df.to_csv(output_file, index=False)
    print(f"   ✓ Multi-pathway kinases: {output_file}")

print("\n" + "=" * 80)
print("AGENT 2: PATHWAY MAPPING COMPLETE")
print("=" * 80)

print(f"\nKEY FINDINGS - PATHWAY ANALYSIS:")
print(f"\nPriority Pathways for L-CTCL Rebuttal:")

for pathway_name in priority_pathways:
    if pathway_name in pathway_results:
        result = pathway_results[pathway_name]
        print(f"\n  {pathway_name.replace('_', ' ').upper()}:")
        print(f"     Kinases identified: {result['count']}")
        print(f"     Mean inhibition: {result['mean_inhibition']:.2f}%")
        print(f"     Top hits:")
        for _, row in result['data'].head(5).iterrows():
            print(f"        • {row['Gene_Symbol']}: {row['Inhibition_Percent']:.1f}% inhibition")

print("\n✓ All pathway mapping tables exported and ready for visualization")
