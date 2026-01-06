#!/usr/bin/env python3
"""
AGENT 1: DATA ANALYSIS AGENT
Multi-Agent Coordinator: Kinome Screen Data Loading and Statistical Analysis
Purpose: Load, clean, calculate inhibition metrics, and identify significant hits
"""

import pandas as pd
import numpy as np
import os
from pathlib import Path

# Configuration
DATA_FILE = "/mnt/storage_1t/rebuttal_iqdma/kinomescreen_raw_data_iqdma/emm202115200-sup-0012-datasetev4.xlsx"
SHEET_NAME = "Kinome screen raw data"
OUTPUT_DIR = "/mnt/storage_1t/rebuttal_iqdma/kinomescreen_raw_data_iqdma/analysis_results"

# Create output directories
Path(f"{OUTPUT_DIR}/tables").mkdir(parents=True, exist_ok=True)
Path(f"{OUTPUT_DIR}/data").mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("AGENT 1: DATA ANALYSIS - KINOME SCREEN PROCESSING")
print("=" * 80)

# Load the kinome screen data
print(f"\n[1/6] Loading data from: {DATA_FILE}")
try:
    df = pd.read_excel(DATA_FILE, sheet_name=SHEET_NAME)
    print(f"   ✓ Successfully loaded {len(df)} records")
    print(f"   Columns: {list(df.columns)}")
except Exception as e:
    print(f"   ✗ Error loading data: {e}")
    raise

# Examine data structure
print(f"\n[2/6] Data Structure Analysis:")
print(f"   Shape: {df.shape}")
print(f"   Columns: {df.columns.tolist()}")
print(f"\nFirst few rows:")
print(df.head(10))
print(f"\nData types:")
print(df.dtypes)
print(f"\nBasic statistics:")
print(df.describe())

# Clean and prepare data
print(f"\n[3/6] Data Cleaning and Preparation:")

# Standardize column names
df.columns = df.columns.str.strip()
print(f"   Standardized column names: {df.columns.tolist()}")

# Check for missing values
print(f"\n   Missing values:")
print(df.isnull().sum())

# Filter for IQDMA at 10,000 nM if multiple compounds/concentrations exist
if 'Compound Name' in df.columns:
    unique_compounds = df['Compound Name'].unique()
    print(f"\n   Unique compounds: {unique_compounds}")

if 'Compound Concentration (nM)' in df.columns:
    unique_conc = df['Compound Concentration (nM)'].unique()
    print(f"   Unique concentrations: {unique_conc}")
    # Filter for 10,000 nM
    df = df[df['Compound Concentration (nM)'] == 10000].copy()
    print(f"   ✓ Filtered to 10,000 nM: {len(df)} records")

# Calculate inhibition percentage
df['Inhibition_Percent'] = 100 - df['Percent Control']
print(f"\n   ✓ Calculated Inhibition_Percent = 100 - Percent Control")

# Sort by inhibition (strongest first)
df_sorted = df.sort_values('Inhibition_Percent', ascending=False).copy()

print(f"\n   Top 10 inhibited kinases:")
for idx, row in df_sorted.head(10).iterrows():
    gene = row.get('DiscoveRx Gene Symbol', row.get('Entrez Gene Symbol', 'Unknown'))
    inh = row['Inhibition_Percent']
    pc = row['Percent Control']
    print(f"      {gene}: {inh:.1f}% inhibition (Percent Control: {pc:.1f}%)")

# Statistical Analysis
print(f"\n[4/6] Statistical Analysis:")

# Calculate key statistics
mean_inh = df_sorted['Inhibition_Percent'].mean()
median_inh = df_sorted['Inhibition_Percent'].median()
std_inh = df_sorted['Inhibition_Percent'].std()
q75 = df_sorted['Inhibition_Percent'].quantile(0.75)
q90 = df_sorted['Inhibition_Percent'].quantile(0.90)
q95 = df_sorted['Inhibition_Percent'].quantile(0.95)

print(f"   Mean inhibition: {mean_inh:.2f}%")
print(f"   Median inhibition: {median_inh:.2f}%")
print(f"   Std deviation: {std_inh:.2f}%")
print(f"   75th percentile: {q75:.2f}%")
print(f"   90th percentile: {q90:.2f}%")
print(f"   95th percentile: {q95:.2f}%")

# Define significance thresholds
thresholds = {
    'strong_inhibition': 50,  # >50% inhibition (Percent Control <50%)
    'moderate_inhibition': 30,  # >30% inhibition (Percent Control <70%)
    'mild_inhibition': 20,  # >20% inhibition (Percent Control <80%)
}

print(f"\n[5/6] Identifying Significant Hits:")

results = {}
for category, threshold in thresholds.items():
    hits = df_sorted[df_sorted['Inhibition_Percent'] >= threshold].copy()
    results[category] = hits
    print(f"\n   {category.replace('_', ' ').title()} (≥{threshold}% inhibition):")
    print(f"      Count: {len(hits)} kinases")
    if len(hits) > 0:
        genes = hits.get('DiscoveRx Gene Symbol', hits.get('Entrez Gene Symbol', pd.Series()))
        print(f"      Kinases: {', '.join(genes.head(20).tolist())}")
        if len(hits) > 20:
            print(f"      ... and {len(hits)-20} more")

# Create comprehensive summary table
print(f"\n[6/6] Exporting Results:")

# Main results table
output_file = f"{OUTPUT_DIR}/tables/kinome_screen_complete_results.csv"
df_sorted.to_csv(output_file, index=False)
print(f"   ✓ Complete results: {output_file}")

# Top hits table (>20% inhibition)
top_hits = df_sorted[df_sorted['Inhibition_Percent'] >= 20].copy()
output_file = f"{OUTPUT_DIR}/tables/kinome_screen_top_hits.csv"
top_hits.to_csv(output_file, index=False)
print(f"   ✓ Top hits table: {output_file}")

# Strong hits (>50% inhibition)
strong_hits = df_sorted[df_sorted['Inhibition_Percent'] >= 50].copy()
output_file = f"{OUTPUT_DIR}/tables/kinome_screen_strong_hits.csv"
strong_hits.to_csv(output_file, index=False)
print(f"   ✓ Strong hits: {output_file}")

# Statistical summary table
stats_summary = pd.DataFrame({
    'Metric': ['Total Kinases Tested', 'Mean Inhibition (%)', 'Median Inhibition (%)',
               'Std Deviation (%)', '75th Percentile (%)', '90th Percentile (%)', '95th Percentile (%)',
               'Strong Hits (>50%)', 'Moderate Hits (>30%)', 'Mild Hits (>20%)'],
    'Value': [len(df_sorted), f"{mean_inh:.2f}", f"{median_inh:.2f}",
              f"{std_inh:.2f}", f"{q75:.2f}", f"{q90:.2f}", f"{q95:.2f}",
              len(results['strong_inhibition']), len(results['moderate_inhibition']),
              len(results['mild_inhibition'])]
})
output_file = f"{OUTPUT_DIR}/tables/statistical_summary.csv"
stats_summary.to_csv(output_file, index=False)
print(f"   ✓ Statistical summary: {output_file}")

# Export cleaned data for other agents
output_file = f"{OUTPUT_DIR}/data/cleaned_kinome_data.csv"
df_sorted.to_csv(output_file, index=False)
print(f"   ✓ Cleaned data for downstream agents: {output_file}")

# Export data in pickle format for Python agents
output_file = f"{OUTPUT_DIR}/data/cleaned_kinome_data.pkl"
df_sorted.to_pickle(output_file)
print(f"   ✓ Pickle format: {output_file}")

print("\n" + "=" * 80)
print("AGENT 1: DATA ANALYSIS COMPLETE")
print("=" * 80)
print(f"\nKEY FINDINGS:")
print(f"  • Total kinases tested: {len(df_sorted)}")
print(f"  • Strong inhibition (>50%): {len(results['strong_inhibition'])} kinases")
print(f"  • Moderate inhibition (>30%): {len(results['moderate_inhibition'])} kinases")
print(f"  • Mild inhibition (>20%): {len(results['mild_inhibition'])} kinases")
print(f"  • Mean inhibition: {mean_inh:.2f}%")
print(f"\nTop 5 most inhibited kinases:")
for idx, row in df_sorted.head(5).iterrows():
    gene = row.get('DiscoveRx Gene Symbol', row.get('Entrez Gene Symbol', 'Unknown'))
    inh = row['Inhibition_Percent']
    print(f"  {gene}: {inh:.1f}% inhibition")

print("\n✓ All data files exported and ready for downstream agents")
