#!/bin/bash
#===============================================================================
# Phase 4 Final Stage: BSA/FBS Contamination Assessment
# IQDMA Dose-Response CTCL Proteomics Analysis
#===============================================================================
#
# Purpose: Assess bovine FBS contamination in SeAx CTCL proteomics data
#          Despite PBS washes, trace FBS proteins may remain
#
# Input:   - tmt_protein_matrix_v2.35_qrilc_log2.tsv (QRILC-imputed data)
#          - bovine_fbs_contaminants.fasta (user's existing 14-entry database)
#
# Output:  - bsa_contamination_report.tsv
#          - bsa_qc_plot.png
#          - bovine_proteins_detected.tsv
#          - contamination_summary.txt
#
#===============================================================================

set -e

# Configuration - run from pxd035699_SPS_deep_2025 directory
BASE_DIR="${1:-.}"
INPUT_FILE="${2:-phase4_quantification_v22_qrilc/tmt_protein_matrix_v2.35_qrilc_log2.tsv}"
CONTAMINANT_DB="${3:-databases/bovine_fbs_contaminants.fasta}"
OUTPUT_DIR="${4:-phase4_contamination_assessment}"

echo "============================================================"
echo "Phase 4 Final Stage: BSA/FBS Contamination Assessment"
echo "============================================================"
echo "Base directory:      $BASE_DIR"
echo "Input file:          $INPUT_FILE"
echo "Contaminant DB:      $CONTAMINANT_DB"
echo "Output directory:    $OUTPUT_DIR"
echo ""

cd "$BASE_DIR"
mkdir -p "$OUTPUT_DIR"

# Verify input files exist
if [ ! -f "$INPUT_FILE" ]; then
    echo "ERROR: Input file not found: $INPUT_FILE"
    exit 1
fi

if [ ! -f "$CONTAMINANT_DB" ]; then
    echo "ERROR: Contaminant database not found: $CONTAMINANT_DB"
    exit 1
fi

echo "✓ Input file found: $INPUT_FILE"
echo "✓ Contaminant database found: $CONTAMINANT_DB"
echo ""

#===============================================================================
# Run contamination analysis
#===============================================================================
echo "[Phase 4] Running BSA/FBS contamination analysis..."

python3 << 'PYTHON_SCRIPT'
import pandas as pd
import numpy as np
import sys
import os
import re
from pathlib import Path

# Configuration from environment
base_dir = os.environ.get('BASE_DIR', '/mnt/data/proteomics/analysis/pxd035699_SPS_deep_2025')
input_file = os.environ.get('INPUT_FILE', 'phase4_quantification_v22_qrilc/tmt_protein_matrix_v2.35_qrilc_log2.tsv')
contaminant_db = os.environ.get('CONTAMINANT_DB', 'databases/bovine_fbs_contaminants.fasta')
output_dir = os.environ.get('OUTPUT_DIR', 'phase4_contamination_assessment')

input_path = Path(base_dir) / input_file
db_path = Path(base_dir) / contaminant_db
output_path = Path(base_dir) / output_dir

print(f"  Input: {input_path}")
print(f"  Database: {db_path}")
print(f"  Output: {output_path}")

#-------------------------------------------------------------------------------
# Parse bovine contaminant database (user's existing FASTA)
#-------------------------------------------------------------------------------
print("\n  Loading bovine FBS contaminant database...")
contaminants = {}

with open(db_path, 'r') as f:
    current_id = None
    for line in f:
        line = line.strip()
        if line.startswith('>'):
            # Parse FASTA header: >sp|P02769|ALBU_BOVIN Description
            match = re.search(r'\|([A-Z0-9]+_BOVIN)', line)
            if match:
                uniprot_id = match.group(1)
            else:
                # Try alternative format
                match = re.search(r'>([A-Z0-9]+_BOVIN)', line)
                uniprot_id = match.group(1) if match else line[1:].split()[0]
            
            # Extract description
            parts = line.split(' ', 1)
            description = parts[1] if len(parts) > 1 else uniprot_id
            
            # Categorize by common FBS contaminant types
            if 'Albumin' in description or 'ALBU' in uniprot_id:
                category = 'Primary_Serum'
                gene = 'ALB'
            elif 'Transferrin' in description or 'TRFE' in uniprot_id:
                category = 'Primary_Serum'
                gene = 'TF'
            elif 'Fetuin' in description or 'FETUA' in uniprot_id:
                category = 'Primary_Serum'
                gene = 'AHSG'
            elif 'Fibrinogen' in description or 'FIB' in uniprot_id:
                category = 'Clotting_Factor'
                gene = 'FGA/FGB/FGG'
            elif 'Hemoglobin' in description or 'HB' in uniprot_id:
                category = 'RBC_Contamination'
                gene = 'HBA/HBB'
            elif 'Apolipoprotein' in description or 'APO' in uniprot_id:
                category = 'Serum_Lipoprotein'
                gene = 'APOA1/APOA2'
            elif 'Complement' in description or 'CO3' in uniprot_id:
                category = 'Serum_Complement'
                gene = 'C3'
            elif 'Keratin' in description or 'K1C' in uniprot_id or 'K2C' in uniprot_id:
                category = 'Surface_Contamination'
                gene = 'KRT'
            else:
                category = 'Other_Serum'
                gene = 'Unknown'
            
            contaminants[uniprot_id] = {
                'gene': gene,
                'description': description[:50],
                'category': category
            }

print(f"    Loaded {len(contaminants)} bovine contaminants from user database")
for uid in list(contaminants.keys())[:5]:
    print(f"      - {uid}: {contaminants[uid]['category']}")
if len(contaminants) > 5:
    print(f"      ... and {len(contaminants)-5} more")

#-------------------------------------------------------------------------------
# Load protein matrix
#-------------------------------------------------------------------------------
print("\n  Loading protein matrix...")
try:
    df = pd.read_csv(input_path, sep='\t')
    print(f"    Loaded {len(df)} proteins")
except FileNotFoundError:
    print(f"  ERROR: Input file not found: {input_path}")
    sys.exit(1)

# Identify protein ID column
protein_col = df.columns[0]
print(f"    Protein ID column: {protein_col}")

# Identify intensity columns (numeric columns)
intensity_cols = [col for col in df.columns if col != protein_col and df[col].dtype in ['float64', 'int64']]
print(f"    Intensity columns: {len(intensity_cols)}")

#-------------------------------------------------------------------------------
# Search for bovine proteins in dataset
#-------------------------------------------------------------------------------
print("\n  Searching for bovine proteins...")

bovine_pattern = re.compile(r'_BOVIN', re.IGNORECASE)

bovine_rows = []
human_rows = []

for idx, row in df.iterrows():
    protein_id = str(row[protein_col])
    if bovine_pattern.search(protein_id):
        bovine_rows.append(idx)
    else:
        human_rows.append(idx)

print(f"    Bovine proteins found: {len(bovine_rows)}")
print(f"    Human proteins found: {len(human_rows)}")

#-------------------------------------------------------------------------------
# Extract bovine protein data
#-------------------------------------------------------------------------------
bovine_df = df.iloc[bovine_rows].copy() if bovine_rows else pd.DataFrame()
human_df = df.iloc[human_rows].copy()

bovine_report = []

if len(bovine_df) > 0:
    print("\n  Detected bovine proteins:")
    for idx, row in bovine_df.iterrows():
        protein_id = str(row[protein_col])
        
        # Extract UniProt ID
        uniprot_match = re.search(r'([A-Z0-9]+_BOVIN)', protein_id)
        uniprot_id = uniprot_match.group(1) if uniprot_match else protein_id
        
        # Get intensities
        intensities = row[intensity_cols].values.astype(float)
        mean_intensity = np.nanmean(intensities)
        max_intensity = np.nanmax(intensities)
        min_intensity = np.nanmin(intensities)
        cv = np.nanstd(intensities) / mean_intensity * 100 if mean_intensity > 0 else np.nan
        
        # Check if known contaminant
        contaminant_info = contaminants.get(uniprot_id, {})
        category = contaminant_info.get('category', 'Unknown')
        gene = contaminant_info.get('gene', 'Unknown')
        description = contaminant_info.get('description', uniprot_id)
        
        bovine_report.append({
            'Protein_ID': protein_id,
            'UniProt_ID': uniprot_id,
            'Gene': gene,
            'Description': description,
            'Category': category,
            'Mean_log2_Intensity': round(mean_intensity, 3),
            'Min_log2_Intensity': round(min_intensity, 3),
            'Max_log2_Intensity': round(max_intensity, 3),
            'CV_percent': round(cv, 1),
            'n_samples': int(np.sum(~np.isnan(intensities)))
        })
        
        print(f"      {uniprot_id}: {gene} ({category}) - Mean: {mean_intensity:.2f}")

#-------------------------------------------------------------------------------
# Calculate BSA Contamination Index (BCI)
#-------------------------------------------------------------------------------
print("\n  Calculating BSA Contamination Index (BCI)...")

bsa_row = None
for idx, row in df.iterrows():
    if 'ALBU_BOVIN' in str(row[protein_col]):
        bsa_row = row
        break

bci_results = []

if bsa_row is not None:
    bsa_intensities = bsa_row[intensity_cols].values.astype(float)
    
    human_medians = []
    for col in intensity_cols:
        human_values = human_df[col].values.astype(float)
        human_medians.append(np.nanmedian(human_values))
    
    for i, col in enumerate(intensity_cols):
        bsa_int = bsa_intensities[i]
        human_med = human_medians[i]
        
        if not np.isnan(bsa_int) and human_med > 0:
            bci = bsa_int - human_med
        else:
            bci = np.nan
        
        if np.isnan(bci):
            status = 'No_BSA_Detected'
        elif bci < 0:
            status = 'LOW'
        elif bci <= 2:
            status = 'MODERATE'
        else:
            status = 'HIGH'
        
        bci_results.append({
            'Channel': col,
            'BSA_log2_Intensity': round(bsa_int, 3) if not np.isnan(bsa_int) else 'NA',
            'Median_Human_log2': round(human_med, 3),
            'BCI': round(bci, 3) if not np.isnan(bci) else 'NA',
            'Status': status
        })
        
    print(f"    BSA detected with mean intensity: {np.nanmean(bsa_intensities):.2f}")
else:
    print("    BSA (ALBU_BOVIN) not detected in dataset - excellent!")
    for col in intensity_cols:
        human_values = human_df[col].values.astype(float)
        human_med = np.nanmedian(human_values)
        bci_results.append({
            'Channel': col,
            'BSA_log2_Intensity': 'Not_Detected',
            'Median_Human_log2': round(human_med, 3),
            'BCI': 'NA',
            'Status': 'No_BSA_Detected'
        })

#-------------------------------------------------------------------------------
# Calculate overall contamination metrics
#-------------------------------------------------------------------------------
total_proteins = len(df)
bovine_proteins = len(bovine_rows)
human_proteins = len(human_rows)
contamination_rate = bovine_proteins / total_proteins * 100 if total_proteins > 0 else 0

if len(bovine_df) > 0 and len(human_df) > 0:
    bovine_total_linear = np.nansum(2**bovine_df[intensity_cols].values.astype(float))
    human_total_linear = np.nansum(2**human_df[intensity_cols].values.astype(float))
    bovine_signal_fraction = bovine_total_linear / (bovine_total_linear + human_total_linear) * 100
else:
    bovine_signal_fraction = 0

#-------------------------------------------------------------------------------
# Generate reports
#-------------------------------------------------------------------------------
print("\n  Generating reports...")

# 1. Bovine proteins detected
if bovine_report:
    bovine_df_report = pd.DataFrame(bovine_report)
    bovine_df_report = bovine_df_report.sort_values('Mean_log2_Intensity', ascending=False)
    bovine_df_report.to_csv(output_path / 'bovine_proteins_detected.tsv', sep='\t', index=False)
    print(f"    Saved: bovine_proteins_detected.tsv ({len(bovine_report)} proteins)")
else:
    pd.DataFrame(columns=['Protein_ID', 'UniProt_ID', 'Gene', 'Description', 'Category', 
                         'Mean_log2_Intensity', 'Min_log2_Intensity', 'Max_log2_Intensity', 
                         'CV_percent', 'n_samples']).to_csv(
        output_path / 'bovine_proteins_detected.tsv', sep='\t', index=False)
    print("    Saved: bovine_proteins_detected.tsv (0 proteins - CLEAN!)")

# 2. BCI report
bci_df = pd.DataFrame(bci_results)
bci_df.to_csv(output_path / 'bsa_contamination_report.tsv', sep='\t', index=False)
print(f"    Saved: bsa_contamination_report.tsv")

# 3. Summary report
with open(output_path / 'contamination_summary.txt', 'w') as f:
    f.write("=" * 70 + "\n")
    f.write("PHASE 4 FINAL: BSA/FBS CONTAMINATION ASSESSMENT\n")
    f.write("IQDMA Dose-Response CTCL Proteomics (SeAx cells)\n")
    f.write("=" * 70 + "\n\n")
    
    f.write("OVERALL STATISTICS\n")
    f.write("-" * 40 + "\n")
    f.write(f"Total proteins in dataset:      {total_proteins:,}\n")
    f.write(f"Human proteins:                 {human_proteins:,} ({100-contamination_rate:.2f}%)\n")
    f.write(f"Bovine proteins detected:       {bovine_proteins:,} ({contamination_rate:.2f}%)\n")
    f.write(f"Bovine signal contribution:     {bovine_signal_fraction:.4f}%\n\n")
    
    f.write("CONTAMINATION ASSESSMENT\n")
    f.write("-" * 40 + "\n")
    
    if contamination_rate == 0:
        f.write("Status: ✓ CLEAN - No bovine proteins detected\n")
        f.write("Assessment: Excellent sample preparation\n")
    elif contamination_rate < 0.5:
        f.write("Status: ✓ MINIMAL - Trace contamination only\n")
        f.write("Assessment: Acceptable for quantitative analysis\n")
    elif contamination_rate < 2:
        f.write("Status: ⚠ LOW - Minor contamination present\n")
        f.write("Assessment: Consider filtering bovine proteins\n")
    elif contamination_rate < 5:
        f.write("Status: ⚠ MODERATE - Notable contamination\n")
        f.write("Assessment: Filter bovine proteins, verify normalization\n")
    else:
        f.write("Status: ✗ HIGH - Significant contamination\n")
        f.write("Assessment: Review sample preparation protocol\n")
    
    f.write("\nBSA CONTAMINATION INDEX (BCI) BY CHANNEL\n")
    f.write("-" * 40 + "\n")
    f.write("BCI = log2(BSA) - log2(median_human)\n")
    f.write("  BCI < 0:    LOW (proceed)\n")
    f.write("  BCI 0-2:    MODERATE (flag)\n")
    f.write("  BCI > 2:    HIGH (consider correction)\n\n")
    
    for result in bci_results:
        f.write(f"  {result['Channel']:12s} BCI: {str(result['BCI']):8s} Status: {result['Status']}\n")
    
    if bovine_report:
        f.write("\nDETECTED BOVINE PROTEINS\n")
        f.write("-" * 40 + "\n")
        for protein in sorted(bovine_report, key=lambda x: x['Mean_log2_Intensity'], reverse=True):
            f.write(f"  {protein['UniProt_ID']:15s} {protein['Category']:20s} Mean: {protein['Mean_log2_Intensity']:.2f}\n")
    
    f.write("\n" + "=" * 70 + "\n")
    f.write("RECOMMENDATIONS\n")
    f.write("-" * 40 + "\n")
    
    if contamination_rate == 0:
        f.write("• No action required - dataset is clean\n")
        f.write("• Proceed directly to differential expression analysis\n")
    else:
        f.write("• Filter bovine proteins before differential expression\n")
        f.write("• Use human-only matrix for pathway analysis\n")
        if bovine_signal_fraction > 1:
            f.write("• Consider BSA-based normalization\n")
    
    f.write("\n" + "=" * 70 + "\n")

print(f"    Saved: contamination_summary.txt")

# 4. Human-only matrix (if contamination detected)
if bovine_proteins > 0:
    print("\n  Creating human-only protein matrix...")
    human_df.to_csv(output_path / 'tmt_protein_matrix_human_only.tsv', sep='\t', index=False)
    print(f"    Saved: tmt_protein_matrix_human_only.tsv ({len(human_df)} proteins)")

#-------------------------------------------------------------------------------
# Generate QC plot
#-------------------------------------------------------------------------------
print("\n  Generating QC plot...")

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

fig, axes = plt.subplots(2, 2, figsize=(14, 10))
fig.suptitle('Phase 4: BSA/FBS Contamination Assessment\nIQDMA CTCL Proteomics (SeAx)', 
             fontsize=14, fontweight='bold')

# Plot 1: BCI by channel
ax1 = axes[0, 0]
bci_values = pd.to_numeric(bci_df['BCI'], errors='coerce')
channels = bci_df['Channel'].values

if not bci_values.isna().all():
    colors = ['green' if v < 0 else 'orange' if v <= 2 else 'red' 
              for v in bci_values.fillna(-10)]
    ax1.bar(range(len(channels)), bci_values.fillna(0), color=colors, edgecolor='black')
    ax1.axhline(y=0, color='green', linestyle='--', linewidth=1, label='Low threshold')
    ax1.axhline(y=2, color='red', linestyle='--', linewidth=1, label='High threshold')
    ax1.set_xticks(range(len(channels)))
    ax1.set_xticklabels(channels, rotation=45, ha='right', fontsize=8)
    ax1.set_ylabel('BSA Contamination Index (BCI)')
    ax1.legend(loc='upper right', fontsize=8)
else:
    ax1.text(0.5, 0.5, 'No BSA Detected\n(Clean Sample!)', 
            ha='center', va='center', fontsize=14, transform=ax1.transAxes,
            bbox=dict(boxstyle='round', facecolor='lightgreen', alpha=0.8))
ax1.set_title('BCI by TMT Channel')

# Plot 2: Contamination pie chart
ax2 = axes[0, 1]
if bovine_proteins > 0:
    ax2.pie([human_proteins, bovine_proteins], 
            labels=[f'Human\n({human_proteins:,})', f'Bovine\n({bovine_proteins})'],
            autopct='%1.2f%%', colors=['steelblue', 'coral'], startangle=90)
else:
    ax2.pie([1], labels=['Human (100%)'], colors=['steelblue'], startangle=90)
ax2.set_title('Protein Composition')

# Plot 3: Bovine proteins by category
ax3 = axes[1, 0]
if bovine_report:
    categories = pd.DataFrame(bovine_report)['Category'].value_counts()
    ax3.barh(range(len(categories)), categories.values, color='coral', edgecolor='black')
    ax3.set_yticks(range(len(categories)))
    ax3.set_yticklabels(categories.index, fontsize=9)
    ax3.set_xlabel('Count')
    ax3.set_title('Bovine Proteins by Category')
else:
    ax3.text(0.5, 0.5, 'No Contamination', ha='center', va='center', fontsize=14,
            transform=ax3.transAxes, bbox=dict(boxstyle='round', facecolor='lightgreen', alpha=0.8))
    ax3.set_title('Bovine Proteins by Category')

# Plot 4: Summary text
ax4 = axes[1, 1]
ax4.axis('off')
summary_text = f"""
CONTAMINATION SUMMARY
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

Total Proteins:       {total_proteins:,}
Human Proteins:       {human_proteins:,}
Bovine Proteins:      {bovine_proteins}
Contamination Rate:   {contamination_rate:.3f}%
Signal Contribution:  {bovine_signal_fraction:.4f}%

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
"""
if bovine_proteins == 0:
    summary_text += "\n✓ CLEAN - No FBS contamination!"
elif contamination_rate < 0.5:
    summary_text += "\n✓ MINIMAL - Acceptable"
else:
    summary_text += "\n⚠ Filter bovine proteins"

ax4.text(0.1, 0.9, summary_text, transform=ax4.transAxes, fontsize=11,
        verticalalignment='top', fontfamily='monospace',
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

plt.tight_layout()
plt.savefig(output_path / 'bsa_qc_plot.png', dpi=150, bbox_inches='tight')
plt.savefig(output_path / 'bsa_qc_plot.pdf', bbox_inches='tight')
print(f"    Saved: bsa_qc_plot.png/pdf")

#-------------------------------------------------------------------------------
# Final summary
#-------------------------------------------------------------------------------
print("\n" + "=" * 60)
print("PHASE 4 CONTAMINATION ASSESSMENT COMPLETE")
print("=" * 60)
print(f"Total proteins:        {total_proteins:,}")
print(f"Bovine contamination:  {bovine_proteins} ({contamination_rate:.3f}%)")
print(f"Signal contribution:   {bovine_signal_fraction:.4f}%")

if contamination_rate == 0:
    print("\n✓ CLEAN - No bovine proteins detected!")
elif contamination_rate < 0.5:
    print(f"\n✓ MINIMAL - {bovine_proteins} bovine proteins (acceptable)")
else:
    print(f"\n⚠ WARNING - {bovine_proteins} bovine proteins detected")

print("=" * 60)

PYTHON_SCRIPT

echo ""
echo "============================================================"
echo "Phase 4 Final Stage Complete"
echo "============================================================"
echo ""
echo "Output files in: $OUTPUT_DIR/"
ls -la "$OUTPUT_DIR/"
echo ""
echo "Next: Review contamination_summary.txt, then proceed to Phase 5"
echo "============================================================"
