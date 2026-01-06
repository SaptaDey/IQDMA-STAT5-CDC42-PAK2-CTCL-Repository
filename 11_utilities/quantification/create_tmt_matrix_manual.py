#!/usr/bin/env python3
"""
Manual TMT Protein Matrix Creation
Aggregates TMT intensities from psm.tsv to protein level
Bypasses TMT-Integrator which has column format issues
"""

import pandas as pd
import numpy as np
import sys
from pathlib import Path

def main():
    work_dir = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/phase4_quantification_v9")
    psm_file = work_dir / "psm.tsv"

    print(f"[INFO] Reading {psm_file}")
    df = pd.read_csv(psm_file, sep='\t', low_memory=False)

    print(f"[INFO] Total PSMs in file: {len(df)}")
    print(f"[INFO] Columns: {list(df.columns)}")

    # Find TMT intensity columns
    tmt_cols = [c for c in df.columns if c.startswith('Intensity 1') and any(x in c for x in ['126', '127', '128', '129', '130', '131'])]
    print(f"[INFO] TMT columns found: {tmt_cols}")

    if not tmt_cols:
        print("[ERROR] No TMT intensity columns found!")
        sys.exit(1)

    # Sample name mapping based on annotation
    sample_mapping = {
        'Intensity 126': 'Vehicle_Rep1',
        'Intensity 127N': 'Vehicle_Rep2',
        'Intensity 127C': 'Vehicle_Rep3',
        'Intensity 128N': 'IQDMA_1uM_Rep1',
        'Intensity 128C': 'IQDMA_1uM_Rep2',
        'Intensity 129N': 'IQDMA_1uM_Rep3',
        'Intensity 129C': 'IQDMA_2.5uM_Rep1',
        'Intensity 130N': 'IQDMA_2.5uM_Rep2',
        'Intensity 130C': 'IQDMA_2.5uM_Rep3',
        'Intensity 131N': 'IQDMA_10uM_Rep1',
        'Intensity 131C': 'IQDMA_10uM_Rep2'
    }

    # Rename columns for clarity
    df = df.rename(columns=sample_mapping)
    sample_cols = list(sample_mapping.values())

    # Filter to columns we need
    required_cols = ['Protein', 'Gene', 'Peptide'] + sample_cols
    available_cols = [c for c in required_cols if c in df.columns]

    print(f"[INFO] Using columns: {available_cols}")
    df_filtered = df[available_cols].copy()

    # Remove decoys and contaminants
    if 'Is Decoy' in df.columns:
        df_filtered = df_filtered[df['Is Decoy'] == False]
    if 'Is Contaminant' in df.columns:
        df_filtered = df_filtered[df['Is Contaminant'] == False]

    # Convert TMT columns to numeric
    for col in sample_cols:
        if col in df_filtered.columns:
            df_filtered[col] = pd.to_numeric(df_filtered[col], errors='coerce')

    print(f"[INFO] PSMs after filtering: {len(df_filtered)}")

    # ============================================
    # Protein-level aggregation (median of peptides)
    # ============================================
    print("[INFO] Creating protein-level matrix...")

    # Group by protein, aggregate by median
    protein_df = df_filtered.groupby('Protein')[sample_cols].median()
    protein_df = protein_df.reset_index()

    # Remove rows with all NaN/zero
    protein_df = protein_df.dropna(subset=sample_cols, how='all')
    protein_df = protein_df[~(protein_df[sample_cols] == 0).all(axis=1)]

    # Log2 transform (add small value to avoid log(0))
    for col in sample_cols:
        protein_df[f'{col}_log2'] = np.log2(protein_df[col] + 1)

    log2_cols = [f'{col}_log2' for col in sample_cols]

    # Median centering normalization
    print("[INFO] Applying median centering normalization...")
    overall_median = protein_df[log2_cols].median().median()
    for col in log2_cols:
        col_median = protein_df[col].median()
        protein_df[col] = protein_df[col] - col_median + overall_median

    # Rename log2 columns back to sample names for output
    log2_rename = {f'{col}_log2': col for col in sample_cols}
    protein_matrix = protein_df[['Protein'] + log2_cols].rename(columns=log2_rename)

    print(f"[INFO] Proteins in matrix: {len(protein_matrix)}")

    # Save protein matrix
    output_protein = work_dir / "tmt_protein_matrix.tsv"
    protein_matrix.to_csv(output_protein, sep='\t', index=False)
    print(f"[INFO] Saved: {output_protein}")

    # ============================================
    # Gene-level aggregation
    # ============================================
    print("[INFO] Creating gene-level matrix...")

    if 'Gene' in df_filtered.columns:
        # Group by gene
        gene_df = df_filtered.groupby('Gene')[sample_cols].median()
        gene_df = gene_df.reset_index()
        gene_df = gene_df.dropna(subset=sample_cols, how='all')
        gene_df = gene_df[~(gene_df[sample_cols] == 0).all(axis=1)]

        # Log2 transform and normalize
        for col in sample_cols:
            gene_df[f'{col}_log2'] = np.log2(gene_df[col] + 1)

        overall_median = gene_df[log2_cols].median().median()
        for col in log2_cols:
            col_median = gene_df[col].median()
            gene_df[col] = gene_df[col] - col_median + overall_median

        gene_matrix = gene_df[['Gene'] + log2_cols].rename(columns=log2_rename)

        print(f"[INFO] Genes in matrix: {len(gene_matrix)}")

        output_gene = work_dir / "tmt_gene_matrix.tsv"
        gene_matrix.to_csv(output_gene, sep='\t', index=False)
        print(f"[INFO] Saved: {output_gene}")

    # ============================================
    # Peptide-level matrix (no aggregation needed)
    # ============================================
    print("[INFO] Creating peptide-level matrix...")

    peptide_df = df_filtered.groupby('Peptide')[sample_cols].median()
    peptide_df = peptide_df.reset_index()
    peptide_df = peptide_df.dropna(subset=sample_cols, how='all')
    peptide_df = peptide_df[~(peptide_df[sample_cols] == 0).all(axis=1)]

    # Log2 transform and normalize
    for col in sample_cols:
        peptide_df[f'{col}_log2'] = np.log2(peptide_df[col] + 1)

    overall_median = peptide_df[log2_cols].median().median()
    for col in log2_cols:
        col_median = peptide_df[col].median()
        peptide_df[col] = peptide_df[col] - col_median + overall_median

    peptide_matrix = peptide_df[['Peptide'] + log2_cols].rename(columns=log2_rename)

    print(f"[INFO] Peptides in matrix: {len(peptide_matrix)}")

    output_peptide = work_dir / "tmt_peptide_matrix.tsv"
    peptide_matrix.to_csv(output_peptide, sep='\t', index=False)
    print(f"[INFO] Saved: {output_peptide}")

    # ============================================
    # Summary
    # ============================================
    print("\n" + "="*60)
    print("TMT Matrix Creation Complete")
    print("="*60)
    print(f"Proteins: {len(protein_matrix)}")
    print(f"Genes: {len(gene_matrix) if 'Gene' in df_filtered.columns else 'N/A'}")
    print(f"Peptides: {len(peptide_matrix)}")
    print(f"\nOutput files:")
    print(f"  {output_protein}")
    print(f"  {output_gene}")
    print(f"  {output_peptide}")

if __name__ == "__main__":
    main()
