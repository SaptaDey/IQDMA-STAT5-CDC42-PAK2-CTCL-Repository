#!/usr/bin/env python3
"""
Generate protein summary from Tier 1 PSM data.

Creates tier1_protein.tsv with protein-level aggregation including:
- PSM count per protein
- Peptide count per protein
- Best q-value
- Protein description (if available)

Author: Claude Code
Date: 2025-12-08
"""

import os
from collections import defaultdict

def generate_protein_summary(psm_file, output_file, fdr_threshold=0.01):
    """Generate protein summary from PSM data."""

    print(f"Reading PSM file: {psm_file}")

    # Data structures
    protein_psm_count = defaultdict(int)
    protein_peptides = defaultdict(set)
    protein_best_qval = defaultdict(lambda: 1.0)

    total_psms = 0
    fdr_filtered_psms = 0

    with open(psm_file, 'r') as f:
        header = f.readline().strip().split('\t')

        # Find column indices
        qval_idx = header.index('q-value')
        peptide_idx = header.index('peptide')
        protein_idx = header.index('proteinIds')

        print(f"Column indices: q-value={qval_idx}, peptide={peptide_idx}, proteinIds={protein_idx}")

        for line in f:
            total_psms += 1
            fields = line.strip().split('\t')

            try:
                qval = float(fields[qval_idx])
            except (ValueError, IndexError):
                continue

            # Apply FDR filter
            if qval > fdr_threshold:
                continue

            fdr_filtered_psms += 1

            peptide = fields[peptide_idx]
            proteins_raw = fields[protein_idx]

            # Parse proteins (semicolon-separated)
            proteins = [p.strip() for p in proteins_raw.split(';') if p.strip()]

            for protein in proteins:
                # Skip decoys and empty entries
                if protein.startswith('rev_') or not protein:
                    continue

                protein_psm_count[protein] += 1
                protein_peptides[protein].add(peptide)

                if qval < protein_best_qval[protein]:
                    protein_best_qval[protein] = qval

    print(f"\nTotal PSMs in file: {total_psms:,}")
    print(f"PSMs at {fdr_threshold*100:.0f}% FDR: {fdr_filtered_psms:,}")
    print(f"Unique proteins identified: {len(protein_psm_count):,}")

    # Sort proteins by PSM count (descending)
    sorted_proteins = sorted(protein_psm_count.items(), key=lambda x: -x[1])

    # Write output
    print(f"\nWriting output: {output_file}")

    with open(output_file, 'w') as out:
        # Header
        out.write("protein\tpsm_count\tpeptide_count\tbest_q_value\n")

        for protein, psm_count in sorted_proteins:
            peptide_count = len(protein_peptides[protein])
            best_qval = protein_best_qval[protein]
            out.write(f"{protein}\t{psm_count}\t{peptide_count}\t{best_qval:.6e}\n")

    print(f"\nProtein summary complete!")
    print(f"Top 10 proteins by PSM count:")
    for protein, psm_count in sorted_proteins[:10]:
        peptide_count = len(protein_peptides[protein])
        print(f"  {protein}: {psm_count} PSMs, {peptide_count} peptides")

    return len(protein_psm_count), fdr_filtered_psms


if __name__ == "__main__":
    psm_file = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/tier1_canonical_raw/tier1_percolator_psms.tsv"
    output_file = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/tier1_canonical_raw/tier1_protein.tsv"

    print("=" * 60)
    print("Tier 1 Protein Summary Generator")
    print("=" * 60)
    print()

    n_proteins, n_psms = generate_protein_summary(psm_file, output_file)

    print()
    print("=" * 60)
    print("SUMMARY")
    print("=" * 60)
    print(f"Total proteins: {n_proteins:,}")
    print(f"Total PSMs (1% FDR): {n_psms:,}")
    print(f"Output: {output_file}")
