#!/usr/bin/env python3
"""
Phase 3: AI Spectral Validation for Variant Rescue Candidates

This script:
1. Extracts candidates at 5% FDR from Phase 2 Percolator output
2. Parses peptide sequences and modifications
3. Maps peptides to variant proteins
4. Determines if peptides contain mutation sites
5. Prepares input for Koina/Prosit API queries

Author: Claude Code
Date: 2025-12-08
"""

import os
import re
import json
from collections import defaultdict

def parse_modified_peptide(peptide_str):
    """
    Parse MSFragger-style modified peptide notation.

    Example: R.n[229.1629]LENWITSLAESQLQTR2.Q
    Returns: (prev_aa, sequence, charge, next_aa, modifications)
    """
    # Pattern: PREV.n[mod]SEQUENCE[mods]CHARGE.NEXT
    match = re.match(r'([A-Z\-])\.(.+?)(\d+)\.([A-Z\-])', peptide_str)
    if not match:
        return None, peptide_str, 2, None, []

    prev_aa = match.group(1)
    modified_seq = match.group(2)
    charge = int(match.group(3))
    next_aa = match.group(4)

    # Extract clean sequence and modifications
    modifications = []
    clean_seq = ""
    pos = 0
    i = 0

    while i < len(modified_seq):
        if modified_seq[i] == 'n':
            # N-terminal modification
            if i+1 < len(modified_seq) and modified_seq[i+1] == '[':
                end = modified_seq.find(']', i)
                mod_mass = float(modified_seq[i+2:end])
                modifications.append(('N-term', 0, mod_mass))
                i = end + 1
            else:
                i += 1
        elif modified_seq[i] == '[':
            # Side-chain modification
            end = modified_seq.find(']', i)
            mod_mass = float(modified_seq[i+1:end])
            modifications.append((clean_seq[-1] if clean_seq else 'N-term', pos, mod_mass))
            i = end + 1
        elif modified_seq[i].isupper():
            clean_seq += modified_seq[i]
            pos += 1
            i += 1
        else:
            i += 1

    return prev_aa, clean_seq, charge, next_aa, modifications


def parse_protein_ids(protein_str):
    """
    Parse semicolon-separated protein IDs.

    Example: VARIANT|STAT3_Y640F|JAK_STAT_hotspot;VARIANT|STAT3_D661Y|JAK_STAT_hotspot;
    Returns: List of (gene, mutation, category) tuples
    """
    variants = []
    for protein in protein_str.split(';'):
        protein = protein.strip()
        if not protein or not protein.startswith('VARIANT|'):
            continue
        parts = protein.split('|')
        if len(parts) >= 3:
            variant_id = parts[1]  # e.g., "STAT3_Y640F"
            category = parts[2]

            # Parse gene and mutation
            match = re.match(r'([A-Z0-9]+)_([A-Z]\d+[A-Z*])', variant_id)
            if match:
                gene = match.group(1)
                mutation = match.group(2)
                variants.append((gene, mutation, category))

    return variants


def check_if_peptide_contains_mutation(peptide_seq, gene, mutation, variant_db_path):
    """
    Check if the peptide sequence spans the mutation position.

    This requires mapping the peptide to the full protein sequence
    and checking if the mutation position falls within the peptide.
    """
    # For now, we'll note that peptides matching MULTIPLE variants
    # are likely from conserved/shared regions NOT containing mutations
    # This is the critical insight from Phase 2 analysis
    return False  # Placeholder - needs protein sequence mapping


def extract_candidates(percolator_file, fdr_threshold=0.05):
    """
    Extract candidates from Percolator output at specified FDR.
    """
    candidates = []

    with open(percolator_file, 'r') as f:
        header = f.readline().strip().split('\t')

        # Find column indices
        psm_idx = header.index('PSMId')
        score_idx = header.index('score')
        qval_idx = header.index('q-value')
        pep_idx = header.index('posterior_error_prob')
        peptide_idx = header.index('peptide')
        protein_idx = header.index('proteinIds')

        for line in f:
            fields = line.strip().split('\t')

            try:
                qval = float(fields[qval_idx])
            except (ValueError, IndexError):
                continue

            if qval > fdr_threshold:
                continue

            psm_id = fields[psm_idx]
            score = float(fields[score_idx])
            pep = float(fields[pep_idx])
            peptide = fields[peptide_idx]
            proteins = fields[protein_idx]

            # Parse peptide
            prev_aa, clean_seq, charge, next_aa, mods = parse_modified_peptide(peptide)

            # Parse variants
            variants = parse_protein_ids(proteins)

            candidates.append({
                'psm_id': psm_id,
                'score': score,
                'q_value': qval,
                'pep': pep,
                'peptide_raw': peptide,
                'peptide_clean': clean_seq,
                'charge': charge,
                'prev_aa': prev_aa,
                'next_aa': next_aa,
                'modifications': mods,
                'variants': variants,
                'num_variants': len(variants),
                'genes': list(set(v[0] for v in variants)),
                'fraction': psm_id.split('.')[0].split('_')[-1]
            })

    return candidates


def analyze_candidates(candidates):
    """
    Analyze candidate peptides for variant specificity.
    """
    print("=" * 70)
    print("PHASE 3: AI SPECTRAL VALIDATION - CANDIDATE ANALYSIS")
    print("=" * 70)
    print()

    # Summary statistics
    unique_peptides = set(c['peptide_clean'] for c in candidates)
    genes_hit = set()
    for c in candidates:
        genes_hit.update(c['genes'])

    print(f"Total PSMs at 5% FDR: {len(candidates)}")
    print(f"Unique peptide sequences: {len(unique_peptides)}")
    print(f"Genes represented: {sorted(genes_hit)}")
    print()

    # Group by peptide
    peptide_groups = defaultdict(list)
    for c in candidates:
        peptide_groups[c['peptide_clean']].append(c)

    print("=" * 70)
    print("PEPTIDE-BY-PEPTIDE ANALYSIS")
    print("=" * 70)
    print()

    results = []

    for peptide, psms in sorted(peptide_groups.items(), key=lambda x: -len(x[1])):
        print(f"Peptide: {peptide}")
        print(f"  PSM count: {len(psms)}")
        print(f"  Charge: {psms[0]['charge']}")
        print(f"  Best q-value: {min(p['q_value'] for p in psms):.4f}")
        print(f"  Best PEP: {min(p['pep'] for p in psms):.4f}")

        # Collect all variants this peptide matches
        all_variants = set()
        all_genes = set()
        for p in psms:
            for v in p['variants']:
                all_variants.add(v)
                all_genes.add(v[0])

        print(f"  Genes matched: {sorted(all_genes)}")
        print(f"  Variant entries matched: {len(all_variants)}")

        # Critical analysis: if peptide matches MULTIPLE variants of the SAME gene,
        # it's likely from a conserved region that doesn't contain any mutation
        if len(all_variants) > 1:
            print(f"  *** SHARED REGION - Matches {len(all_variants)} variant entries ***")
            print(f"  *** This peptide likely does NOT contain a mutation site ***")
            is_variant_specific = False
        else:
            print(f"  >>> SINGLE VARIANT - Potentially mutation-specific <<<")
            is_variant_specific = True

        # List specific variants
        print(f"  Variants:")
        for gene, mut, cat in sorted(all_variants):
            print(f"    - {gene} {mut} ({cat})")

        results.append({
            'peptide': peptide,
            'psm_count': len(psms),
            'charge': psms[0]['charge'],
            'best_qval': min(p['q_value'] for p in psms),
            'best_pep': min(p['pep'] for p in psms),
            'genes': sorted(all_genes),
            'variants': sorted(all_variants),
            'num_variants_matched': len(all_variants),
            'is_variant_specific': is_variant_specific,
            'modifications': psms[0]['modifications'],
            'psm_ids': [p['psm_id'] for p in psms]
        })

        print()

    return results


def prepare_koina_input(results, output_dir):
    """
    Prepare input files for Koina/Prosit API queries.
    """
    koina_input = []

    for r in results:
        # Clean sequence for Koina (no modifications in sequence, passed separately)
        peptide = r['peptide']
        charge = r['charge']

        # Parse modifications for Prosit format
        # TMT: +229.1629 on N-term and K
        # CAM: +57.0215 on C
        # Deamidation: +0.984 on N, Q
        # Oxidation: +15.995 on M

        entry = {
            'peptide_sequence': peptide,
            'precursor_charge': charge,
            'collision_energy': 32,  # Typical for TMT-SPS-MS3
            'instrument_type': 'QE',  # Closest to Fusion Lumos
            'variants_matched': r['variants'],
            'is_shared_region': not r['is_variant_specific'],
            'psm_ids': r['psm_ids'],
            'best_qval': r['best_qval']
        }
        koina_input.append(entry)

    # Save for Koina query
    output_file = os.path.join(output_dir, 'phase3_koina_input.json')
    with open(output_file, 'w') as f:
        json.dump(koina_input, f, indent=2, default=str)

    print(f"\nKoina input saved to: {output_file}")
    return koina_input


def main():
    # Paths
    percolator_file = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/phase2_variant_rescue/phase2_percolator_psms_boosted.tsv"
    output_dir = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/phase3_ai_validation"

    # Create output directory
    os.makedirs(output_dir, exist_ok=True)

    # Extract candidates at 5% FDR
    print("Extracting candidates at 5% FDR...")
    candidates = extract_candidates(percolator_file, fdr_threshold=0.05)
    print(f"Found {len(candidates)} candidate PSMs")
    print()

    # Analyze candidates
    results = analyze_candidates(candidates)

    # Prepare Koina input
    koina_input = prepare_koina_input(results, output_dir)

    # Summary
    print("=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print()

    variant_specific = [r for r in results if r['is_variant_specific']]
    shared_region = [r for r in results if not r['is_variant_specific']]

    print(f"Total unique peptides: {len(results)}")
    print(f"Potentially variant-specific: {len(variant_specific)}")
    print(f"From shared regions (wild-type): {len(shared_region)}")
    print()

    if variant_specific:
        print("VARIANT-SPECIFIC CANDIDATES FOR AI VALIDATION:")
        for r in variant_specific:
            print(f"  {r['peptide']} -> {r['variants']}")
    else:
        print("*** NO VARIANT-SPECIFIC PEPTIDES FOUND ***")
        print("All peptides match multiple variant entries (shared regions)")
        print("These are wild-type peptides, NOT mutation-containing peptides")

    print()
    print("=" * 70)
    print("NEXT STEPS")
    print("=" * 70)
    print("""
For exploratory purposes, we will still query Koina/Prosit for ALL peptides:

1. Generate predicted spectra for each peptide
2. Compare with experimental spectra (requires mzML access)
3. Calculate Normalized Spectral Similarity (NSS)
4. Even for shared-region peptides, good NSS confirms identification quality

However, note that NSS validation of shared-region peptides does NOT
validate variant detection - it only confirms the peptide identification.
    """)

    # Save results
    results_file = os.path.join(output_dir, 'phase3_candidate_analysis.json')
    with open(results_file, 'w') as f:
        json.dump(results, f, indent=2, default=str)
    print(f"\nResults saved to: {results_file}")


if __name__ == "__main__":
    main()
