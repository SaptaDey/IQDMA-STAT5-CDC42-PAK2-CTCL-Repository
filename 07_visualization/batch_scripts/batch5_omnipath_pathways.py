#!/usr/bin/env python3
"""
================================================================================
BATCH 5 SUPPLEMENT: OmniPath/PROGENy Pathway Integration
================================================================================
PXD035699 IQDMA-SeAx CTCL Deep Proteomics - Phase 7 Fixes

This script retrieves pathway-protein associations from OmniPath/PROGENy
and calculates pathway activity scores using decoupler consensus method.

VERSION: 1.0 | DATE: 2025-12-20

USAGE:
    source .venv_visualization/bin/activate
    python batch5_omnipath_pathways.py

OUTPUT:
    - pathway_protein_mappings.tsv (pathway-protein network)
    - pathway_activity_scores.tsv (consensus activity per condition)
    - pathway_coverage_report.txt (overlap statistics)

REQUIREMENTS:
    pip install decoupler

================================================================================
"""

import os
import sys
import pandas as pd
import numpy as np
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent))

from config_visualization_v2 import (
    BASE_DIR, validate_base_directory,
    DOSE_ORDER, GROUP_ORDER,
    POSITION_WEIGHTS, PROTEIN_POSITIONS,
    SIGNIFICANCE_WEIGHTS, EFFECT_WEIGHTS,
    WEIGHTED_PATHWAYS,
)

# Create GROUP_LABELS from GROUP_ORDER
GROUP_LABELS = ['Vehicle', '1µM', '2.5µM', '10µM']

#===============================================================================
# DIRECTORY CONFIGURATION
#===============================================================================

OUTPUT_DIR = BASE_DIR / "analyzed_dataset_30112025" / "phase7_omnipath"
QRILC_MATRIX = BASE_DIR / "analyzed_dataset_30112025" / "phase4_quantification_v22_qrilc" / "tmt_protein_matrix_v2.35_qrilc_log2.tsv"
DECONV_MATRIX = BASE_DIR / "analyzed_dataset_30112025" / "phase4_quantification_v23_deconvolved" / "tmt_protein_matrix_v2.36_deconvolved_log2.tsv"
DE_MASTER = BASE_DIR / "analyzed_dataset_30112025" / "phase5_statistical_analysis_v5" / "differential_expression_master_v5.tsv"

#===============================================================================
# HELPER FUNCTIONS
#===============================================================================

def print_section(title):
    """Print section header."""
    print(f"\n{'='*60}")
    print(f"  {title}")
    print(f"{'='*60}")


def print_subsection(title):
    """Print subsection header."""
    print(f"\n  --- {title} ---")


def get_gene_from_protein(protein_str):
    """
    Extract gene symbol from UniProt protein string.
    Examples:
        'sp|P40763-2|STAT3_HUMAN' -> 'STAT3'
        'sp|P42229-2|STA5A_HUMAN' -> 'STAT5A' (via mapping)
    """
    if pd.isna(protein_str):
        return None

    # Extract entry name (e.g., STAT3_HUMAN)
    parts = str(protein_str).split('|')
    if len(parts) >= 3:
        entry_name = parts[-1]
        # Remove species suffix
        if '_HUMAN' in entry_name:
            gene = entry_name.replace('_HUMAN', '')
            # Handle UniProt abbreviations
            uniprot_to_gene = {
                'STA5A': 'STAT5A',
                'STA5B': 'STAT5B',
            }
            return uniprot_to_gene.get(gene, gene)

    return None


#===============================================================================
# PROGENY PATHWAY RETRIEVAL
#===============================================================================

def get_progeny_pathways(top=500):
    """
    Retrieve PROGENy pathway-protein associations.

    PROGENy provides 14 canonical pathways:
    - Androgen, EGFR, Estrogen, Hypoxia, JAK-STAT, MAPK, NFkB,
    - p53, PI3K, TGFb, TNFa, Trail, VEGF, WNT

    Args:
        top: Number of top genes per pathway (100 or 500)

    Returns:
        DataFrame with columns: source (pathway), target (gene), weight
    """
    import decoupler as dc

    print_subsection(f"Retrieving PROGENy pathways (top={top})")

    # Note: decoupler 2.x uses dc.op.progeny() instead of dc.get_progeny()
    progeny = dc.op.progeny(organism='human', top=top)

    print(f"  Pathways: {progeny['source'].nunique()}")
    print(f"  Total genes: {progeny['target'].nunique()}")
    print(f"  Pathway-gene pairs: {len(progeny)}")
    print(f"  Pathways: {sorted(progeny['source'].unique())}")

    return progeny


def add_ctcl_pathways(progeny_df):
    """
    Add CTCL-relevant pathways not in PROGENy.

    Custom pathways:
    - TCR_signaling: T-cell receptor signaling (KEGG hsa04660)
    - PAK_Rho: PAK/Rho GTPase signaling
    - Immune_checkpoint: Immune checkpoint proteins
    """
    print_subsection("Adding CTCL-specific pathways")

    custom_pathways = {
        'TCR_signaling': {
            'LCK': 1.0, 'FYN': 1.0, 'ZAP70': 1.0, 'LAT': 0.8,
            'CD3D': 0.8, 'CD3E': 0.8, 'PLCG1': 0.9, 'ITK': 0.9,
            'VAV1': 0.8, 'CARD11': 0.7, 'BCL10': 0.7, 'MALT1': 0.7,
            'NFATC1': 0.7, 'NFATC2': 0.7, 'NCK1': 0.6, 'GRB2': 0.6,
        },
        'PAK_Rho': {
            'PAK1': 1.0, 'PAK2': 1.0, 'PAK4': 0.9,
            'CDC42': 1.0, 'RAC1': 1.0, 'RAC2': 0.8,
            'RHOA': 0.9, 'RHOB': 0.7, 'RHOC': 0.7,
            'ROCK1': 0.8, 'ROCK2': 0.8,
            'LIMK1': 0.7, 'LIMK2': 0.7,
            'CFL1': 0.6, 'CFL2': 0.6,
        },
        'Immune_checkpoint': {
            'CTLA4': 1.0, 'PDCD1': 1.0, 'CD274': 1.0, 'LAG3': 0.9,
            'HAVCR2': 0.9, 'TIGIT': 0.8, 'CD28': 0.8, 'BTLA': 0.7,
            'CD80': 0.7, 'CD86': 0.7, 'ICOS': 0.6,
        },
    }

    custom_rows = []
    for pathway, genes in custom_pathways.items():
        for gene, weight in genes.items():
            custom_rows.append({
                'source': pathway,
                'target': gene,
                'weight': weight
            })
        print(f"  {pathway}: {len(genes)} genes")

    custom_df = pd.DataFrame(custom_rows)
    combined = pd.concat([progeny_df, custom_df], ignore_index=True)

    print(f"  Total pathways after addition: {combined['source'].nunique()}")

    return combined


#===============================================================================
# COVERAGE ANALYSIS
#===============================================================================

def calculate_coverage(pathway_df, dataset_genes):
    """
    Calculate overlap between pathway genes and detected proteins.

    Requirement: >30% overlap for meaningful activity inference.

    Returns:
        dict: coverage statistics per pathway
    """
    print_subsection("Calculating pathway coverage")

    coverage = {}

    for pathway in sorted(pathway_df['source'].unique()):
        pathway_genes = set(pathway_df[pathway_df['source'] == pathway]['target'])
        overlap = pathway_genes & dataset_genes

        pct = 100 * len(overlap) / len(pathway_genes) if pathway_genes else 0

        coverage[pathway] = {
            'total_genes': len(pathway_genes),
            'detected_genes': len(overlap),
            'coverage_pct': pct,
            'detected_list': sorted(list(overlap)),
        }

        status = "OK" if pct >= 30 else "LOW"
        print(f"  {pathway}: {len(overlap)}/{len(pathway_genes)} ({pct:.1f}%) [{status}]")

    return coverage


def compare_coverage_datasets(pathway_df, qrilc_genes, deconv_genes):
    """
    Compare pathway coverage between QRILC and deconvoluted datasets.

    Parameters:
    -----------
    pathway_df : DataFrame
        PROGENy pathway-gene mappings
    qrilc_genes : set
        Gene symbols detected in QRILC dataset
    deconv_genes : set
        Gene symbols detected in deconvoluted dataset

    Returns:
    --------
    DataFrame with coverage comparison statistics
    """
    print_subsection("Comparing coverage: QRILC vs Deconvoluted")

    comparison_data = []
    for pathway in sorted(pathway_df['source'].unique()):
        pathway_genes = set(pathway_df[pathway_df['source'] == pathway]['target'])

        qrilc_overlap = pathway_genes & qrilc_genes
        deconv_overlap = pathway_genes & deconv_genes

        qrilc_pct = 100 * len(qrilc_overlap) / len(pathway_genes) if pathway_genes else 0
        deconv_pct = 100 * len(deconv_overlap) / len(pathway_genes) if pathway_genes else 0

        comparison_data.append({
            'Pathway': pathway,
            'Total_Genes': len(pathway_genes),
            'QRILC_Detected': len(qrilc_overlap),
            'QRILC_Coverage_Pct': round(qrilc_pct, 1),
            'Deconv_Detected': len(deconv_overlap),
            'Deconv_Coverage_Pct': round(deconv_pct, 1),
            'Improvement_Genes': len(deconv_overlap) - len(qrilc_overlap),
            'Improvement_Pct': round(deconv_pct - qrilc_pct, 1),
        })

        status_q = "OK" if qrilc_pct >= 30 else "LOW"
        status_d = "OK" if deconv_pct >= 30 else "LOW"
        print(f"  {pathway}: QRILC {qrilc_pct:.1f}% [{status_q}] -> Deconv {deconv_pct:.1f}% [{status_d}] (+{len(deconv_overlap) - len(qrilc_overlap)})")

    return pd.DataFrame(comparison_data)


#===============================================================================
# ACTIVITY INFERENCE
#===============================================================================

def prepare_expression_matrix(qrilc_path):
    """
    Prepare expression matrix for decoupler.

    Required format: genes (rows) x samples (columns), log2 scale
    """
    print_subsection("Preparing expression matrix")

    df = pd.read_csv(qrilc_path, sep='\t')

    print(f"  Loaded: {len(df)} proteins x {len(df.columns)} columns")

    # Extract gene symbols
    df['Gene'] = df['Protein'].apply(get_gene_from_protein)

    # Get intensity columns
    intensity_cols = [c for c in df.columns if 'Intensity' in c]
    print(f"  Intensity columns: {len(intensity_cols)}")

    # Create matrix: genes x samples
    mat = df[['Gene'] + intensity_cols].copy()
    mat = mat.dropna(subset=['Gene'])
    mat = mat.set_index('Gene')

    # Handle duplicates by taking mean
    mat = mat.groupby(level=0).mean()

    # Rename columns to simpler names
    rename_map = {}
    for col in mat.columns:
        if 'Vehicle' in col:
            rename_map[col] = f"Vehicle_{col.split('_')[-1]}"
        elif '10uM' in col or '10µM' in col:
            rename_map[col] = f"IQDMA_10uM_{col.split('_')[-1]}"
        elif '2.5uM' in col or '2.5µM' in col:
            rename_map[col] = f"IQDMA_2.5uM_{col.split('_')[-1]}"
        elif '1uM' in col or '1µM' in col:
            rename_map[col] = f"IQDMA_1uM_{col.split('_')[-1]}"

    if rename_map:
        mat = mat.rename(columns=rename_map)

    print(f"  Matrix shape: {mat.shape}")
    print(f"  Samples: {list(mat.columns)}")

    return mat


def run_pathway_activity(mat, net):
    """
    Calculate pathway activity scores using decoupler consensus.

    Consensus method combines:
    - MLM (Multivariate Linear Model)
    - ULM (Univariate Linear Model)
    - WSUM (Weighted Sum)

    Returns:
        DataFrame: pathway activity scores (pathways x samples)
    """
    import decoupler as dc

    print_subsection("Running consensus activity inference")

    # Note: decoupler 2.x API uses dc.mt.decouple() + dc.mt.consensus()
    # Run decouple with consensus option
    try:
        result = dc.mt.decouple(
            mat,
            net,
            methods=['mlm', 'ulm', 'wsum'],
            cons=True,  # Include consensus
            tmin=5,     # Minimum 5 genes per pathway
            verbose=True
        )

        # For DataFrames, result is a dict with method names as keys
        if isinstance(result, dict) and 'consensus' in result:
            pathway_acts = result['consensus']['estimate']
            pathway_pvals = result['consensus']['pvals']
        else:
            # Fallback if consensus not in result
            pathway_acts = result.get('mlm', {}).get('estimate', None)
            pathway_pvals = result.get('mlm', {}).get('pvals', None)

        if pathway_acts is not None:
            print(f"  Activity matrix shape: {pathway_acts.shape}")
        else:
            print("  Warning: Could not extract activity matrix")

    except Exception as e:
        print(f"  Activity inference failed: {e}")
        pathway_acts, pathway_pvals = None, None

    return pathway_acts, pathway_pvals


#===============================================================================
# EXPORT FUNCTIONS
#===============================================================================

def export_results(pathway_df, coverage, acts, pvals, output_dir):
    """Export all results to files."""
    print_subsection("Exporting results")

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # 1. Pathway-protein mappings
    mappings_path = output_dir / "pathway_protein_mappings.tsv"
    pathway_df.to_csv(mappings_path, sep='\t', index=False)
    print(f"  Exported: {mappings_path}")

    # 2. Activity scores
    if acts is not None:
        acts_path = output_dir / "pathway_activity_scores.tsv"
        acts.to_csv(acts_path, sep='\t')
        print(f"  Exported: {acts_path}")

    # 3. P-values
    if pvals is not None:
        pvals_path = output_dir / "pathway_activity_pvalues.tsv"
        pvals.to_csv(pvals_path, sep='\t')
        print(f"  Exported: {pvals_path}")

    # 4. Coverage report
    report_path = output_dir / "pathway_coverage_report.txt"
    with open(report_path, 'w') as f:
        f.write("PROGENy Pathway Coverage Report\n")
        f.write("=" * 60 + "\n\n")
        f.write(f"Dataset: PXD035699 IQDMA-SeAx CTCL\n")
        f.write(f"Date: 2025-12-20\n\n")

        f.write("Pathway Coverage Summary\n")
        f.write("-" * 60 + "\n")
        f.write(f"{'Pathway':<20} {'Detected':<10} {'Total':<10} {'Coverage':<10}\n")
        f.write("-" * 60 + "\n")

        for pathway, stats in sorted(coverage.items()):
            status = "OK" if stats['coverage_pct'] >= 30 else "LOW"
            f.write(f"{pathway:<20} {stats['detected_genes']:<10} {stats['total_genes']:<10} {stats['coverage_pct']:.1f}% [{status}]\n")

        f.write("\n" + "=" * 60 + "\n")
        f.write("Requirement: Coverage >= 30% for meaningful activity inference\n")

    print(f"  Exported: {report_path}")


#===============================================================================
# MAIN
#===============================================================================

def main():
    """Main execution."""
    print("=" * 70)
    print("  BATCH 5 SUPPLEMENT: OmniPath/PROGENy Pathway Integration")
    print("  (Phase 7 v2: Deconvoluted Dataset Comparison)")
    print("=" * 70)
    print(f"Output directory: {OUTPUT_DIR}")

    # Validate environment
    validate_base_directory()

    # Step 1: Get PROGENy pathways
    print_section("Step 1: Retrieve PROGENy Pathways")
    progeny = get_progeny_pathways(top=500)

    # Step 2: Add CTCL-specific pathways
    combined_pathways = add_ctcl_pathways(progeny)

    # Step 3: Load BOTH expression matrices for comparison
    print_section("Step 2: Load Expression Data (QRILC + Deconvoluted)")

    # QRILC (6,123 proteins) - for comparison
    print_subsection("Loading QRILC matrix")
    mat_qrilc = prepare_expression_matrix(QRILC_MATRIX)
    qrilc_genes = set(mat_qrilc.index)
    print(f"  QRILC genes: {len(qrilc_genes)}")

    # Deconvoluted (10,591 proteins) - PRIMARY for PROGENy
    print_subsection("Loading Deconvoluted matrix")
    mat_deconv = prepare_expression_matrix(DECONV_MATRIX)
    deconv_genes = set(mat_deconv.index)
    print(f"  Deconvoluted genes: {len(deconv_genes)}")
    print(f"  Additional genes in deconvoluted: {len(deconv_genes - qrilc_genes)}")

    # Step 4: Compare coverage between datasets
    print_section("Step 3: Compare Coverage (QRILC vs Deconvoluted)")
    comparison_df = compare_coverage_datasets(combined_pathways, qrilc_genes, deconv_genes)

    # Export comparison
    comparison_path = OUTPUT_DIR / "pathway_coverage_comparison.tsv"
    comparison_df.to_csv(comparison_path, sep='\t', index=False)
    print(f"\n  Saved comparison: {comparison_path}")

    # Print summary
    print("\n  === Coverage Improvement Summary ===")
    total_improvement = comparison_df['Improvement_Genes'].sum()
    avg_improvement = comparison_df['Improvement_Pct'].mean()
    print(f"  Total additional genes detected: {total_improvement}")
    print(f"  Average coverage improvement: {avg_improvement:.1f}%")

    # Step 5: Calculate coverage using DECONVOLUTED (primary)
    print_section("Step 4: Calculate Coverage (Deconvoluted Dataset)")
    coverage = calculate_coverage(combined_pathways, deconv_genes)

    # Step 6: Run activity inference on DECONVOLUTED
    print_section("Step 5: Run Activity Inference (Deconvoluted)")
    try:
        acts, pvals = run_pathway_activity(mat_deconv, combined_pathways)
    except Exception as e:
        print(f"  Warning: Activity inference failed: {e}")
        print("  Continuing without activity scores...")
        acts, pvals = None, None

    # Step 7: Export results
    print_section("Step 6: Export Results")
    export_results(combined_pathways, coverage, acts, pvals, OUTPUT_DIR)

    print("\n" + "=" * 70)
    print("  OmniPath Integration Complete!")
    print("  (Using Deconvoluted dataset for improved coverage)")
    print("=" * 70)
    print(f"Results saved to: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
