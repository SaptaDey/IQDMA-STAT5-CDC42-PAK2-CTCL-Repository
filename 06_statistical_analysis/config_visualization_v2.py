#!/usr/bin/env python3
"""
================================================================================
PXD035699 IQDMA-SeAx CTCL Proteomics - Visualization Configuration v2.0
================================================================================
Master configuration module for all visualization scripts.
Contains shared settings, paths, color palettes, and utility functions.

VERSION: 2.0 | DATE: 2025-12-18 | STATUS: UPDATED

CHANGES FROM v1.0:
- [FIX 1.1] Updated INPUT_FILES paths from v2.31 to v2.32
- [FIX 1.2] Added detection status to PRIORITY_PROTEINS (PAK4/JAK2 = NOT DETECTED)
- [FIX 1.3] Added PHASE5_DIR and Phase 5 statistical output paths
- [FIX 1.4] Added CIRCOS configuration (CIRCOS_GRADIENT, CIRCOS_SECTORS, etc.)
- [FIX 1.5] Added PHOSPHOPROTEOMICS_AVAILABLE = False flag
- [FIX 1.6] Added audience-specific output directories
- [FIX 1.7] Added MODERN_VIZ_STYLES configuration
- [FIX 1.8] Added STRING_CONFIDENCE_THRESHOLD = 0.7

CROSS-REFERENCES:
- All_fig_v2.md (rules_guidelines/)
- FIGURE_DATASET_MAPPING_v2.md (rules_guidelines/)
- RESULTS_CATALOG_v2.md (rules_guidelines/)
- PIPELINE_DATA_GLOSSARY.md (rules_guidelines/)

IMPORTANT: These are TECHNICAL REPLICATES, not biological replicates.
- Technical variation = measurement noise, not biological variation
- Most plots should aggregate replicates: Mean +/- SEM
- Individual points only for QC/dimensionality reduction plots

Author: Claude AI Assistant
Date: 2025-12-18 (v2.0)
Project: IQDMA dose-response proteomics in SeAx CTCL cells
================================================================================
"""

import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from pathlib import Path
from scipy import stats

#===============================================================================
# CRITICAL FLAGS
#===============================================================================

# CRITICAL: This dataset contains protein abundance only, NOT phosphorylation
# Any visualization assuming phosphosite data will be INCORRECT
PHOSPHOPROTEOMICS_AVAILABLE = False

# STRING database interaction confidence threshold
# Per All_fig_v2.md line 227 and FIGURE_DATASET_MAPPING_v2.md line 391
STRING_CONFIDENCE_THRESHOLD = 0.7

#===============================================================================
# DIRECTORY CONFIGURATION
#===============================================================================

# Base working directory - ABSOLUTE PATH
# NOTE: Directory uses 'pxdo' (not 'pxd') - maintain consistency with existing structure
BASE_DIR = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025")

def validate_base_directory():
    """
    Validate BASE_DIR exists. Call at script startup.

    GUARDRAIL: Prevents silent failures from typos in directory name.
    Common confusion: 'pxdo35699' vs 'pxd035699'
    """
    if not BASE_DIR.exists():
        # Check for common typo variants
        variants = [
            Path("/mnt/storage_4t/pxd035699_SPS_deep_2025"),   # 'pxd' instead of 'pxdo'
            Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025"),   # correct
            Path("/mnt/storage_4t/PXD035699_SPS_deep_2025"),   # uppercase
        ]

        found = None
        for v in variants:
            if v.exists():
                found = v
                break

        if found:
            print(f"  WARNING: BASE_DIR not found: {BASE_DIR}")
            print(f"  Did you mean: {found}")
            raise FileNotFoundError(
                f"BASE_DIR '{BASE_DIR}' does not exist. "
                f"Found similar directory: '{found}'. "
                f"Please update config_visualization.py"
            )
        else:
            raise FileNotFoundError(
                f"BASE_DIR '{BASE_DIR}' does not exist. "
                f"Please verify the path and update config_visualization.py"
            )

    print(f"  + BASE_DIR validated: {BASE_DIR}")

# Input directories
PHASE1_DIR = BASE_DIR / "analyzed_dataset_30112025/phase1_canonical_raw"
PHASE2_DIR = BASE_DIR / "analyzed_dataset_30112025/phase2_variant_rescue_v2"
PHASE3_DIR = BASE_DIR / "analyzed_dataset_30112025/phase3_ai_validation"
PHASE4_PYTEOMICS_DIR = BASE_DIR / "analyzed_dataset_30112025/phase4_quantification_v18_pyteomics"
PHASE4_QRILC_DIR = BASE_DIR / "analyzed_dataset_30112025/phase4_quantification_v22_qrilc"
PHASE4_DECONV_DIR = BASE_DIR / "analyzed_dataset_30112025/phase4_quantification_v23_deconvolved"
PHASE4_CONTAM_DIR = BASE_DIR / "analyzed_dataset_30112025/phase4_contamination_assessment_v2"
PHASE5_DIR = BASE_DIR / "analyzed_dataset_30112025/phase5_statistical_analysis_v5"  # [FIX 1.3] ADDED
DATABASES_DIR = BASE_DIR / "databases"

# Output directory for all visualizations
OUTPUT_DIR = BASE_DIR / "Visualization_30112025"

# Figure legends directory
LEGENDS_DIR = BASE_DIR / "Figure_legends_30112025"

# Create output subdirectories
OUTPUT_SUBDIRS = {
    # Standard visualization categories
    'qc': OUTPUT_DIR / "01_quality_control",
    'samples': OUTPUT_DIR / "02_sample_level",
    'de': OUTPUT_DIR / "03_differential_expression",
    'dose_response': OUTPUT_DIR / "04_dose_response",
    'heatmaps': OUTPUT_DIR / "05_heatmaps_clustering",
    'pathways': OUTPUT_DIR / "06_pathway_enrichment",
    'networks': OUTPUT_DIR / "07_networks_correlation",
    'ctcl_specific': OUTPUT_DIR / "08_ctcl_specific",
    'validation': OUTPUT_DIR / "09_validation_comparison",
    'composite': OUTPUT_DIR / "10_composite_figures",
    # [FIX 1.6] Audience-specific directories (per All_fig_v2.md lines 356-397)
    'medicinal_chemistry': OUTPUT_DIR / "11_medicinal_chemistry",
    'pharma': OUTPUT_DIR / "12_pharmaceutical",
    'translational': OUTPUT_DIR / "13_translational",
    'cell_biology': OUTPUT_DIR / "14_cell_biology",
    # Support directories
    'tables': OUTPUT_DIR / "tables",
    'statistics': OUTPUT_DIR / "statistics",
    'legends': LEGENDS_DIR,
}

#===============================================================================
# INPUT FILE PATHS
#===============================================================================

INPUT_FILES = {
    # Phase 1 - Identification
    'psm': PHASE1_DIR / "tier1_percolator_psms.tsv",
    'peptides': PHASE1_DIR / "tier1_percolator_peptides.tsv",
    'proteins': PHASE1_DIR / "tier1_protein.tsv",

    # Phase 4 - Quantification (Raw)
    # [FIX 1.1] Updated from v2.31 to v2.32 per PIPELINE_DATA_GLOSSARY.md and FIGURE_DATASET_MAPPING_v2.md
    'matrix_raw': PHASE4_PYTEOMICS_DIR / "tmt_protein_matrix_v2.32.tsv",
    'matrix_raw_log2': PHASE4_PYTEOMICS_DIR / "tmt_protein_matrix_v2.32_log2.tsv",
    'matrix_psm': PHASE4_PYTEOMICS_DIR / "tmt_protein_matrix_v2.32_psm_raw.tsv",
    'matrix_track_a': PHASE4_PYTEOMICS_DIR / "tmt_protein_matrix_v2.32_track_a.tsv",
    'matrix_track_b': PHASE4_PYTEOMICS_DIR / "tmt_protein_matrix_v2.32_track_b.tsv",
    'matrix_track_c': PHASE4_PYTEOMICS_DIR / "tmt_protein_matrix_v2.32_track_c.tsv",
    'matrix_track_c_log2': PHASE4_PYTEOMICS_DIR / "tmt_protein_matrix_v2.32_track_c_log2.tsv",

    # Phase 4 - QRILC Imputed (updated 2025-12-16)
    'matrix_qrilc': PHASE4_QRILC_DIR / "tmt_protein_matrix_v2.35_qrilc_linear.tsv",
    'matrix_qrilc_log2': PHASE4_QRILC_DIR / "tmt_protein_matrix_v2.35_qrilc_log2.tsv",
    'categorized': PHASE4_QRILC_DIR / "tmt_categorized.tsv",

    # Protein categories
    'cat_complete': PHASE4_QRILC_DIR / "proteins_A_Complete.txt",
    'cat_dose_depletion': PHASE4_QRILC_DIR / "proteins_B_Dose_Dependent_Depletion.txt",
    'cat_treatment_induced': PHASE4_QRILC_DIR / "proteins_C_Treatment_Induced.txt",
    'cat_random_high': PHASE4_QRILC_DIR / "proteins_D_Random_High.txt",
    'cat_random_low': PHASE4_QRILC_DIR / "proteins_D_Random_Low.txt",

    # Phase 4 - Deconvolved (updated 2025-12-16)
    'matrix_deconv': PHASE4_DECONV_DIR / "tmt_protein_matrix_v2.36_deconvolved.tsv",
    'matrix_deconv_log2': PHASE4_DECONV_DIR / "tmt_protein_matrix_v2.36_deconvolved_log2.tsv",

    # Phase 4 - Contamination
    'matrix_human_only': PHASE4_CONTAM_DIR / "tmt_protein_matrix_human_only.tsv",
    'bsa_report': PHASE4_CONTAM_DIR / "bsa_contamination_report.tsv",
    'bovine_detected': PHASE4_CONTAM_DIR / "bovine_proteins_detected.tsv",

    # [FIX 1.3] Phase 5 - Statistical Analysis Outputs
    # Per FIGURE_DATASET_MAPPING_v2.md lines 93-106
    'de_master': PHASE5_DIR / "differential_expression_master_v5.tsv",
    'deqms_1uM': PHASE5_DIR / "deqms_IQDMA_1uM_vs_Vehicle.tsv",
    'deqms_2.5uM': PHASE5_DIR / "deqms_IQDMA_2_5uM_vs_Vehicle.tsv",  # Note: underscore in filename
    'deqms_10uM': PHASE5_DIR / "deqms_IQDMA_10uM_vs_Vehicle.tsv",
    'limma_1uM': PHASE5_DIR / "limma_IQDMA_1uM_vs_Vehicle.tsv",
    'limma_2.5uM': PHASE5_DIR / "limma_IQDMA_2_5uM_vs_Vehicle.tsv",  # Note: underscore in filename
    'limma_10uM': PHASE5_DIR / "limma_IQDMA_10uM_vs_Vehicle.tsv",
    'anova': PHASE5_DIR / "anova_dose_effect.tsv",
    'linear_trend': PHASE5_DIR / "linear_trend_results.tsv",
    'dose_correlation': PHASE5_DIR / "dose_correlation_results.tsv",
    'category_bc': PHASE5_DIR / "category_bc_validation.tsv",
}

#===============================================================================
# EXPERIMENTAL DESIGN
#===============================================================================

# TMT Channel to Sample Mapping
TMT_DESIGN = {
    'TMT126': {'sample': 'Vehicle_Rep1', 'group': 'Vehicle', 'dose_uM': 0, 'replicate': 1},
    'TMT127N': {'sample': 'Vehicle_Rep2', 'group': 'Vehicle', 'dose_uM': 0, 'replicate': 2},
    'TMT127C': {'sample': 'Vehicle_Rep3', 'group': 'Vehicle', 'dose_uM': 0, 'replicate': 3},
    'TMT128N': {'sample': 'IQDMA_1uM_Rep1', 'group': 'IQDMA_1uM', 'dose_uM': 1, 'replicate': 1},
    'TMT128C': {'sample': 'IQDMA_1uM_Rep2', 'group': 'IQDMA_1uM', 'dose_uM': 1, 'replicate': 2},
    'TMT129N': {'sample': 'IQDMA_1uM_Rep3', 'group': 'IQDMA_1uM', 'dose_uM': 1, 'replicate': 3},
    'TMT129C': {'sample': 'IQDMA_2.5uM_Rep1', 'group': 'IQDMA_2.5uM', 'dose_uM': 2.5, 'replicate': 1},
    'TMT130N': {'sample': 'IQDMA_2.5uM_Rep2', 'group': 'IQDMA_2.5uM', 'dose_uM': 2.5, 'replicate': 2},
    'TMT130C': {'sample': 'IQDMA_2.5uM_Rep3', 'group': 'IQDMA_2.5uM', 'dose_uM': 2.5, 'replicate': 3},
    'TMT131': {'sample': 'IQDMA_10uM_Rep1', 'group': 'IQDMA_10uM', 'dose_uM': 10, 'replicate': 1},
    'TMT131C': {'sample': 'IQDMA_10uM_Rep2', 'group': 'IQDMA_10uM', 'dose_uM': 10, 'replicate': 2},
}

# Group order for plotting
GROUP_ORDER = ['Vehicle', 'IQDMA_1uM', 'IQDMA_2.5uM', 'IQDMA_10uM']
DOSE_ORDER = [0, 1, 2.5, 10]

# Sample columns in order
SAMPLE_COLUMNS = list(TMT_DESIGN.keys())

# Note: 10uM has only n=2 replicates (TMT131N was excluded)
REPLICATE_COUNTS = {
    'Vehicle': 3,
    'IQDMA_1uM': 3,
    'IQDMA_2.5uM': 3,
    'IQDMA_10uM': 2,  # REDUCED STATISTICAL POWER
}

# [FIX 2.0] Intensity column names as they appear in the actual QRILC matrix
# Format: "Intensity Vehicle_Rep1", etc.
INTENSITY_COLUMNS = {
    'Vehicle': [
        'Intensity Vehicle_Rep1',
        'Intensity Vehicle_Rep2',
        'Intensity Vehicle_Rep3',
    ],
    'IQDMA_1uM': [
        'Intensity IQDMA_1uM_Rep1',
        'Intensity IQDMA_1uM_Rep2',
        'Intensity IQDMA_1uM_Rep3',
    ],
    'IQDMA_2.5uM': [
        'Intensity IQDMA_2.5uM_Rep1',
        'Intensity IQDMA_2.5uM_Rep2',
        'Intensity IQDMA_2.5uM_Rep3',
    ],
    'IQDMA_10uM': [
        'Intensity IQDMA_10uM_Rep1',
        'Intensity IQDMA_10uM_Rep2',
        # Only 2 replicates for 10uM
    ],
}

# Flat list of all intensity columns for quick lookup
ALL_INTENSITY_COLUMNS = [col for cols in INTENSITY_COLUMNS.values() for col in cols]

# Columns to EXCLUDE from analysis (normalization artifacts, not real samples)
EXCLUDE_COLUMN_PATTERNS = [
    'virtual', 'reference', 'pool', 'bridge', 'norm',
    'average', 'mean', 'median', 'total', 'sum',
    'unnamed', 'index', 'rowname',
    # Also exclude count/identification columns that skew intensity axes
    'psm', 'peptide', 'unique', 'count', 'spectra', 'coverage',
    'score', 'probability', 'confidence', 'fdr', 'qvalue'
]

#===============================================================================
# VISUALIZATION DESIGN PRINCIPLES
#===============================================================================
# CRITICAL: These principles must be applied to ALL visualization scripts.
#
# 1. COLUMN CONTEXT AWARENESS
#    - QC/Identification figures (funnel, fraction contribution, score dist):
#      Use PSM/peptide/protein COUNT columns
#    - Sample comparison figures (PCA, heatmaps, boxplots, volcano):
#      Use ONLY TMT INTENSITY columns (TMT126, TMT127N, etc.)
#    - NEVER mix count columns with intensity columns - they have vastly
#      different scales and will completely skew axes
#
# 2. LEGEND REDUNDANCY
#    - If x-axis labels already show sample names/concentrations:
#      DO NOT add a color-coded legend (redundant information)
#    - If data points are clustered without individual x-labels:
#      DO add a color-coded legend to identify groups
#    - Ask: "Can the reader identify what each element represents
#      without the legend?" If yes, omit it.
#
# 3. CONTEXT-SPECIFIC SCRIPTING
#    - Each figure must be crafted with understanding of its purpose
#    - No generic "one-size-fits-all" column detection
#    - Consider: What is being compared? What scale makes sense?
#    - Consider: What information is already visible on axes?
#
# 4. SCALE AWARENESS
#    - PSM counts: ~70,000+ (identification context)
#    - Peptide counts: ~35,000+ (identification context)
#    - Protein counts: ~6,000-12,000 (identification context)
#    - Log2 intensities: ~10-30 (quantification context)
#    - Linear intensities: ~1e6-1e10 (quantification context)
#    - Mixing these scales = unusable graphs
#
# 5. PHOSPHOPROTEOMICS AWARENESS
#    - This dataset has NO phosphoproteomic data
#    - Do NOT create visualizations assuming phosphosite data
#    - Kinase "activity" should be based on expression only
#===============================================================================

def is_excluded_column(col_name):
    """
    Check if a column should be excluded from sample analysis.

    These are typically normalization artifacts or metadata columns,
    not actual sample measurements.
    """
    col_lower = str(col_name).lower()
    for pattern in EXCLUDE_COLUMN_PATTERNS:
        if pattern in col_lower:
            return True
    return False

#===============================================================================
# COLOR PALETTES
#===============================================================================

# Primary group colors (colorblind-friendly)
GROUP_COLORS = {
    'Vehicle': '#E07A5F',      # Terracotta
    'IQDMA_1uM': '#81B29A',    # Sage Green
    'IQDMA_2.5uM': '#3D85C6',  # Medium Blue
    'IQDMA_10uM': '#1D3557',   # Dark Navy
}

# Extended palette for individual samples
SAMPLE_COLORS = {
    'Vehicle_Rep1': '#E07A5F',
    'Vehicle_Rep2': '#D4685A',
    'Vehicle_Rep3': '#C85650',
    'IQDMA_1uM_Rep1': '#81B29A',
    'IQDMA_1uM_Rep2': '#6FA389',
    'IQDMA_1uM_Rep3': '#5D9478',
    'IQDMA_2.5uM_Rep1': '#3D85C6',
    'IQDMA_2.5uM_Rep2': '#3273B0',
    'IQDMA_2.5uM_Rep3': '#27619A',
    'IQDMA_10uM_Rep1': '#1D3557',
    'IQDMA_10uM_Rep2': '#162A45',
}

# Colorblind-friendly heatmap palettes
HEATMAP_DIVERGING = 'RdBu_r'  # Red-Blue diverging (for z-scores, fold changes)
HEATMAP_SEQUENTIAL = 'viridis'  # For intensity data
HEATMAP_CORRELATION = 'coolwarm'  # For correlation matrices

# Volcano plot colors
VOLCANO_COLORS = {
    'up': '#D62828',        # Red for upregulated
    'down': '#1D3557',      # Navy for downregulated
    'ns': '#AAAAAA',        # Gray for non-significant
    'priority': '#F77F00',  # Orange for priority proteins
}

# Priority protein individual colors for dose-response plots
# Moved from batch4_dose_response.py for centralization
PRIORITY_PROTEIN_COLORS = {
    'STAT3': '#E63946',    # Red family
    'STAT5A': '#F4A261',   # Orange
    'STAT5B': '#E9C46A',   # Yellow
    'JAK1': '#2A9D8F',     # Teal
    'PAK1': '#264653',     # Dark teal
    'PAK2': '#287271',     # Medium teal
    'CDC42': '#8338EC',    # Purple (highlighted - ONLY FDR-significant)
    'RAC1': '#3A86FF',     # Blue
}

# [FIX 1.4] CIRCOS plot configuration
# Per FIGURE_DATASET_MAPPING_v2.md lines 638-642 and All_fig_v2.md lines 214-264
CIRCOS_GRADIENT = {
    'logFC_down': '#1D3557',     # Navy (negative fold change)
    'logFC_neutral': '#FFFFFF',  # White (zero)
    'logFC_up': '#D62828',       # Red (positive fold change)
}

CIRCOS_SIGNIFICANCE_COLORS = {
    'very_sig': '#800000',    # Dark red (FDR < 0.001)
    'sig': '#D62828',         # Red (FDR < 0.01)
    'moderate': '#F77F00',    # Orange (FDR < 0.05)
    'ns': '#AAAAAA',          # Gray (not significant)
}

CIRCOS_PATHWAY_COLORS = {
    'JAK_STAT': '#E07A5F',
    'PAK_Rho': '#81B29A',
    'PI3K_AKT': '#3D85C6',
    'MAPK': '#1D3557',
    'Apoptosis': '#F77F00',
    'Cell_Cycle': '#9B59B6',
    'Ribosome': '#27AE60',
    # Phase 7 additions for comprehensive pathway analysis
    'TCR_signaling': '#F4A261',
    'Immune_checkpoint': '#8338EC',
    'NFkB_pathway': '#3A86FF',
    'mTOR': '#E9C46A',
}

#===============================================================================
# FIGURE SPECIFICATIONS
#===============================================================================

# Global matplotlib settings
FIGURE_DPI = 300
FIGURE_FORMAT = 'png'
FONT_FAMILY = 'DejaVu Sans'  # NOT Arial - DejaVu Sans is universally available
FONT_SIZE_TITLE = 18
FONT_SIZE_LABEL = 14
FONT_SIZE_TICK = 12
FONT_SIZE_LEGEND = 11
FONT_SIZE_ANNOTATION = 10

# Figure sizes (inches)
FIGURE_SIZES = {
    'single': (8, 6),
    'wide': (12, 6),
    'tall': (8, 10),
    'square': (8, 8),
    'heatmap_small': (10, 8),
    'heatmap_large': (14, 12),
    'multi_panel_2x2': (12, 10),
    'multi_panel_3x1': (15, 5),
    'multi_panel_1x3': (15, 5),
    'volcano': (8, 8),
    'pca': (10, 8),
    'network': (12, 12),
    'circos': (10, 10),  # Square for circular plots
    'sankey': (12, 8),
    'ridge': (10, 12),
    'lollipop': (8, 14),
}

def setup_matplotlib():
    """Configure matplotlib with publication-quality settings."""
    plt.rcParams.update({
        'font.family': FONT_FAMILY,
        'font.size': FONT_SIZE_TICK,
        'axes.titlesize': FONT_SIZE_TITLE,
        'axes.labelsize': FONT_SIZE_LABEL,
        'xtick.labelsize': FONT_SIZE_TICK,
        'ytick.labelsize': FONT_SIZE_TICK,
        'legend.fontsize': FONT_SIZE_LEGEND,
        'figure.dpi': FIGURE_DPI,
        'savefig.dpi': FIGURE_DPI,
        'savefig.format': FIGURE_FORMAT,
        'savefig.bbox': 'tight',
        'axes.spines.top': False,
        'axes.spines.right': False,
        'axes.linewidth': 1.2,
        'axes.grid': False,
        'grid.alpha': 0.3,
    })

#===============================================================================
# [FIX 1.7] MODERN VISUALIZATION STYLES
# Per All_fig_v2.md lines 118-127
#===============================================================================

MODERN_VIZ_STYLES = {
    'sankey': {
        'node_colors': list(GROUP_COLORS.values()),
        'link_alpha': 0.4,
        'font_size': 12,
        'orientation': 'h',  # horizontal
    },
    'ridge': {
        'overlap': 0.7,
        'fill_alpha': 0.6,
        'line_width': 1.5,
        'palette': 'viridis',
    },
    'sina': {
        'point_size': 50,
        'alpha': 0.7,
        'jitter_width': 0.4,
        'show_boxplot': False,
        'show_violin': False,
    },
    'beeswarm': {
        'point_size': 30,
        'alpha': 0.6,
        'dodge': True,
    },
    'lollipop': {
        'stem_width': 1.5,
        'dot_size': 80,
        'horizontal': True,
        'sort_by': 'value',
    },
    'forest': {
        'ci_width': 1.5,
        'point_size': 100,
        'zero_line': True,
        'zero_line_style': '--',
    },
}

#===============================================================================
# PRIORITY PROTEINS
# [FIX 1.2] Added 'detected' flag per FIGURE_DATASET_MAPPING_v2.md lines 27-46
#===============================================================================

PRIORITY_PROTEINS = {
    # JAK/STAT pathway (priority 3)
    # DETECTED in dataset:
    'STAT3': {'uniprot': 'P40763', 'priority': 3, 'pathway': 'JAK_STAT', 'detected': True,
              'logFC_10uM': -0.16, 'FDR_10uM': 0.353, 'pearson_r': -0.27},
    'STAT5A': {'uniprot': 'P42229', 'entry_name': 'STA5A', 'priority': 3, 'pathway': 'JAK_STAT', 'detected': True,
               'logFC_10uM': -0.19, 'FDR_10uM': 0.389, 'pearson_r': -0.40},
    'STAT5B': {'uniprot': 'P51692', 'entry_name': 'STA5B', 'priority': 3, 'pathway': 'JAK_STAT', 'detected': True,
               'logFC_10uM': -0.18, 'FDR_10uM': 0.489, 'pearson_r': -0.07},
    'JAK1': {'uniprot': 'P23458', 'priority': 3, 'pathway': 'JAK_STAT', 'detected': True,
             'logFC_10uM': 0.002, 'FDR_10uM': 0.996, 'pearson_r': -0.18},
    # NOT DETECTED in dataset:
    'JAK2': {'uniprot': 'O60674', 'priority': 3, 'pathway': 'JAK_STAT', 'detected': False,
             'reason': 'Below detection threshold'},
    'JAK3': {'uniprot': 'P52333', 'priority': 3, 'pathway': 'JAK_STAT', 'detected': False,
             'reason': 'Below detection threshold'},
    'SOCS1': {'uniprot': 'O15524', 'priority': 2, 'pathway': 'JAK_STAT', 'detected': False,
              'reason': 'Below detection threshold'},
    'SOCS2': {'uniprot': 'O14508', 'priority': 2, 'pathway': 'JAK_STAT', 'detected': False,
              'reason': 'Below detection threshold'},
    'SOCS3': {'uniprot': 'O14543', 'priority': 2, 'pathway': 'JAK_STAT', 'detected': False,
              'reason': 'Below detection threshold'},

    # PAK kinases (priority 3)
    # DETECTED:
    'PAK1': {'uniprot': 'Q13153', 'priority': 3, 'pathway': 'PAK_Rho', 'detected': True,
             'logFC_10uM': -0.29, 'FDR_10uM': 0.475, 'pearson_r': -0.41},
    'PAK2': {'uniprot': 'Q13177', 'priority': 3, 'pathway': 'PAK_Rho', 'detected': True,
             'logFC_10uM': -0.27, 'FDR_10uM': 0.086, 'pearson_r': -0.75},  # Strong dose correlation
    'CDC42': {'uniprot': 'P60953', 'priority': 3, 'pathway': 'PAK_Rho', 'detected': True,
              'logFC_10uM': -0.38, 'FDR_10uM': 0.032, 'pearson_r': -0.76,  # **SIGNIFICANT**
              'note': 'ONLY priority protein with FDR < 0.05'},
    'RAC1': {'uniprot': 'P63000', 'priority': 3, 'pathway': 'PAK_Rho', 'detected': True,
             'logFC_10uM': 0.26, 'FDR_10uM': 0.218, 'pearson_r': 0.42,
             'note': 'Paradoxical increase'},
    # NOT DETECTED:
    'PAK4': {'uniprot': 'O96013', 'priority': 3, 'pathway': 'PAK_Rho', 'detected': False,
             'reason': 'Below detection threshold'},

    # Nuclear transport (priority 2-3)
    'KPNA1': {'uniprot': 'P52294', 'priority': 2, 'pathway': 'Nuclear_Transport', 'detected': True},
    'KPNA2': {'uniprot': 'P52292', 'priority': 2, 'pathway': 'Nuclear_Transport', 'detected': True},
    'KPNA3': {'uniprot': 'O00505', 'priority': 2, 'pathway': 'Nuclear_Transport', 'detected': True},
    'KPNA4': {'uniprot': 'O00629', 'priority': 2, 'pathway': 'Nuclear_Transport', 'detected': True},
    'KPNA5': {'uniprot': 'O15131', 'priority': 2, 'pathway': 'Nuclear_Transport', 'detected': False},
    'KPNA6': {'uniprot': 'O60684', 'priority': 2, 'pathway': 'Nuclear_Transport', 'detected': True},
    'XPO1': {'uniprot': 'O14980', 'priority': 2, 'pathway': 'Nuclear_Transport', 'detected': True},
    'RAN': {'uniprot': 'P62826', 'priority': 2, 'pathway': 'Nuclear_Transport', 'detected': True},

    # PI3K/AKT/mTOR (priority 2)
    'AKT1': {'uniprot': 'P31749', 'priority': 2, 'pathway': 'PI3K_AKT', 'detected': True},
    'MTOR': {'uniprot': 'P42345', 'priority': 2, 'pathway': 'PI3K_AKT', 'detected': True},
    'PTEN': {'uniprot': 'P60484', 'priority': 2, 'pathway': 'PI3K_AKT', 'detected': True},
    'GSK3B': {'uniprot': 'P49841', 'priority': 2, 'pathway': 'PI3K_AKT', 'detected': True},

    # MAPK/ERK (priority 2)
    'MAPK1': {'uniprot': 'P28482', 'priority': 2, 'pathway': 'MAPK', 'detected': True},
    'MAPK3': {'uniprot': 'P27361', 'priority': 2, 'pathway': 'MAPK', 'detected': True},
    'MAP2K1': {'uniprot': 'Q02750', 'priority': 2, 'pathway': 'MAPK', 'detected': True},
    'MAP2K2': {'uniprot': 'P36507', 'priority': 2, 'pathway': 'MAPK', 'detected': True},
    'RAF1': {'uniprot': 'P04049', 'priority': 2, 'pathway': 'MAPK', 'detected': True},
}

# List of UniProt IDs for easy lookup
PRIORITY_UNIPROT_IDS = [p['uniprot'] for p in PRIORITY_PROTEINS.values()]

# DETECTED priority proteins only (8 proteins per FIGURE_DATASET_MAPPING_v2.md)
DETECTED_PRIORITY_PROTEINS = {
    name: info for name, info in PRIORITY_PROTEINS.items()
    if info.get('detected', False)
}

# Core 8 priority proteins that were detected
CORE_PRIORITY_PROTEINS = ['STAT3', 'STAT5A', 'STAT5B', 'JAK1', 'PAK1', 'PAK2', 'CDC42', 'RAC1']

#===============================================================================
# UNIPROT ENTRY NAME MAPPING
# [FIX 2.0] Gene symbols that differ from UniProt entry name prefixes
# Required for protein lookup in data files using UniProt format
#===============================================================================

GENE_TO_UNIPROT_ENTRY = {
    # Gene symbol -> UniProt entry name prefix
    # Example: 'STAT5A' in code, but 'STA5A_HUMAN' in UniProt data
    'STAT5A': 'STA5A',
    'STAT5B': 'STA5B',
    # Add additional mappings as discovered
}

# Reverse mapping: UniProt entry name -> Gene symbol
UNIPROT_ENTRY_TO_GENE = {v: k for k, v in GENE_TO_UNIPROT_ENTRY.items()}


def get_entry_name(gene_symbol):
    """Get UniProt entry name prefix for a gene symbol."""
    return GENE_TO_UNIPROT_ENTRY.get(gene_symbol, gene_symbol)


def get_gene_symbol(entry_name):
    """Get gene symbol from UniProt entry name prefix."""
    return UNIPROT_ENTRY_TO_GENE.get(entry_name, entry_name)


def find_protein_in_df(df, gene_symbol, protein_col='Protein'):
    """
    Find protein in DataFrame using gene symbol, handling UniProt naming.

    Uses multiple matching strategies:
    1. Direct match on protein column
    2. Match by UniProt entry name pattern (|ENTRY_HUMAN)
    3. Match by UniProt ID
    4. Match on Gene column

    Args:
        df: DataFrame with protein data
        gene_symbol: Gene symbol to search for (e.g., 'STAT5A')
        protein_col: Column containing protein identifiers

    Returns:
        Matching rows as DataFrame, or empty DataFrame if not found
    """
    import pandas as pd

    # Strategy 1: Direct match
    if protein_col in df.columns:
        mask = df[protein_col] == gene_symbol
        if mask.any():
            return df[mask]

    # Strategy 2: Match by UniProt entry name pattern
    entry_name = GENE_TO_UNIPROT_ENTRY.get(gene_symbol, gene_symbol)
    pattern = f"|{entry_name}_HUMAN"
    if protein_col in df.columns:
        mask = df[protein_col].str.contains(pattern, regex=False, na=False)
        if mask.any():
            return df[mask]

    # Strategy 2b: Try isoform pattern (|ENTRY-)
    pattern_iso = f"|{entry_name}-"
    if protein_col in df.columns:
        mask = df[protein_col].str.contains(pattern_iso, regex=False, na=False)
        if mask.any():
            return df[mask]

    # Strategy 3: Match by UniProt ID
    if gene_symbol in PRIORITY_PROTEINS:
        uniprot_id = PRIORITY_PROTEINS[gene_symbol].get('uniprot')
        if uniprot_id:
            pattern = f"|{uniprot_id}"
            if protein_col in df.columns:
                mask = df[protein_col].str.contains(pattern, regex=False, na=False)
                if mask.any():
                    return df[mask]

    # Strategy 4: Gene column match
    for col in ['Gene', 'gene', 'GENE', 'Symbol', 'GeneName']:
        if col in df.columns:
            mask = df[col].astype(str).str.upper() == gene_symbol.upper()
            if mask.any():
                return df[mask]

    return pd.DataFrame()  # Empty if not found


def find_protein_row(df, gene_symbol, protein_col='Protein'):
    """
    Find single protein row in DataFrame.

    Returns:
        pandas Series if found, None otherwise
    """
    result = find_protein_in_df(df, gene_symbol, protein_col)
    if len(result) > 0:
        return result.iloc[0]
    return None


def find_proteins_in_index(df, protein_list):
    """
    Find multiple proteins in DataFrame index by gene symbol.

    Args:
        df: DataFrame with protein IDs as index
        protein_list: List of gene symbols to find

    Returns:
        Dict mapping gene symbol -> index value
    """
    found = {}
    for gene in protein_list:
        entry_name = GENE_TO_UNIPROT_ENTRY.get(gene, gene)
        for idx in df.index:
            idx_str = str(idx)
            # Match patterns: |ENTRY_HUMAN or |ENTRY-
            if f"|{entry_name}_HUMAN" in idx_str or f"|{entry_name}-" in idx_str:
                found[gene] = idx
                break
            # Direct match
            if idx_str == gene or idx_str == entry_name:
                found[gene] = idx
                break
    return found


def extract_gene_from_uniprot(uniprot_full_id):
    """
    Extract gene symbol from full UniProt identifier.
    Handles STA5A -> STAT5A conversion.

    Args:
        uniprot_full_id: e.g., 'sp|P42229-2|STA5A_HUMAN'

    Returns:
        Gene symbol, e.g., 'STAT5A'
    """
    if '|' in str(uniprot_full_id):
        parts = str(uniprot_full_id).split('|')
        if len(parts) >= 3:
            entry_name = parts[2].split('_')[0]
            # Convert entry name to gene symbol
            return UNIPROT_ENTRY_TO_GENE.get(entry_name, entry_name)
    return str(uniprot_full_id)


#===============================================================================
# PATHWAY DEFINITIONS
#===============================================================================

PATHWAYS = {
    'JAK_STAT': {
        'name': 'JAK/STAT Signaling',
        'kegg': 'hsa04630',
        'proteins': ['STAT3', 'STAT5A', 'STAT5B', 'JAK1', 'JAK2', 'JAK3',
                    'SOCS1', 'SOCS2', 'SOCS3', 'STAT1', 'STAT2', 'STAT4', 'STAT6',
                    'PTPN1', 'PTPN2', 'PTPN6', 'PTPN11',
                    # STAT target genes (Cell cycle regulators)
                    'CCND2', 'CCND3', 'MYC', 'BCL2L1', 'BIRC5', 'PIM1', 'PIM2'],
        'color': CIRCOS_PATHWAY_COLORS['JAK_STAT'],
    },
    'PAK_Rho': {
        'name': 'PAK/Rho GTPase Signaling',
        'kegg': None,
        'proteins': ['PAK1', 'PAK2', 'PAK4', 'CDC42', 'RAC1', 'RHOA',
                    'ROCK1', 'ROCK2', 'LIMK1', 'LIMK2', 'CFL1'],
        'color': CIRCOS_PATHWAY_COLORS['PAK_Rho'],
    },
    'Nuclear_Transport': {
        'name': 'Nuclear Transport',
        'kegg': None,
        'proteins': ['KPNA1', 'KPNA2', 'KPNA3', 'KPNA4', 'KPNA5', 'KPNA6',
                    'KPNB1', 'XPO1', 'XPO5', 'XPO7', 'RAN', 'RANGAP1', 'RANBP1'],
        'color': '#808080',  # Gray
    },
    'PI3K_AKT': {
        'name': 'PI3K/AKT/mTOR Signaling',
        'kegg': 'hsa04151',
        'proteins': ['PIK3CA', 'PIK3CB', 'PIK3CD', 'PIK3CG', 'AKT1', 'AKT2', 'AKT3',
                    'MTOR', 'PTEN', 'GSK3A', 'GSK3B', 'TSC1', 'TSC2', 'RPTOR', 'RICTOR'],
        'color': CIRCOS_PATHWAY_COLORS['PI3K_AKT'],
    },
    'MAPK': {
        'name': 'MAPK/ERK Signaling',
        'kegg': 'hsa04010',
        'proteins': ['MAPK1', 'MAPK3', 'MAP2K1', 'MAP2K2', 'RAF1', 'BRAF',
                    'ARAF', 'KRAS', 'NRAS', 'HRAS', 'SOS1', 'GRB2'],
        'color': CIRCOS_PATHWAY_COLORS['MAPK'],
    },
    'Apoptosis': {
        'name': 'Apoptosis',
        'kegg': 'hsa04210',
        'proteins': ['BCL2', 'BCL2L1', 'BAX', 'BAK1', 'BID', 'BBC3', 'PMAIP1',
                    'CASP3', 'CASP8', 'CASP9', 'CYCS', 'APAF1', 'XIAP'],
        'color': CIRCOS_PATHWAY_COLORS['Apoptosis'],
    },
    'Cell_Cycle': {
        'name': 'Cell Cycle',
        'kegg': 'hsa04110',
        'proteins': ['CDK1', 'CDK2', 'CDK4', 'CDK6', 'CCNA1', 'CCNA2',
                    'CCNB1', 'CCNB2', 'CCND1', 'CCND2', 'CCNE1', 'RB1', 'TP53'],
        'color': CIRCOS_PATHWAY_COLORS['Cell_Cycle'],
    },
    'Ribosome_Biogenesis': {
        'name': 'Ribosome Biogenesis',
        'kegg': 'hsa03008',
        'proteins': ['NSA2', 'NOG2', 'KRI1', 'RRS1', 'BOP1', 'PES1', 'WDR12'],
        'color': CIRCOS_PATHWAY_COLORS['Ribosome'],
        'note': 'Category B discovery - proteins depleted with IQDMA treatment',
    },
    # Phase 7 additions - Comprehensive pathway analysis
    'TCR_signaling': {
        'name': 'T-Cell Receptor Signaling',
        'kegg': 'hsa04660',
        'proteins': ['LCK', 'FYN', 'ZAP70', 'LAT', 'CD3D', 'CD3E', 'CD3G', 'CD247',
                    'PLCG1', 'ITK', 'SLP76', 'VAV1', 'VAV3', 'NCK1', 'GRB2', 'SOS1',
                    'NFATC1', 'NFATC2', 'PPP3CA', 'PPP3CB', 'CARD11', 'MALT1', 'BCL10'],
        'color': CIRCOS_PATHWAY_COLORS['TCR_signaling'],
    },
    'Immune_checkpoint': {
        'name': 'Immune Checkpoint',
        'kegg': None,
        'proteins': ['CTLA4', 'PDCD1', 'CD274', 'PDCD1LG2', 'LAG3', 'HAVCR2', 'TIGIT',
                    'CD28', 'CD80', 'CD86', 'ICOS', 'BTLA', 'CD160', 'CD244'],
        'color': CIRCOS_PATHWAY_COLORS['Immune_checkpoint'],
    },
    'NFkB_pathway': {
        'name': 'NF-kB Signaling',
        'kegg': 'hsa04064',
        'proteins': ['NFKB1', 'NFKB2', 'RELA', 'RELB', 'REL', 'IKBKA', 'IKBKB', 'IKBKG',
                    'NFKBIA', 'NFKBIB', 'NFKBIE', 'CHUK', 'MAP3K7', 'MAP3K14', 'TRAF2',
                    'TRAF6', 'RIPK1', 'TNFAIP3', 'BCL3', 'CARD11', 'MALT1', 'BCL10'],
        'color': CIRCOS_PATHWAY_COLORS['NFkB_pathway'],
    },
    'mTOR': {
        'name': 'mTOR Signaling',
        'kegg': 'hsa04150',
        'proteins': ['MTOR', 'RPTOR', 'RICTOR', 'MLST8', 'DEPTOR', 'AKT1S1', 'MAPKAP1',
                    'TSC1', 'TSC2', 'RHEB', 'RPS6KB1', 'RPS6KB2', 'EIF4EBP1', 'EIF4E',
                    'ULK1', 'TFEB', 'SREBF1', 'SREBF2', 'HIF1A', 'LIPIN1'],
        'color': CIRCOS_PATHWAY_COLORS['mTOR'],
    },
}

#===============================================================================
# PATHWAY PROTEIN MERGING (Phase 7 - PROGENy Integration)
#===============================================================================

# PROGENy pathway mappings file (generated by batch5_omnipath_pathways.py)
PROGENY_MAPPING_FILE = BASE_DIR / "analyzed_dataset_30112025/phase7_omnipath/pathway_protein_mappings.tsv"

def load_progeny_proteins(max_per_pathway=50):
    """
    Load PROGENy pathway-protein mappings.

    Parameters:
    -----------
    max_per_pathway : int
        Maximum number of proteins to include per pathway (top by weight)

    Returns:
    --------
    dict : {pathway_name: [list of gene symbols]}
    """
    import pandas as pd

    if not PROGENY_MAPPING_FILE.exists():
        print(f"  WARNING: PROGENy mapping file not found: {PROGENY_MAPPING_FILE}")
        return {}

    try:
        df = pd.read_csv(PROGENY_MAPPING_FILE, sep='\t')

        # Column names: source (pathway), target (gene), weight
        if 'source' not in df.columns or 'target' not in df.columns:
            print(f"  WARNING: Unexpected columns in PROGENy mapping: {df.columns.tolist()}")
            return {}

        # Sort by weight magnitude (absolute value) to get most important genes
        if 'weight' in df.columns:
            df['abs_weight'] = df['weight'].abs()
            df = df.sort_values('abs_weight', ascending=False)

        # Group by pathway and get top genes
        progeny_proteins = {}
        for pathway in df['source'].unique():
            pathway_df = df[df['source'] == pathway].head(max_per_pathway)
            progeny_proteins[pathway] = pathway_df['target'].tolist()

        return progeny_proteins

    except Exception as e:
        print(f"  WARNING: Error loading PROGENy mappings: {e}")
        return {}


def merge_pathway_proteins(pathway_name, existing_list=None, max_progeny=30):
    """
    Merge existing pathway protein list with PROGENy proteins.

    Core proteins from existing lists are kept as primary.
    PROGENy proteins are added as extended set.

    Parameters:
    -----------
    pathway_name : str
        Name of the pathway (must match PATHWAYS key or PROGENy name)
    existing_list : list, optional
        Existing curated list of proteins (if None, uses PATHWAYS)
    max_progeny : int
        Maximum PROGENy proteins to add

    Returns:
    --------
    tuple : (core_proteins, extended_proteins, all_proteins)
        - core_proteins: Original curated list
        - extended_proteins: Additional PROGENy proteins not in core
        - all_proteins: Combined unique list
    """
    # Mapping between internal pathway names and PROGENy names
    pathway_name_map = {
        'JAK_STAT': 'JAK-STAT',
        'NFkB_pathway': 'NFkB',
        'PI3K_AKT': 'PI3K',
        'TCR_signaling': 'TCR_signaling',
        'PAK_Rho': 'PAK_Rho',
        'Immune_checkpoint': 'Immune_checkpoint',
    }

    # Get existing list from PATHWAYS if not provided
    if existing_list is None:
        if pathway_name in PATHWAYS:
            existing_list = PATHWAYS[pathway_name]['proteins']
        else:
            existing_list = []

    core_proteins = list(existing_list)
    core_set = set(core_proteins)

    # Load PROGENy proteins
    progeny_all = load_progeny_proteins(max_per_pathway=max_progeny)

    # Map to PROGENy name
    progeny_name = pathway_name_map.get(pathway_name, pathway_name)

    # Get PROGENy proteins for this pathway
    progeny_proteins = progeny_all.get(progeny_name, [])

    # Extended proteins: in PROGENy but not in core
    extended_proteins = [p for p in progeny_proteins if p not in core_set][:max_progeny]

    # All proteins: core + extended (unique)
    all_proteins = core_proteins + extended_proteins

    return core_proteins, extended_proteins, all_proteins


def get_merged_pathway_proteins(detected_genes, pathway_name=None, max_progeny=30):
    """
    Get merged pathway proteins filtered to detected genes only.

    Parameters:
    -----------
    detected_genes : set
        Set of gene symbols detected in the dataset
    pathway_name : str, optional
        Specific pathway name (if None, returns all pathways)
    max_progeny : int
        Maximum PROGENy proteins to add per pathway

    Returns:
    --------
    dict : {pathway_name: {'core': [...], 'extended': [...], 'detected': [...], 'n_detected': int}}
    """
    if not isinstance(detected_genes, set):
        detected_genes = set(detected_genes)

    result = {}

    pathways_to_process = [pathway_name] if pathway_name else list(PATHWAYS.keys())

    for pname in pathways_to_process:
        if pname not in PATHWAYS:
            continue

        core, extended, all_proteins = merge_pathway_proteins(pname, max_progeny=max_progeny)

        # Filter to detected genes
        core_detected = [p for p in core if p in detected_genes]
        extended_detected = [p for p in extended if p in detected_genes]
        all_detected = [p for p in all_proteins if p in detected_genes]

        result[pname] = {
            'core': core,
            'extended': extended,
            'all': all_proteins,
            'core_detected': core_detected,
            'extended_detected': extended_detected,
            'detected': all_detected,
            'n_core': len(core),
            'n_extended': len(extended),
            'n_detected': len(all_detected),
        }

    if pathway_name:
        return result.get(pathway_name, {})
    return result


#===============================================================================
# STATISTICAL THRESHOLDS
#===============================================================================

STAT_THRESHOLDS = {
    'pvalue': 0.05,
    'padj': 0.05,           # Benjamini-Hochberg adjusted
    'log2fc': 0.585,        # 1.5-fold change
    'log2fc_stringent': 1.0,  # 2-fold change
    'fdr': 0.01,            # 1% FDR for identification
    'fdr_stringent': 0.001, # 0.1% FDR
}

# DEqMS-specific column names
DEQMS_COLUMNS = {
    'logfc': 'logFC',
    'pvalue': 'sca.P.Value',
    'padj': 'sca.adj.pval',
    'psm_count': 'count',
}

# limma-specific column names
LIMMA_COLUMNS = {
    'logfc': 'logFC',
    'pvalue': 'P.Value',
    'padj': 'adj.P.Val',
}

# FDR column name variants (for flexible column detection)
FDR_COLUMN_NAMES = [
    'q-value', 'qvalue', 'q_value', 'Q-Value', 'QValue',
    'Percolator q-Value', 'percolator_q_value',
    'FDR', 'fdr', 'PEP', 'posterior_error_prob',
    'Protein FDR Confidence', 'PSM FDR Confidence',
    'sca.adj.pval', 'adj.P.Val'  # DEqMS and limma specific
]

#===============================================================================
# TECHNICAL REPLICATE HANDLING
#===============================================================================
# CRITICAL: This experiment uses TECHNICAL replicates (same sample, multiple measurements)
# NOT biological replicates (different samples)
# Technical variation = measurement noise, should be aggregated for most plots

REPLICATE_TYPE = 'technical'  # 'technical' or 'biological'

# Plot types that should show INDIVIDUAL replicates (for QC purposes)
INDIVIDUAL_REPLICATE_PLOTS = [
    'pca', 'pca_2d', 'pca_3d', 'pca_loadings',
    'umap', 'tsne', 'mds',
    'correlation_heatmap', 'distance_heatmap',
    'dendrogram', 'hierarchical_clustering',
    'cv_analysis', 'cv_by_group',
    'replicate_scatter', 'replicate_correlation',
    'missing_value_heatmap',
    'identification_funnel',  # QC metrics
    'fraction_contribution',
    'score_distribution',
    'sina', 'beeswarm',  # Show all individual points
]

# Plot types that should use AGGREGATED data (Mean +/- SEM)
AGGREGATED_PLOTS = [
    'dose_response', 'dose_response_curve',
    'bar_plot', 'bar_chart', 'group_comparison',
    'protein_heatmap', 'pathway_heatmap',
    'box_plot',  # Can show mean overlay
    'forest_plot',
    'line_plot',
    'volcano',  # Statistics handle aggregation internally
    'waterfall',
    'lollipop',  # Typically shows aggregated values
]

def get_plot_mode(plot_type):
    """
    Determine if a plot should use individual replicates or aggregated data.

    Parameters:
    -----------
    plot_type : str
        Type of plot being generated

    Returns:
    --------
    str : 'individual' or 'aggregated'
    """
    plot_type_lower = plot_type.lower().replace(' ', '_').replace('-', '_')

    if any(p in plot_type_lower for p in INDIVIDUAL_REPLICATE_PLOTS):
        return 'individual'
    elif any(p in plot_type_lower for p in AGGREGATED_PLOTS):
        return 'aggregated'
    else:
        # Default to aggregated for technical replicates
        return 'aggregated' if REPLICATE_TYPE == 'technical' else 'individual'

def aggregate_by_group(df, tmt_cols, method='mean', return_stats=True):
    """
    Aggregate technical replicates to group-level statistics.

    Parameters:
    -----------
    df : pd.DataFrame
        Data matrix with proteins as rows
    tmt_cols : list
        TMT channel column names
    method : str
        Aggregation method: 'mean', 'median'
    return_stats : bool
        If True, return SEM and SD as well

    Returns:
    --------
    dict with keys:
        'means': DataFrame of group means
        'sems': DataFrame of group SEMs (if return_stats)
        'sds': DataFrame of group SDs (if return_stats)
        'n': dict of sample counts per group
    """
    import pandas as pd

    results = {'n': {}}

    group_data = {group: [] for group in GROUP_ORDER}

    # Map columns to groups
    for col in tmt_cols:
        group = get_group_from_channel(col)
        if group in group_data:
            group_data[group].append(col)

    # Calculate statistics
    means_dict = {}
    sems_dict = {}
    sds_dict = {}

    for group in GROUP_ORDER:
        cols = group_data[group]
        results['n'][group] = len(cols)

        if len(cols) > 0:
            group_vals = df[cols]

            if method == 'mean':
                means_dict[group] = group_vals.mean(axis=1)
            else:
                means_dict[group] = group_vals.median(axis=1)

            if return_stats and len(cols) > 1:
                sds_dict[group] = group_vals.std(axis=1, ddof=1)
                sems_dict[group] = group_vals.sem(axis=1)
            elif return_stats:
                sds_dict[group] = pd.Series(0, index=df.index)
                sems_dict[group] = pd.Series(0, index=df.index)

    results['means'] = pd.DataFrame(means_dict)

    if return_stats:
        results['sems'] = pd.DataFrame(sems_dict)
        results['sds'] = pd.DataFrame(sds_dict)

    return results

def get_group_summary_for_protein(df, protein_id, tmt_cols, protein_col=None):
    """
    Get mean +/- SEM for a specific protein across all groups.

    Parameters:
    -----------
    df : pd.DataFrame
        Data matrix
    protein_id : str
        Protein identifier to look up
    tmt_cols : list
        TMT channel columns
    protein_col : str
        Name of protein ID column (default: first column)

    Returns:
    --------
    dict : {group: {'mean': float, 'sem': float, 'sd': float, 'n': int, 'values': array}}
    """
    if protein_col is None:
        protein_col = df.columns[0]

    # Find protein row
    mask = df[protein_col].str.contains(protein_id, na=False, regex=False)
    if not mask.any():
        return None

    protein_data = df.loc[mask, tmt_cols].iloc[0]

    results = {}
    for group in GROUP_ORDER:
        group_cols = [col for col in tmt_cols if get_group_from_channel(col) == group]
        values = protein_data[group_cols].values.astype(float)
        values = values[~np.isnan(values)]

        if len(values) > 0:
            results[group] = {
                'mean': np.mean(values),
                'sem': stats.sem(values) if len(values) > 1 else 0,
                'sd': np.std(values, ddof=1) if len(values) > 1 else 0,
                'n': len(values),
                'values': values
            }

    return results

def calculate_fold_change(df, tmt_cols, reference_group='Vehicle', method='mean'):
    """
    Calculate fold change relative to reference group.

    Parameters:
    -----------
    df : pd.DataFrame
        Log2 intensity matrix
    tmt_cols : list
        TMT channel columns
    reference_group : str
        Group to use as denominator
    method : str
        'mean' or 'median'

    Returns:
    --------
    pd.DataFrame : log2 fold changes for each treatment group vs reference
    """
    import pandas as pd

    agg = aggregate_by_group(df, tmt_cols, method=method, return_stats=False)
    means = agg['means']

    fc_results = {}
    ref_mean = means[reference_group]

    for group in GROUP_ORDER:
        if group != reference_group:
            fc_results[f'{group}_vs_{reference_group}'] = means[group] - ref_mean  # log2 FC

    return pd.DataFrame(fc_results)

#===============================================================================
# UTILITY FUNCTIONS
#===============================================================================

def create_output_directories():
    """Create all output directories if they don't exist."""
    # Validate base directory first
    validate_base_directory()

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    LEGENDS_DIR.mkdir(parents=True, exist_ok=True)
    for name, path in OUTPUT_SUBDIRS.items():
        path.mkdir(parents=True, exist_ok=True)
        print(f"  Created/verified: {path}")

def get_group_color(group_name):
    """Get color for a treatment group."""
    return GROUP_COLORS.get(group_name, '#888888')

def get_sample_color(sample_name):
    """Get color for an individual sample."""
    return SAMPLE_COLORS.get(sample_name, '#888888')

def get_group_from_channel(channel):
    """
    Get treatment group from channel/column name.

    Handles multiple naming conventions:
    - TMT126, TMT127N, etc. (standard TMT names)
    - Vehicle_Rep1, IQDMA_1uM_Rep1, etc. (sample names)
    - Intensity Vehicle_Rep1, Intensity IQDMA_1uM_Rep1, etc. (with prefix)
    """
    channel_str = str(channel)

    # Method 1: Direct TMT channel lookup (TMT126, etc.)
    if channel_str in TMT_DESIGN:
        return TMT_DESIGN[channel_str]['group']

    # Method 2: Sample name lookup (Vehicle_Rep1, etc.)
    for tmt_key, info in TMT_DESIGN.items():
        if info['sample'] == channel_str:
            return info['group']

    # Method 3: Handle "Intensity X" prefix
    if channel_str.startswith('Intensity '):
        sample_part = channel_str.replace('Intensity ', '')
        for tmt_key, info in TMT_DESIGN.items():
            if info['sample'] == sample_part:
                return info['group']

    # Method 4: Parse group from column name patterns
    channel_lower = channel_str.lower()

    if 'vehicle' in channel_lower or 'control' in channel_lower or 'dmso' in channel_lower:
        return 'Vehicle'
    elif '10um' in channel_lower or '10µm' in channel_lower or '_10um' in channel_lower:
        return 'IQDMA_10uM'
    elif '2.5um' in channel_lower or '2_5um' in channel_lower or '2.5µm' in channel_lower:
        return 'IQDMA_2.5uM'
    elif '1um' in channel_lower or '1µm' in channel_lower:
        if '10' not in channel_lower:  # Make sure it's not 10uM
            return 'IQDMA_1uM'

    return 'Unknown'

def get_dose_from_channel(channel):
    """Get dose (uM) from TMT channel name."""
    return TMT_DESIGN.get(channel, {}).get('dose_uM', None)

def map_columns_to_groups(columns):
    """Map column names to their treatment groups."""
    return {col: get_group_from_channel(col) for col in columns}

def map_columns_to_doses(columns):
    """Map column names to their doses."""
    return {col: get_dose_from_channel(col) for col in columns}

def is_priority_protein(protein_name_or_uniprot):
    """Check if a protein is in the priority list (and detected)."""
    # Check by name
    if protein_name_or_uniprot in PRIORITY_PROTEINS:
        return PRIORITY_PROTEINS[protein_name_or_uniprot].get('detected', False)

    # Check by UniProt ID
    for name, info in PRIORITY_PROTEINS.items():
        if info.get('uniprot') == protein_name_or_uniprot:
            return info.get('detected', False)

    return False

def get_detected_priority_proteins_list():
    """Return list of detected priority protein names."""
    return [name for name, info in PRIORITY_PROTEINS.items() if info.get('detected', False)]

def get_intensity_columns():
    """
    Return list of TMT intensity column names.

    Returns:
    --------
    list : List of TMT channel names (e.g., ['TMT126', 'TMT127N', ...])
    """
    return SAMPLE_COLUMNS

def filter_detected_genes(gene_list, detected_set):
    """
    Filter gene list to only include detected genes.

    Parameters:
    -----------
    gene_list : list
        List of gene symbols to filter
    detected_set : set
        Set of detected gene symbols (from protein data)

    Returns:
    --------
    list : Filtered list containing only detected genes

    Example:
    --------
    >>> priority = ['STAT3', 'STAT5A', 'JAK2', 'PAK4']
    >>> detected = {'STAT3', 'STAT5A', 'PAK1', 'CDC42'}
    >>> filter_detected_genes(priority, detected)
    ['STAT3', 'STAT5A']
    """
    if not isinstance(detected_set, set):
        detected_set = set(detected_set)

    return [gene for gene in gene_list if gene in detected_set]

#===============================================================================
# LEGEND & ANNOTATION OVERLAP PREVENTION
#===============================================================================

def smart_legend_position(ax, preferred_loc='best', avoid_data=True):
    """
    Intelligently position legend to avoid overlapping with data.

    Parameters:
    -----------
    ax : matplotlib.axes.Axes
        The axes to add legend to
    preferred_loc : str
        Preferred location ('best', 'upper right', etc.)
    avoid_data : bool
        If True, try to find empty space

    Returns:
    --------
    Legend object
    """
    # Try preferred location first
    legend = ax.legend(loc=preferred_loc)

    if avoid_data and preferred_loc == 'best':
        # matplotlib's 'best' usually works well
        return legend

    # For specific locations, check if it overlaps and adjust
    renderer = ax.figure.canvas.get_renderer() if hasattr(ax.figure.canvas, 'get_renderer') else None

    if renderer:
        try:
            bbox = legend.get_window_extent(renderer)
            # If legend is outside axes, move it
            axes_bbox = ax.get_window_extent(renderer)
            if not axes_bbox.contains(bbox.x0, bbox.y0):
                legend.remove()
                legend = ax.legend(loc='best')
        except:
            pass

    return legend

def adjust_annotation_positions(ax, annotations, min_distance=20):
    """
    Adjust annotation positions to prevent overlap.

    Parameters:
    -----------
    ax : matplotlib.axes.Axes
        The axes containing annotations
    annotations : list
        List of annotation objects
    min_distance : float
        Minimum pixel distance between annotations
    """
    if len(annotations) < 2:
        return

    try:
        from adjustText import adjust_text
        # If adjustText is available, use it
        adjust_text(annotations, ax=ax)
    except ImportError:
        # Manual simple adjustment
        _simple_annotation_adjust(ax, annotations, min_distance)

def _simple_annotation_adjust(ax, annotations, min_distance=20):
    """
    Simple annotation position adjustment without external dependencies.
    Moves overlapping annotations vertically.
    """
    if not annotations:
        return

    # Get positions
    positions = []
    for ann in annotations:
        try:
            pos = ann.get_position()
            positions.append((ann, pos[0], pos[1]))
        except:
            continue

    # Sort by x position
    positions.sort(key=lambda x: x[1])

    # Check for vertical overlap at similar x positions
    for i in range(1, len(positions)):
        prev_ann, prev_x, prev_y = positions[i-1]
        curr_ann, curr_x, curr_y = positions[i]

        # If x positions are close
        if abs(curr_x - prev_x) < 0.1 * (ax.get_xlim()[1] - ax.get_xlim()[0]):
            # And y positions are close
            if abs(curr_y - prev_y) < 0.05 * (ax.get_ylim()[1] - ax.get_ylim()[0]):
                # Move current annotation up
                try:
                    new_y = prev_y + 0.05 * (ax.get_ylim()[1] - ax.get_ylim()[0])
                    curr_ann.set_position((curr_x, new_y))
                    positions[i] = (curr_ann, curr_x, new_y)
                except:
                    pass

def smart_axis_labels(ax, xlabel=None, ylabel=None, title=None, wrap_width=40):
    """
    Set axis labels with automatic text wrapping for long labels.

    Parameters:
    -----------
    ax : matplotlib.axes.Axes
    xlabel, ylabel, title : str
        Label texts
    wrap_width : int
        Maximum characters per line before wrapping
    """
    import textwrap

    if xlabel:
        if len(xlabel) > wrap_width:
            xlabel = '\n'.join(textwrap.wrap(xlabel, wrap_width))
        ax.set_xlabel(xlabel, fontsize=FONT_SIZE_LABEL)

    if ylabel:
        if len(ylabel) > wrap_width:
            ylabel = '\n'.join(textwrap.wrap(ylabel, wrap_width))
        ax.set_ylabel(ylabel, fontsize=FONT_SIZE_LABEL)

    if title:
        if len(title) > wrap_width:
            title = '\n'.join(textwrap.wrap(title, wrap_width))
        ax.set_title(title, fontsize=FONT_SIZE_TITLE, fontweight='bold')

def configure_legend_outside(ax, loc='right', bbox_offset=1.02):
    """
    Place legend outside the plot area to avoid overlap.

    Parameters:
    -----------
    ax : matplotlib.axes.Axes
    loc : str
        'right', 'bottom', 'top'
    bbox_offset : float
        Distance from axes edge

    Returns:
    --------
    Legend object
    """
    if loc == 'right':
        legend = ax.legend(loc='center left', bbox_to_anchor=(bbox_offset, 0.5))
    elif loc == 'bottom':
        legend = ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.15),
                          ncol=min(4, len(ax.get_legend_handles_labels()[1])))
    elif loc == 'top':
        legend = ax.legend(loc='lower center', bbox_to_anchor=(0.5, bbox_offset),
                          ncol=min(4, len(ax.get_legend_handles_labels()[1])))
    else:
        legend = ax.legend(loc='best')

    return legend

def auto_rotate_xticklabels(ax, max_label_length=10, rotation=45):
    """
    Automatically rotate x-tick labels if they're too long.

    Parameters:
    -----------
    ax : matplotlib.axes.Axes
    max_label_length : int
        Maximum label length before rotation
    rotation : int
        Rotation angle in degrees
    """
    labels = [item.get_text() for item in ax.get_xticklabels()]
    max_len = max((len(str(l)) for l in labels), default=0)

    if max_len > max_label_length:
        ax.set_xticklabels(labels, rotation=rotation, ha='right')

def prevent_title_overlap(fig, axes, suptitle=None, y_offset=1.02):
    """
    Adjust figure title position to prevent overlap with subplot titles.

    Parameters:
    -----------
    fig : matplotlib.figure.Figure
    axes : list or array of Axes
    suptitle : str
        Figure super title
    y_offset : float
        Y position for suptitle (>1 is above figure)
    """
    if suptitle:
        # Check if any subplot has a title
        has_subplot_titles = False
        if hasattr(axes, '__iter__'):
            for ax in np.array(axes).flatten():
                if ax.get_title():
                    has_subplot_titles = True
                    break
        else:
            has_subplot_titles = bool(axes.get_title())

        # Adjust y position if subplots have titles
        if has_subplot_titles:
            y_offset = max(y_offset, 1.05)

        fig.suptitle(suptitle, fontsize=FONT_SIZE_TITLE, fontweight='bold', y=y_offset)

def finalize_figure(fig, ax_or_axes, tight_layout=True, legend_loc='best'):
    """
    Apply final adjustments to prevent overlaps before saving.

    Call this before save_figure() for automatic cleanup.

    Parameters:
    -----------
    fig : matplotlib.figure.Figure
    ax_or_axes : Axes or array of Axes
    tight_layout : bool
        Apply tight_layout adjustment
    legend_loc : str or None
        Legend location, or None to skip legend adjustment
    """
    # Convert to list for uniform handling
    if hasattr(ax_or_axes, '__iter__'):
        axes = list(np.array(ax_or_axes).flatten())
    else:
        axes = [ax_or_axes]

    for ax in axes:
        # Auto-rotate x labels if needed
        auto_rotate_xticklabels(ax)

        # Adjust legend position
        if legend_loc and ax.get_legend():
            try:
                smart_legend_position(ax, preferred_loc=legend_loc)
            except:
                pass

    # Apply tight layout with padding
    if tight_layout:
        try:
            fig.tight_layout(pad=1.2)
        except:
            pass

def save_figure(fig, filename, output_subdir='qc', formats=['png']):
    """
    Save figure to specified output directory with consistent settings.

    Parameters:
    -----------
    fig : matplotlib.figure.Figure
        The figure to save
    filename : str
        Base filename (without extension)
    output_subdir : str
        Key from OUTPUT_SUBDIRS dict
    formats : list
        List of formats to save (e.g., ['png', 'pdf', 'svg'])
    """
    output_path = OUTPUT_SUBDIRS.get(output_subdir, OUTPUT_DIR)

    for fmt in formats:
        filepath = output_path / f"{filename}.{fmt}"
        fig.savefig(filepath, dpi=FIGURE_DPI, bbox_inches='tight',
                   facecolor='white', edgecolor='none')
        print(f"  Saved: {filepath}")

def print_section_header(title):
    """Print a formatted section header."""
    print("\n" + "=" * 70)
    print(f"  {title}")
    print("=" * 70)

def print_subsection(title):
    """Print a formatted subsection header."""
    print(f"\n  --- {title} ---")

def write_figure_legend(figure_id, title, description, methods, statistics=None,
                        data_source=None, output_file=None):
    """
    Write a figure legend in markdown format.

    Parameters:
    -----------
    figure_id : str
        Figure identifier (e.g., "1.1", "2.3")
    title : str
        Figure title
    description : str
        Main description of what the figure shows
    methods : str
        Brief methods description
    statistics : str, optional
        Statistical tests used
    data_source : str, optional
        Source data file
    output_file : str, optional
        Output markdown file (default: auto-generate in LEGENDS_DIR)
    """
    if output_file is None:
        output_file = OUTPUT_SUBDIRS['legends'] / f"fig_{figure_id.replace('.', '_')}_legend.md"

    legend_text = f"""# Figure {figure_id}: {title}

## Description
{description}

## Methods
{methods}
"""

    if statistics:
        legend_text += f"""
## Statistics
{statistics}
"""

    if data_source:
        legend_text += f"""
## Data Source
{data_source}
"""

    legend_text += f"""
---
*Generated: {__import__('datetime').datetime.now().strftime('%Y-%m-%d %H:%M:%S')}*
"""

    with open(output_file, 'w') as f:
        f.write(legend_text)

    print(f"  Legend saved: {output_file}")
    return output_file

#===============================================================================
# WEIGHTED PATHWAY SCORING (Phase 7 - Fig 5.27)
#===============================================================================

# Position weight: Role in signaling cascade
# Upstream regulators are weighted highest (kinases, TFs, receptors)
POSITION_WEIGHTS = {
    'upstream_regulator': 3.0,     # Kinases, TFs, receptors
    'signaling_intermediate': 2.0,  # Adaptors, secondary messengers
    'downstream_effector': 1.0,    # Target genes, effectors
}

# Map proteins to their pathway positions
PROTEIN_POSITIONS = {
    # Upstream regulators (kinases, TFs, receptors)
    'JAK1': 'upstream_regulator', 'JAK2': 'upstream_regulator', 'JAK3': 'upstream_regulator',
    'STAT1': 'upstream_regulator', 'STAT2': 'upstream_regulator', 'STAT3': 'upstream_regulator',
    'STAT4': 'upstream_regulator', 'STAT5A': 'upstream_regulator', 'STAT5B': 'upstream_regulator',
    'STAT6': 'upstream_regulator',
    'LCK': 'upstream_regulator', 'FYN': 'upstream_regulator', 'ZAP70': 'upstream_regulator',
    'NFKB1': 'upstream_regulator', 'NFKB2': 'upstream_regulator', 'RELA': 'upstream_regulator',
    'RELB': 'upstream_regulator', 'REL': 'upstream_regulator',
    'AKT1': 'upstream_regulator', 'AKT2': 'upstream_regulator', 'MTOR': 'upstream_regulator',
    'MAPK1': 'upstream_regulator', 'MAPK3': 'upstream_regulator',
    'PIK3CA': 'upstream_regulator', 'PIK3CB': 'upstream_regulator',

    # Signaling intermediates (adaptors, GTPases, scaffold proteins)
    'PAK1': 'signaling_intermediate', 'PAK2': 'signaling_intermediate', 'PAK4': 'signaling_intermediate',
    'CDC42': 'signaling_intermediate', 'RAC1': 'signaling_intermediate', 'RAC2': 'signaling_intermediate',
    'RHOA': 'signaling_intermediate', 'RHOB': 'signaling_intermediate',
    'PLCG1': 'signaling_intermediate', 'VAV1': 'signaling_intermediate', 'VAV3': 'signaling_intermediate',
    'GSK3A': 'signaling_intermediate', 'GSK3B': 'signaling_intermediate',
    'MAP2K1': 'signaling_intermediate', 'MAP2K2': 'signaling_intermediate',
    'GRB2': 'signaling_intermediate', 'SOS1': 'signaling_intermediate',
    'RPTOR': 'signaling_intermediate', 'RICTOR': 'signaling_intermediate',
    'TSC1': 'signaling_intermediate', 'TSC2': 'signaling_intermediate',
    'TRAF2': 'signaling_intermediate', 'TRAF6': 'signaling_intermediate',

    # Downstream effectors (target genes, cell cycle, apoptosis)
    'CCND1': 'downstream_effector', 'CCND2': 'downstream_effector', 'CCND3': 'downstream_effector',
    'MYC': 'downstream_effector', 'BCL2': 'downstream_effector', 'BCL2L1': 'downstream_effector',
    'CASP3': 'downstream_effector', 'CASP9': 'downstream_effector',
    'CDK1': 'downstream_effector', 'CDK2': 'downstream_effector', 'CDK4': 'downstream_effector',
    'BIRC5': 'downstream_effector', 'PIM1': 'downstream_effector', 'PIM2': 'downstream_effector',
    'EIF4E': 'downstream_effector', 'EIF4EBP1': 'downstream_effector',
    'RPS6KB1': 'downstream_effector', 'RPS6KB2': 'downstream_effector',
}

# Significance weight thresholds (based on DEqMS FDR)
SIGNIFICANCE_WEIGHTS = {
    'very_high': {'threshold': 0.001, 'weight': 3.0},  # FDR < 0.001
    'high': {'threshold': 0.01, 'weight': 2.0},        # FDR < 0.01
    'moderate': {'threshold': 0.05, 'weight': 1.5},    # FDR < 0.05
    'low': {'threshold': 1.0, 'weight': 1.0},          # FDR >= 0.05
}

# Effect weight thresholds (based on absolute log2FC)
EFFECT_WEIGHTS = {
    'large': {'threshold': 1.0, 'weight': 3.0},    # |log2FC| > 1.0
    'moderate': {'threshold': 0.5, 'weight': 2.0}, # |log2FC| > 0.5
    'small': {'threshold': 0.25, 'weight': 1.5},   # |log2FC| > 0.25
    'minimal': {'threshold': 0.0, 'weight': 1.0},  # |log2FC| <= 0.25
}

# 12 pathways for comprehensive weighted comparison (Fig 5.27)
WEIGHTED_PATHWAYS = [
    'JAK-STAT',          # PROGENy canonical
    'NFkB',              # PROGENy canonical
    'PI3K',              # PROGENy canonical
    'MAPK',              # PROGENy canonical
    'TNFa',              # PROGENy canonical
    'Hypoxia',           # PROGENy canonical
    'p53',               # PROGENy canonical
    'TGFb',              # PROGENy canonical
    'TCR_signaling',     # Custom CTCL-specific
    'PAK_Rho',           # Custom CTCL-specific
    'Apoptosis',         # Custom
    'Cell_Cycle',        # Custom
]

# Heatmap layout parameters for overlap fixes
HEATMAP_LAYOUT = {
    'figure_width_extra': 3,   # Additional inches for whitespace
    'right_margin': 0.75,      # tight_layout rect right bound (25% margin)
    'colorbar_x': 0.02,        # Colorbar left position (top-left)
    'colorbar_y': 0.82,        # Colorbar bottom position
    'colorbar_width': 0.03,    # Colorbar width
    'colorbar_height': 0.15,   # Colorbar height
}

#===============================================================================
# VERSION INFO
#===============================================================================

VERSION = "2.1"
VERSION_DATE = "2025-12-20"
VERSION_NOTES = """
v2.1 (2025-12-20): Phase 7 weighted pathway scoring
- Added POSITION_WEIGHTS, PROTEIN_POSITIONS for hierarchical weighting
- Added SIGNIFICANCE_WEIGHTS, EFFECT_WEIGHTS for DEqMS-based weighting
- Added WEIGHTED_PATHWAYS list for 12-pathway comparison
- Added HEATMAP_LAYOUT parameters for overlap fixes

v2.0 (2025-12-18): Comprehensive audit fixes
- Updated INPUT_FILES paths from v2.31 to v2.32
- Added Phase 5 statistical output paths
- Added detection status to PRIORITY_PROTEINS
- Added PHOSPHOPROTEOMICS_AVAILABLE flag
- Added CIRCOS configuration
- Added STRING_CONFIDENCE_THRESHOLD
- Added audience-specific output directories
- Added MODERN_VIZ_STYLES configuration
- Cross-referenced with All_fig_v2.md and FIGURE_DATASET_MAPPING_v2.md

v1.0 (2025-12-13): Initial version
"""

#===============================================================================
# INITIALIZATION
#===============================================================================

if __name__ == "__main__":
    print(f"PXD035699 Visualization Configuration Module v{VERSION}")
    print(f"Date: {VERSION_DATE}")
    print("-" * 50)
    print("\nCreating output directories...")
    create_output_directories()
    print("\nConfiguration loaded successfully!")
    print(f"\nInput files configured: {len(INPUT_FILES)}")
    print(f"Priority proteins defined: {len(PRIORITY_PROTEINS)}")
    print(f"  - Detected: {len([p for p in PRIORITY_PROTEINS.values() if p.get('detected', False)])}")
    print(f"  - Not detected: {len([p for p in PRIORITY_PROTEINS.values() if not p.get('detected', False)])}")
    print(f"Pathways defined: {len(PATHWAYS)}")
    print(f"\nPhosphoproteomics available: {PHOSPHOPROTEOMICS_AVAILABLE}")
    print(f"STRING confidence threshold: {STRING_CONFIDENCE_THRESHOLD}")
