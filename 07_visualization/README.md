# Phase 6: Visualization

## Overview

Publication-quality figure generation for 15 main figures and 20 supplementary figures.

## Directory Structure

```
07_visualization/
├── batch_scripts/        # 12 core batch visualization scripts
├── cdc42_discovery/      # CDC42 isoform-specific analysis
├── correlation_analysis/ # pY-STAT5 correlation analysis
└── utilities/            # Helper functions
```

## Batch Scripts

| Script | Figures Generated |
|--------|-------------------|
| `batch1_qc_figures.py` | S1 (QC metrics) |
| `batch2_sample_level.py` | Fig 6A, S2 (t-SNE, PCA) |
| `batch3_differential_expression.py` | Fig 6F-G, S2 (Volcano) |
| `batch4_dose_response.py` | Fig 6C-E, 7, S4 |
| `batch5_heatmaps_clustering.py` | Fig 8, S5, S6A |
| `batch6_pathway_enrichment.py` | Fig 9, S6B, S7, S8 |
| `batch7_networks_circos.py` | Fig 12D-E |
| `batch8_ctcl_specific.py` | Fig 10-12A-C, S10, S13-16 |
| `batch9_validation_comparison.py` | Fig 6B,D, S3 |
| `batch10_composite_figures.py` | Publication composites |
| `batch11_inflammation_analysis_v2.py` | Inflammation markers |

## Key Discoveries

### CDC42 Isoform Discovery
- `fig_9_6_effect_size_comprehensive.py` - CDC42 g=-4.25 vs brain isoform g=-0.22
- `cdc42_structural_analysis.py` - Lipid/PTM switch mechanism

### pY-STAT5 Correlation
- `fig_7_21_spearman_with_pvalues.py` - r=+0.57 (Vehicle) → r=-0.74 (10μM)

## Usage

```bash
# Run all visualizations
python batch_scripts/batch1_qc_figures.py
python batch_scripts/batch2_sample_level.py
# ... etc

# Or use master orchestrator
python run_all_visualizations.py
```
