# Phase 5: Statistical Analysis

## Overview

DEqMS-based differential expression analysis with Hedges' g effect size calculations for dose-response characterization.

## Scripts

| Script | Purpose |
|--------|---------|
| `run_phase5_statistical_analysis_v5.sh` | Main DEqMS analysis (FINAL) |
| `config_visualization_v2.py` | Master configuration for all analyses |
| `calculate_hedges_g_deconvolved.py` | Effect size calculations |

## Statistical Methods

### DEqMS
Variance-stabilized differential expression for proteomics with peptide count-based weighting.

### Hedges' g
Bias-corrected standardized mean difference:
- Small effect: |g| < 0.8
- Notable effect: 0.8 ≤ |g| < 1.5
- Strong effect: 1.5 ≤ |g| < 3.0
- Definitive effect: |g| ≥ 3.0

### Correction Factors
- 1μM/2.5μM (n=3 vs n=3): J = 0.8235
- 10μM (n=2 vs n=3): J = 0.7692

## Output

- `deqms_results_all_comparisons.tsv` - Full DEqMS output
- `fig_9_6_effect_size_statistics.tsv` - Hedges' g values
- `significant_proteins_1pct_fdr.tsv` - Proteins at 1% FDR
