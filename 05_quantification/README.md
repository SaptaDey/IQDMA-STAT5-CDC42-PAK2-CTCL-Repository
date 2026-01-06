# Phase 4: TMT Quantification

## Overview

Four-subphase quantification pipeline for TMT 11-plex data with sophisticated imputation and deconvolution.

## Experimental Design

| Channel | Condition |
|---------|-----------|
| 126-128N | Vehicle (n=3) |
| 128C-129N | 1 μM IQDMA (n=3) |
| 129C-130N | 2.5 μM IQDMA (n=3) |
| 130C-131 | 10 μM IQDMA (n=2) |

## Subphases

### Subphase 4.1: TMT Extraction
Direct reporter ion extraction from mzML using pyteomics. Bypasses Philosopher to preserve biological signal.

### Subphase 4.2: QRILC Imputation
Quantile Regression Imputation of Left-Censored data for missing values. Uses R `imputeLCMD` package.

**CRITICAL**: Use `_hardened.sh` version which includes pre-flight checks for R package availability.

### Subphase 4.3: Deconvolution
Mathematical deconvolution for shared peptides. Distributes intensities proportionally based on unique peptide evidence.

### Subphase 4.4: BSA Contamination
Assessment of bovine FBS contamination despite PBS washes.

## Scripts

| Subphase | Script |
|----------|--------|
| 4.1 | `run_phase4_v2_32_pyteomics_multitrack.sh` |
| 4.2 | `run_phase4_v2_35_categorization_qrilc_hardened.sh` (FINAL) |
| 4.3 | `run_phase4_v2_36_deconvolution.sh` |
| 4.4 | `run_phase4_bsa_contamination_assessment_v2.sh` |

## Output

- `protein_intensity_matrix_qrilc.tsv` - Imputed intensities
- `protein_intensity_matrix_deconvolved.tsv` - Deconvolved intensities
- `bsa_contamination_report.pdf` - QC report
