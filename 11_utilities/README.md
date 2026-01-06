# Cross-Phase Utilities

## Overview

Shared utility scripts used across multiple phases of the analysis pipeline.

## Directory Structure

```
11_utilities/
├── spectrum_processing/   # MGF/PIN file handling
├── qc_validation/         # Quality control scripts
└── quantification/        # Quantification helpers
```

## Spectrum Processing

| Script | Purpose |
|--------|---------|
| `split_mgf_by_fraction.py` | Split MGF files by LC fraction |
| `merge_pin.py` | Merge Percolator PIN files |
| `merge_pin_boosted.py` | Merge MSBooster-enhanced PIN |
| `extract_unmatched_spectra.py` | Extract unmatched for Phase 2 |

## QC Validation

| Script | Purpose |
|--------|---------|
| `qc_percolator_analysis.sh` | Percolator FDR analysis |
| `verify_priority_proteins.sh` | Check priority protein detection |

## Quantification

| Script | Purpose |
|--------|---------|
| `create_tmt_matrix_manual.py` | Manual TMT matrix creation |
| `generate_protein_summary.py` | Protein-level summary |

## Usage

These utilities are called by main phase scripts but can also be used independently:

```bash
# Split MGF by fraction
python spectrum_processing/split_mgf_by_fraction.py input.mgf output_dir/

# Verify priority proteins
./qc_validation/verify_priority_proteins.sh results.tsv
```
