# Phase 2: CTCL Variant Rescue (Tier 2)

## Overview

Second-pass search of unmatched spectra against CTCL driver mutation database to rescue variant peptides missed in canonical search.

## Rationale

Standard proteome databases miss disease-specific mutations. This phase searches spectra that failed Phase 1 against our curated CTCL mutation database.

## Scripts

| Script | Purpose |
|--------|---------|
| `run_phase2_variant_rescue.sh` | Variant rescue search execution |
| `phase2_variant_rescue.params` | Modified search parameters |
| `analyze_phase2_variants.py` | Variant analysis and filtering |
| `check_variant_specificity.py` | Validate variant peptide uniqueness |

## Workflow

1. Extract unmatched spectra from Phase 1
2. Search against CTCL variant database
3. Apply strict FDR control (1% PSM level)
4. Filter for variant-specific peptides
5. Validate by spectral quality

## Variant Database

- 75 disease-specific mutations
- 20 CTCL driver genes
- Both missense and truncating variants

## Output

- `phase2_variant_psms.tsv` - Variant PSMs at 1% FDR
- `variant_peptide_summary.tsv` - Unique variant peptides identified
