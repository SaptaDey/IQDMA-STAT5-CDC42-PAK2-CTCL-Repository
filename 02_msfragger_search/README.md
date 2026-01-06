# Phase 1: Canonical Search (Tier 1)

## Overview

First-pass search against the canonical human proteome using MSFragger with MSBooster spectral prediction enhancement.

## Pipeline

```
Raw Files → MSFragger 4.3 → MSBooster → Percolator 3.6.5 → 1% FDR PSMs
```

## Scripts

| Script | Purpose |
|--------|---------|
| `run_tier1_raw.sh` | Main Tier 1 orchestration script |
| `run_msfragger_tier1.sh` | MSFragger execution wrapper |
| `tier1_canonical.params` | MSFragger search parameters |
| `run_fragpipe_tier.sh` | FragPipe multi-tier wrapper |
| `PIPELINE_COMMANDS_v1.0.json` | Complete command reference |

## Key Parameters

```
precursor_mass_tolerance = 20 ppm
fragment_mass_tolerance = 0.5 Da (SPS-MS3 ion trap)
enzyme = Trypsin/P
missed_cleavages = 2
variable_mods = Oxidation (M), Acetyl (Protein N-term)
fixed_mods = Carbamidomethyl (C), TMT11plex (K, N-term)
```

## Output

- `tier1_percolator_psms.tsv` - PSM-level results at 1% FDR
- `tier1_percolator_peptides.tsv` - Peptide-level results
- Unmatched spectra exported for Phase 2

## Critical Notes

- **MSBooster is MANDATORY** for closed search (improves FDR by ~15%)
- Use semicolon (;) as protein delimiter in Percolator
- Decoy prefix must be `rev_`
