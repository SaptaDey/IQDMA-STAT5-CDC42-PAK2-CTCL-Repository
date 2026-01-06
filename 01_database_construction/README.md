# Phase 0: Database Construction

## Overview

This phase constructs the multipass search database for maximum peptide identification. The strategy combines canonical SwissProt sequences with CTCL-specific driver mutations.

## Database Strategy

1. **Pass 1 (Canonical)**: Human SwissProt + isoforms + contaminants
2. **Pass 2 (Variant Rescue)**: CTCL driver mutations (75 variants across 20 genes)

## Scripts

| Script | Purpose |
|--------|---------|
| `build_expanded_microdatabase.py` | Build CTCL variant FASTA with 75 mutations |
| `add_pak_variants.py` | Add PAK1/2/4 specific variants |
| `generate_decoys.py` | Generate reversed decoy sequences (rev_ prefix) |

## Key Genes with Variants

- **JAK/STAT pathway**: JAK1, JAK2, JAK3, STAT3, STAT5B
- **MAPK/ERK pathway**: NRAS, KRAS, BRAF, MAP2K1
- **Epigenetic regulators**: DNMT3A, TET2, IDH2, ARID1A
- **T-cell signaling**: PLCG1, CD28, CARD11, PRKCB

## Output

- `ctcl_driver_microdatabase_expanded.fasta` - Target database
- `ctcl_driver_microdatabase_expanded_target_decoy.fasta` - With decoys

## Usage

```bash
# Build expanded microdatabase
python build_expanded_microdatabase.py

# Add PAK variants
python add_pak_variants.py

# Generate decoys
python generate_decoys.py input.fasta output_target_decoy.fasta
```
