# IQDMA Disrupts STAT5 Nuclear Transport Through CDC42-PAK2 Axis Collapse in Cutaneous T-Cell Lymphoma

[![DOI](https://img.shields.io/badge/PRIDE-PXD035699-blue)](https://www.ebi.ac.uk/pride/archive/projects/PXD035699)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## Overview

This repository contains the complete computational pipeline for the proteomics and kinome analysis presented in our manuscript. The pipeline implements a sophisticated **multipass search strategy** for maximum peptide/protein identification while maintaining strict FDR control.

## Key Findings

- **CDC42 isoform-specific response**: Prenylated CDC42 (g=-4.25) vs brain isoform (g=-0.22)
- **pY-STAT5 correlation reversal**: r=+0.57 (Vehicle) → r=-0.74 (10μM IQDMA)
- **PAK substrate enrichment**: OR=4.91 (p<0.001) in depleted proteins
- **28 kinases detected** in proteomics matching kinome screen targets

## Data Availability

- **Proteomics raw data**: PRIDE [PXD035699](https://www.ebi.ac.uk/pride/archive/projects/PXD035699)
- **Kinome screen data**: EMBO Molecular Medicine (Supplementary Data)
- **In vivo/IHC data**: Generated using GraphPad Prism 10 and QuPath

## Repository Structure

```
IQDMA-STAT5-CDC42-PAK2-CTCL-Repository/
│
├── 01_database_construction/     # Phase 0: Multipass database strategy
├── 02_msfragger_search/          # Phase 1: Canonical search (Tier 1)
├── 03_variant_rescue/            # Phase 2: CTCL variant rescue (Tier 2)
├── 04_ai_validation/             # Phase 3: Koina AI spectral matching
├── 05_quantification/            # Phase 4: TMT quantification (4 subphases)
│   ├── subphase_4.1_tmt_extraction/
│   ├── subphase_4.2_qrilc_imputation/
│   ├── subphase_4.3_deconvolution/
│   └── subphase_4.4_contamination/
├── 06_statistical_analysis/      # Phase 5: DEqMS statistics
├── 07_visualization/             # Phase 6: Figure generation
│   ├── batch_scripts/            # 12 core batch scripts
│   ├── cdc42_discovery/          # CDC42 isoform discovery
│   └── correlation_analysis/     # pY-STAT5 correlation
├── 08_network_analysis/          # Phase 7: OmniPath networks
├── 09_kinome_analysis/           # Phase 8: Kinome screen
├── 10_kinome_proteome_integration/ # Phases 9-10: Multi-omics
├── 11_utilities/                 # Cross-phase utilities
├── data/                         # Reference data
└── documentation/                # Detailed documentation
```

## Pipeline Overview

### Proteomics Pipeline (Phases 0-7)

| Phase | Description | Key Tools |
|-------|-------------|-----------|
| 0 | Database Construction | Custom FASTA (75 CTCL variants) |
| 1 | Canonical Search | MSFragger 4.3 + MSBooster + Percolator 3.6.5 |
| 2 | Variant Rescue | CTCL driver mutation database |
| 3 | AI Validation | Koina spectral matching (NSS > 0.80) |
| 4 | Quantification | TMT 11-plex + QRILC + Deconvolution |
| 5 | Statistics | DEqMS + Hedges' g effect sizes |
| 6 | Visualization | Publication-quality figures |
| 7 | Networks | OmniPath pathway analysis |

### Kinome Pipeline (Phase 8)

Multi-agent analysis of kinome inhibitor screen data with pathway crosstalk visualization.

### Integration Pipeline (Phases 9-10)

Concordance analysis between kinome inhibition and proteomics effect sizes.

## Quick Start

### Prerequisites

```bash
# Python 3.9+
pip install -r requirements.txt

# Or using conda
conda env create -f environment.yml
conda activate iqdma-ctcl
```

### External Tools Required

- [FragPipe](https://fragpipe.nesvilab.org/) (v21.1+)
- [MSFragger](https://msfragger.nesvilab.org/) (v4.3+)
- [Percolator](http://percolator.ms/) (v3.6.5)
- R with `imputeLCMD` package

## Critical Parameters

| Parameter | Value | Rationale |
|-----------|-------|-----------|
| PSM FDR | ≤1% | Publication standard |
| Fragment tolerance | 0.5 Da | SPS-MS3 ion trap |
| Protein delimiter | Semicolon (;) | Percolator format |
| Decoy prefix | rev_ | Database convention |

## Priority Proteins

STAT3, STAT5A, STAT5B, PAK1, PAK2, PAK4, CDC42, RAC1

## Citation

If you use this pipeline, please cite:

> [Manuscript citation pending publication]

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact

For questions about the analysis pipeline, please open an issue in this repository.
