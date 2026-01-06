# Data Directory

## Overview

Reference data files for the analysis pipeline.

## Data Availability

### Proteomics Raw Data
- **Repository**: PRIDE
- **Accession**: [PXD035699](https://www.ebi.ac.uk/pride/archive/projects/PXD035699)
- **Content**: Raw MS files, search results, quantification matrices

### Kinome Screen Data
- **Repository**: EMBO Molecular Medicine (Supplementary Data)
- **File**: `kinome_screen_data.tsv`
- **Content**: Kinase inhibition percentages for 97 kinases

### In Vivo/IHC Data
- **Source**: GraphPad Prism 10 files
- **Content**: Tumor growth curves, survival analysis, IHC quantification
- **Note**: Not included in repository (non-computational)

## Included Files

```
data/
└── kinome/
    └── kinome_screen_data.tsv  # Kinome screen results
```

## File Format

### kinome_screen_data.tsv
```
Kinase    Pathway              Inhibition_Pct
PAK1      CDC42/RAC Signaling  87.3
PAK2      CDC42/RAC Signaling  82.1
JAK1      JAK/STAT Signaling   76.5
...
```

## Reproducing the Analysis

1. Download raw proteomics data from PRIDE PXD035699
2. Place in appropriate input directories
3. Run pipeline phases sequentially
4. Compare outputs with published results
