# Phases 9-10: Kinome-Proteomics Integration

## Overview

Multi-omics integration between kinome inhibitor screen and quantitative proteomics. Validates kinase inhibition through substrate-level protein changes.

## Directory Structure

```
10_kinome_proteome_integration/
├── generate_section8_figures.py    # Master generator
├── kinome_proteome_correlation/    # Concordance analysis
├── network_analysis/               # Network visualizations
├── mechanistic_model/              # Biological interpretation
└── utils/                          # Shared utilities
```

## Analysis Types

### Concordance Analysis
- RRHO-style concordance heatmaps
- Quadrant scatter plots (4D)
- Forest plots with odds ratios

### Network Analysis
- Circos integration plots
- Kinase-substrate networks
- Sankey diagrams

### Mechanistic Models
- Radial butterfly charts
- Pathway sunbursts

## Key Scripts

| Script | Output Figure |
|--------|---------------|
| `figure_08_1_rrho_concordance.py` | RRHO heatmap |
| `figure_08_2_quadrant_scatter.py` | 4D bubble plot |
| `figure_08_3_forest_plot.py` | Odds ratio forest |
| `figure_13_multiomics_circos.py` | Multi-track circos |
| `figure_07b_radial_dendrogram.py` | Butterfly chart |

## Key Results

- **28 kinases detected** in proteomics matching screen targets
- **Concordance**: Higher kinome inhibition → more negative Hedges' g
- **PAK substrate enrichment**: OR=4.91 (p<0.001)

## Usage

```bash
# Generate all Section 8 figures
python generate_section8_figures.py

# Or individual figures
python kinome_proteome_correlation/figure_08_1_rrho_concordance.py
```
