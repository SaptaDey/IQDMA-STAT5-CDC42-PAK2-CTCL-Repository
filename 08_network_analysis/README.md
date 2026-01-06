# Phase 7: Network Analysis

## Overview

OmniPath-based pathway activity analysis and protein-protein interaction networks.

## Scripts

| Script | Purpose |
|--------|---------|
| `omnipath_worklow.py` | Core OmniPath workflow |
| `omnipat_heatmap_example.py` | Pathway activity heatmap |

## OmniPath Integration

OmniPath provides curated:
- Protein-protein interactions
- Kinase-substrate relationships
- Pathway annotations
- Transcription factor targets

## Key Pathways Analyzed

- JAK/STAT signaling
- MAPK/ERK cascade
- PI3K/AKT pathway
- CDC42/RAC1 signaling
- Cell cycle regulation

## Usage

```python
import omnipath as op
from decoupler import run_ulm

# Get pathway activities
activities = run_ulm(mat=expression_matrix, net=pathway_network)
```

## Output

- Pathway activity heatmaps
- Protein-protein interaction networks
- Cytokine/receptor categorization
