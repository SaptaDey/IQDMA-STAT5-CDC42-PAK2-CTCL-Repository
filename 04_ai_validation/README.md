# Phase 3: AI Spectral Validation

## Overview

Validation of variant peptide identifications using Koina AI-predicted spectra. This provides orthogonal evidence for peptide assignments.

## Method

Koina server provides deep learning-predicted MS2 spectra. We calculate Normalized Spectral Similarity (NSS) between observed and predicted spectra.

## Scripts

| Script | Purpose |
|--------|---------|
| `phase3_ai_validation.py` | AI validation framework |
| `phase3_koina_query.py` | Koina server API interaction |

## Validation Criteria

- **NSS > 0.80**: High confidence match
- **NSS 0.60-0.80**: Moderate confidence
- **NSS < 0.60**: Low confidence, requires manual inspection

## Koina API

```python
# Example query
from koina import Koina
predictor = Koina("Prosit_2020_intensity_HCD")
predicted_spectrum = predictor.predict(peptide_sequence, charge, collision_energy)
```

## Output

- `ai_validated_psms.tsv` - PSMs with NSS scores
- `spectral_comparison_plots/` - Visual comparisons
