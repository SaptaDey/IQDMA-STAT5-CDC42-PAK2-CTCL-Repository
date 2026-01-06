# Figure-to-Script Mapping
## IQDMA-STAT5-CDC42-PAK2-CTCL Manuscript

Generated: 2026-01-06

---

## Main Figures (15 total)

### Block 1: Kinome Screen (Figures 1-2)
| Figure | Panel | Script | Source Directory |
|--------|-------|--------|------------------|
| Figure 1 | A-D | `kinome_analysis.py` | kinomescreen_analysis_data_iqdma/ |
| Figure 1 | E-F | `improved_network.py` | kinomescreen_analysis_data_iqdma/ |
| Figure 2 | A-C | `create_crosstalk_figures.py` | kinomescreen_analysis_data_iqdma/ |
| Figure 2 | D | `pathway_crosstalk_analysis.py` | kinomescreen_analysis_data_iqdma/ |

### Block 2: In Vivo Validation (Figures 3-5)
| Figure | Panel | Script | Source Directory |
|--------|-------|--------|------------------|
| Figure 3 | A-L | **GraphPad Prism** | External (no script) |
| Figure 4 | A-L | **GraphPad Prism** | External (no script) |
| Figure 5 | A-F | **GraphPad Prism + QuPath** | External (no script) |

### Block 3: Proteomics (Figures 6-12)
| Figure | Panel | Script | Source Directory |
|--------|-------|--------|------------------|
| Figure 6 | A | `batch2_sample_level.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 6 | B,D | `batch9_validation_comparison.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 6 | C,E | `batch4_dose_response.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 6 | F,G | `batch3_differential_expression.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 7 | A-C | `batch4_dose_response.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 8 | A-D | `batch5_heatmaps_clustering.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 9 | A-B | `batch6_pathway_enrichment.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 10 | A-H | `batch8_ctcl_specific.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 11 | A-E | `batch8_ctcl_specific.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 12 | A-C | `batch8_ctcl_specific.py` | Scripts_30112025/phase_5_visualization/ |
| Figure 12 | D-E | `batch7_networks_circos.py` | Scripts_30112025/phase_5_visualization/ |

### Block 4: Integration (Figures 13-15)
| Figure | Panel | Script | Source Directory |
|--------|-------|--------|------------------|
| Figure 13 | A | `figure_01_pathway_circos.py` | Kinome_Proteomics_Integration/scripts/ |
| Figure 13 | B | `figure_02_kinase_substrate_chord.py` | Kinome_Proteomics_Integration/scripts/ |
| Figure 13 | C | `figure_08_1_rrho_concordance.py` | Kinome_Proteomics_Integration/scripts/ |
| Figure 14 | A | `figure_08_2_quadrant_scatter.py` | Kinome_Proteomics_Integration/scripts/ |
| Figure 14 | B | `figure_08_3_forest_plot.py` | Kinome_Proteomics_Integration/scripts/ |
| Figure 14 | C | `figure_08_4_ks_network.py` | Kinome_Proteomics_Integration/scripts/ |
| Figure 15 | A | `figure_13_multiomics_circos.py` | Kinome_Proteomics_Integration/scripts/ |
| Figure 15 | B | `figure_12sb_pathway_sunburst.py` | Kinome_Proteomics_Integration/scripts/ |
| Figure 15 | C | `figure_07b_radial_dendrogram.py` | Kinome_Proteomics_Integration/scripts/ |

---

## Supplementary Figures (20 total)

| Figure | Panels | Script | Source Directory |
|--------|--------|--------|------------------|
| S1 | A-H | `batch1_qc_figures.py` | Scripts_30112025/phase_5_visualization/ |
| S2 | A,C,F | `batch2_sample_level.py` | Scripts_30112025/phase_5_visualization/ |
| S2 | B,D,E | `batch3_differential_expression.py` | Scripts_30112025/phase_5_visualization/ |
| S3 | A-C | `batch9_validation_comparison.py` | Scripts_30112025/phase_5_visualization/ |
| S4 | A-D | `batch4_dose_response.py` | Scripts_30112025/phase_5_visualization/ |
| S5 | A-I | `batch5_heatmaps_clustering.py` | Scripts_30112025/phase_5_visualization/ |
| S6 | A | `batch5_heatmaps_clustering.py` | Scripts_30112025/phase_5_visualization/ |
| S6 | B | `batch6_pathway_enrichment.py` | Scripts_30112025/phase_5_visualization/ |
| S7 | A | `batch6_pathway_enrichment.py` | Scripts_30112025/phase_5_visualization/ |
| S8 | A-B | `batch6_pathway_enrichment.py` | Scripts_30112025/phase_5_visualization/ |
| S9 | A-B | `batch7_networks_correlation.py` | Scripts_30112025/phase_5_visualization/ |
| S10 | A-D | `batch8_ctcl_specific.py` | Scripts_30112025/phase_5_visualization/ |
| S11 | A-D | `fig_9_6_effect_size_comprehensive.py` | Scripts_30112025/phase_5_visualization/ |
| S12 | A-C | `cdc42_structural_analysis.py` | Scripts_30112025/phase_5_visualization/ |
| S13-S16 | - | `batch8_ctcl_specific.py` | Scripts_30112025/phase_5_visualization/ |
| S17 | A-C | `figure_03_enhanced_sankey.py` | Kinome_Proteomics_Integration/scripts/ |
| S18 | A-B | `figure_04_kinome_upset.py` | Kinome_Proteomics_Integration/scripts/ |
| S19 | A-C | `figure_05_hedges_g_kinome_overlay.py` | Kinome_Proteomics_Integration/scripts/ |
| S20 | A-D | `figure_08_5_kea3_heatmap.py` | Kinome_Proteomics_Integration/scripts/ |

---

## Core Batch Scripts Summary

| Script | Figures Generated | Line Count |
|--------|-------------------|------------|
| `batch1_qc_figures.py` | S1 | ~56 KB |
| `batch2_sample_level.py` | 6A, S2 | ~54 KB |
| `batch3_differential_expression.py` | 6F-G, S2 | ~45 KB |
| `batch4_dose_response.py` | 6C-E, 7, S4 | ~85 KB |
| `batch5_heatmaps_clustering.py` | 8, S5, S6A | ~106 KB |
| `batch6_pathway_enrichment.py` | 9, S6B, S7, S8 | ~60 KB |
| `batch7_networks_circos.py` | 12D-E | ~103 KB |
| `batch8_ctcl_specific.py` | 10-12A-C, S10, S13-16 | ~137 KB |
| `batch9_validation_comparison.py` | 6B,D, S3 | ~72 KB |

---

## Pipeline Scripts (Preprocessing → Analysis)

### Phase 1: Database & Search
| Script | Purpose |
|--------|---------|
| `build_expanded_microdatabase.py` | Build target FASTA database |
| `add_pak_variants.py` | Add PAK1/2/4 variants |
| `generate_decoys.py` | Generate rev_ decoy sequences |
| `run_msfragger_tier1.sh` | MSFragger canonical search |
| `tier1_canonical.params` | Search parameters |

### Phase 2: FDR Control
| Script | Purpose |
|--------|---------|
| `merge_pin.py` | Merge Percolator PIN files |
| `merge_pin_boosted.py` | Merge MSBooster-enhanced files |
| `qc_percolator_analysis.sh` | Percolator 1% FDR |

### Phase 3: Quantification
| Script | Purpose |
|--------|---------|
| `run_phase4_v2_35_categorization_qrilc_hardened.sh` | QRILC imputation (FINAL) |
| `run_phase4_v2_36_deconvolution.sh` | Isoform deconvolution |

### Phase 4: Statistics
| Script | Purpose |
|--------|---------|
| `run_phase5_statistical_analysis_v5.sh` | DEqMS analysis (FINAL) |
| `calculate_hedges_g_deconvolved.py` | Effect size calculation |
| `config_visualization_v2.py` | Master configuration |

---

## Key Findings Scripts

| Discovery | Script | Key Result |
|-----------|--------|------------|
| CDC42 isoform | `fig_9_6_effect_size_comprehensive.py` | g=-4.25 vs g=-0.22 |
| pY-STAT5 correlation | `fig_7_21_spearman_with_pvalues.py` | r=+0.57→-0.74 |
| PAK substrate enrichment | `run_substrate_enrichment_28kinases.py` | OR=4.91 |

---

## External Tools (No Scripts)

| Figure | Tool | Output |
|--------|------|--------|
| Figures 3-5 | GraphPad Prism 10 | Tumor growth, survival curves |
| Figure 5 | QuPath | IHC quantification |
| Figure 5 | Leica LAS X | Microscopy images |

---

*This mapping ensures complete reproducibility from raw data to publication figures.*
