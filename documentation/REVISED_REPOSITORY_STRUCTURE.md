# REVISED REPOSITORY STRUCTURE
## IQDMA-STAT5-CDC42-PAK2-CTCL-Repository

**Based on complete workflow analysis - 2026-01-06**

---

## Complete Phase Structure (12 Phases)

| Phase | Name | Scripts | Status |
|-------|------|---------|--------|
| **Proteomics Pipeline** |
| Phase 0 | Database Preparation | 2 | Multipass database construction |
| Phase 1 | Canonical Search (Tier 1) | 5 | MSFragger + MSBooster + Percolator |
| Phase 2 | Variant Rescue (Tier 2) | 3 | CTCL driver mutation search |
| Phase 3 | AI Validation | 2 | Koina spectral matching |
| Phase 4 | Quantification | 5 | TMT, QRILC, Deconvolution, BSA |
| Phase 5 | Statistical Analysis | 3 | DEqMS, limma, ANOVA |
| Phase 6 | Visualization | 38 | 11 batch scripts + specialized |
| Phase 7 | Network Analysis | 2 | OmniPath integration |
| **Kinome Pipeline** |
| Phase 8 | Kinome Screen | 8 | Screen processing & visualization |
| **Integration Pipeline** |
| Phase 9-10 | Kinome-Proteomics Integration | 23 | Multi-omics correlation |
| **Manuscript (not included)** |
| Phase 11-12 | Manuscript Writing | - | Not for data repository |

**TOTAL: ~115 scripts for GitHub Repository**

---

## REVISED DIRECTORY STRUCTURE

```
IQDMA-STAT5-CDC42-PAK2-CTCL-Repository/
│
├── README.md                              # Main overview + workflow diagram
├── LICENSE                                # MIT License
├── requirements.txt                       # Python dependencies
├── environment.yml                        # Conda environment
│
├── 01_database_construction/              # Phase 0: Multipass Database Strategy
│   ├── README.md
│   ├── build_expanded_microdatabase.py    # CTCL driver variant database (75 variants)
│   ├── add_pak_variants.py                # PAK1/2/4 variant addition
│   └── generate_decoys.py                 # Reversed decoy generation
│
├── 02_msfragger_search/                   # Phase 1: Canonical Search (Tier 1)
│   ├── README.md
│   ├── run_tier1_raw.sh                   # Main Tier 1 orchestration
│   ├── run_msfragger_tier1.sh             # MSFragger wrapper
│   ├── tier1_canonical.params             # Search parameters
│   ├── run_fragpipe_tier.sh               # FragPipe multi-tier wrapper
│   └── PIPELINE_COMMANDS_v1.0.json        # Complete command reference
│
├── 03_variant_rescue/                     # Phase 2: CTCL Variant Rescue (Tier 2)
│   ├── README.md
│   ├── run_phase2_variant_rescue.sh       # Variant rescue search
│   ├── phase2_variant_rescue.params       # Rescue search parameters
│   ├── analyze_phase2_variants.py         # Variant analysis & filtering
│   └── check_variant_specificity.py       # Variant peptide validation
│
├── 04_ai_validation/                      # Phase 3: Koina Spectral Matching
│   ├── README.md
│   ├── phase3_ai_validation.py            # AI validation framework
│   └── phase3_koina_query.py              # Koina server interaction
│
├── 05_quantification/                     # Phase 4: TMT Quantification (4 subphases)
│   ├── README.md
│   ├── subphase_4.1_tmt_extraction/
│   │   └── run_phase4_v2_32_pyteomics_multitrack.sh  # Multi-track TMT extraction
│   ├── subphase_4.2_qrilc_imputation/
│   │   ├── run_phase4_v2_35_categorization_qrilc.sh
│   │   └── run_phase4_v2_35_categorization_qrilc_hardened.sh  # FINAL hardened
│   ├── subphase_4.3_deconvolution/
│   │   └── run_phase4_v2_36_deconvolution.sh
│   └── subphase_4.4_contamination/
│       └── run_phase4_bsa_contamination_assessment_v2.sh
│
├── 06_statistical_analysis/               # Phase 5: DEqMS Statistics
│   ├── README.md
│   ├── run_phase5_statistical_analysis_v5.sh  # FINAL statistical analysis
│   ├── config_visualization_v2.py         # Master configuration
│   └── calculate_hedges_g_deconvolved.py  # Effect size calculations
│
├── 07_visualization/                      # Phase 6: Figure Generation
│   ├── README.md
│   ├── run_all_visualizations.py          # Master orchestrator
│   ├── verify_all_figures.py              # QC verification
│   │
│   ├── batch_scripts/                     # 11 Core Batch Scripts
│   │   ├── batch1_qc_figures.py           # QC figures (S1)
│   │   ├── batch2_sample_level.py         # t-SNE, PCA (Fig 6A, S2)
│   │   ├── batch3_differential_expression.py  # Volcano plots (Fig 6F-G)
│   │   ├── batch4_dose_response.py        # Dose-response curves (Fig 7-8)
│   │   ├── batch5_heatmaps_clustering.py  # Heatmaps (Fig 8, S5)
│   │   ├── batch5_omnipath_pathways.py    # OmniPath integration
│   │   ├── batch6_pathway_enrichment.py   # GSEA/Pathway (Fig 9-10)
│   │   ├── batch7_networks_circos.py      # Networks, Circos (Fig 11-12)
│   │   ├── batch8_ctcl_specific.py        # CTCL-specific (Fig 10-12)
│   │   ├── batch9_validation_comparison.py # Effect sizes (Fig 6B,D, S3)
│   │   ├── batch10_composite_figures.py   # Publication composites
│   │   └── batch11_inflammation_analysis_v2.py  # Inflammation markers
│   │
│   ├── cdc42_discovery/                   # CDC42 Isoform Discovery
│   │   ├── fig_9_6_effect_size_comprehensive.py  # CDC42 g=-4.25
│   │   ├── cdc42_peptide_validation_v2.py
│   │   ├── cdc42_structural_analysis.py   # Lipid/PTM switch
│   │   ├── fig_9_7_isoform_differential_response.py
│   │   └── fig_9_10_cdc42_ptm_mechanism.py
│   │
│   ├── correlation_analysis/              # Correlation Statistics
│   │   ├── fig_7_21_correlation_with_significance.py
│   │   └── fig_7_21_spearman_with_pvalues.py  # pY-STAT5 r=+0.57→-0.74
│   │
│   └── utilities/
│       ├── fetch_uniprot_localization.py
│       └── map_supplementary_figures.py
│
├── 08_network_analysis/                   # Phase 7: OmniPath Networks
│   ├── README.md
│   ├── omnipath_worklow.py
│   └── omnipat_heatmap_example.py
│
├── 09_kinome_analysis/                    # Phase 8: Kinome Screen
│   ├── README.md
│   ├── run_analysis.sh                    # Entry point
│   ├── screen_processing/
│   │   ├── kinome_analysis.py             # Main kinome analysis
│   │   ├── advanced_analysis.py
│   │   └── master_coordinator.py
│   ├── pathway_inhibition/
│   │   ├── create_crosstalk_figures.py
│   │   └── pathway_crosstalk_analysis.py
│   └── visualization/
│       ├── improved_network.py
│       └── compile_final_uniform.py
│
├── 10_kinome_proteome_integration/        # Phases 9-10: Multi-omics Integration
│   ├── README.md
│   ├── kinome_proteome_correlation/
│   │   ├── figure_02_kinase_substrate_chord.py
│   │   ├── figure_04_kinome_upset.py
│   │   ├── figure_05_hedges_g_kinome_overlay.py
│   │   ├── figure_08_1_rrho_concordance.py
│   │   ├── figure_08_2_quadrant_scatter.py
│   │   ├── figure_08_3_forest_plot.py
│   │   ├── figure_08_5_kea3_heatmap.py
│   │   ├── run_concordance_28kinases.py
│   │   └── run_substrate_enrichment_28kinases.py
│   ├── network_analysis/
│   │   ├── figure_01_pathway_circos.py
│   │   ├── figure_03_enhanced_sankey.py
│   │   ├── figure_06_kinase_substrate_network_v2.py
│   │   ├── figure_08_4_ks_network.py
│   │   ├── figure_08_7_circos_integration.py
│   │   └── figure_13_multiomics_circos.py
│   ├── mechanistic_model/
│   │   ├── figure_07b_radial_dendrogram.py
│   │   └── figure_12sb_pathway_sunburst.py
│   └── utils/
│       ├── __init__.py
│       └── hedges_g_loader.py
│
├── 11_utilities/                          # Cross-phase Utilities
│   ├── README.md
│   ├── spectrum_processing/
│   │   ├── split_mgf_by_fraction.py
│   │   ├── merge_pin.py
│   │   ├── merge_pin_boosted.py
│   │   └── extract_unmatched_spectra.py
│   ├── qc_validation/
│   │   ├── qc_percolator_analysis.sh
│   │   ├── verify_priority_proteins.sh
│   │   ├── verify_checkpoint2_qc.sh
│   │   └── validate_tier_pipeline.sh
│   └── quantification/
│       ├── assess_bsa_contamination.py
│       ├── compare_multitrack_ranked_v3.py
│       ├── create_tmt_matrix_manual.py
│       └── generate_protein_summary.py
│
├── data/                                  # Reference Data
│   ├── README.md                          # Data availability (PRIDE PXD035699)
│   └── kinome/
│       └── kinome_screen_data.tsv         # Kinome screen data
│
└── documentation/
    ├── FIGURE_SCRIPT_MAPPING.md           # Complete figure → script mapping
    ├── WORKFLOW_DIAGRAM.md                # Pipeline flowchart
    └── MULTIPASS_STRATEGY.md              # Database construction strategy
```

---

## KEY IMPROVEMENTS FROM ORIGINAL

1. **Phase 0 (Database Construction)** - Now explicit with multipass strategy
2. **Phase 4 Split into Subphases** - All 4 subphases clearly separated
3. **Variant Rescue** - Separate directory with CTCL-specific scripts
4. **AI Validation** - Koina spectral matching now explicit
5. **CDC42 Discovery** - Dedicated subdirectory for key finding
6. **Utilities Consolidated** - Cross-phase utilities in single location

---

## SCRIPTS TO INCLUDE (COMPLETE LIST)

### Phase 0: Database Construction (3 scripts)
- `build_expanded_microdatabase.py`
- `add_pak_variants.py`
- `generate_decoys.py`

### Phase 1: MSFragger Search (5 scripts)
- `run_tier1_raw.sh`
- `run_msfragger_tier1.sh`
- `tier1_canonical.params`
- `run_fragpipe_tier.sh`
- `PIPELINE_COMMANDS_v1.0.json`

### Phase 2: Variant Rescue (4 scripts)
- `run_phase2_variant_rescue.sh`
- `phase2_variant_rescue.params`
- `analyze_phase2_variants.py`
- `check_variant_specificity.py`

### Phase 3: AI Validation (2 scripts)
- `phase3_ai_validation.py`
- `phase3_koina_query.py`

### Phase 4: Quantification (5 scripts)
- `run_phase4_v2_32_pyteomics_multitrack.sh`
- `run_phase4_v2_35_categorization_qrilc.sh`
- `run_phase4_v2_35_categorization_qrilc_hardened.sh` (FINAL)
- `run_phase4_v2_36_deconvolution.sh`
- `run_phase4_bsa_contamination_assessment_v2.sh`

### Phase 5: Statistics (3 scripts)
- `run_phase5_statistical_analysis_v5.sh`
- `config_visualization_v2.py`
- `calculate_hedges_g_deconvolved.py`

### Phase 6: Visualization (38 scripts)
- 11 batch scripts (batch1-batch11_v2)
- 5 CDC42 discovery scripts
- 2 correlation scripts
- 3 utility scripts
- + other specialized scripts

### Phase 7: Network Analysis (2 scripts)
- `omnipath_worklow.py`
- `omnipat_heatmap_example.py`

### Phase 8: Kinome Analysis (8 scripts)
- `run_analysis.sh`
- `kinome_analysis.py`
- `advanced_analysis.py`
- `master_coordinator.py`
- `create_crosstalk_figures.py`
- `pathway_crosstalk_analysis.py`
- `improved_network.py`
- `compile_final_uniform.py`

### Phases 9-10: Integration (23 scripts)
- 9 correlation scripts
- 7 network analysis scripts
- 2 mechanistic model scripts
- 2 utility scripts
- + legend scripts

### Utilities (15 scripts)
- 4 spectrum processing
- 4 QC validation
- 4 quantification
- + supporting scripts

---

## TOTAL: ~115 scripts

This revised structure accurately reflects the sophisticated multipass proteomics pipeline with all subphases properly represented.
