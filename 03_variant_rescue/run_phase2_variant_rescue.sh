#!/bin/bash
# ============================================================================
# Phase 2: Variant Rescue Search Pipeline
# PXD035699: IQDMA Treatment of SeAx CTCL Cells
#
# Purpose: Search for CTCL driver mutations using expanded micro-database
# Database: ctcl_driver_microdatabase_expanded_target_decoy.fasta (150 entries)
# Pipeline: MSFragger → MSBooster → Percolator
#
# Date: 2025-12-08
# ============================================================================

set -e  # Exit on error

# =============================================================================
# ENVIRONMENT SETUP
# =============================================================================
PROJECT_ROOT="/mnt/storage_4t/pxdo35699_SPS_deep_2025"
RAW_DIR="${PROJECT_ROOT}/raw_data_30112025"
OUTPUT_DIR="${PROJECT_ROOT}/analyzed_dataset_30112025/phase2_variant_rescue"
SCRIPTS_DIR="${PROJECT_ROOT}/Scripts_30112025"
TOOLS_DIR="${PROJECT_ROOT}/tools"

# Tool paths
MSFRAGGER_JAR="${TOOLS_DIR}/fragpipe/tools/MSFragger-4.3/MSFragger-4.3.jar"
MSBOOSTER_JAR="${TOOLS_DIR}/fragpipe/tools/MSBooster-1.2.31.jar"
PERCOLATOR="${TOOLS_DIR}/fragpipe/tools/percolator_3_6_5/linux/percolator"
JAVA="${TOOLS_DIR}/jdk-21.0.2/bin/java"

# Parameters
PARAMS_FILE="${SCRIPTS_DIR}/phase2_variant_rescue.params"

# Create output directory
mkdir -p "${OUTPUT_DIR}"

# Log file
LOG_FILE="${OUTPUT_DIR}/phase2_pipeline_$(date +%Y%m%d_%H%M%S).log"

echo "============================================" | tee -a "${LOG_FILE}"
echo "Phase 2: Variant Rescue Search Pipeline" | tee -a "${LOG_FILE}"
echo "Started: $(date)" | tee -a "${LOG_FILE}"
echo "============================================" | tee -a "${LOG_FILE}"

# =============================================================================
# STEP 1: MSFragger Database Search
# =============================================================================
echo "" | tee -a "${LOG_FILE}"
echo "[STEP 1] MSFragger Search against CTCL Micro-Database" | tee -a "${LOG_FILE}"
echo "Database: ctcl_driver_microdatabase_expanded_target_decoy.fasta (150 entries)" | tee -a "${LOG_FILE}"

cd "${OUTPUT_DIR}"

# Run MSFragger on all RAW files
${JAVA} -Xmx64G -jar "${MSFRAGGER_JAR}" \
    "${PARAMS_FILE}" \
    "${RAW_DIR}"/*.raw \
    2>&1 | tee -a "${LOG_FILE}"

echo "[STEP 1] MSFragger completed: $(date)" | tee -a "${LOG_FILE}"

# =============================================================================
# STEP 2: MSBooster AI Rescoring
# =============================================================================
echo "" | tee -a "${LOG_FILE}"
echo "[STEP 2] MSBooster AI Rescoring" | tee -a "${LOG_FILE}"

# Create MSBooster parameters file
cat > "${OUTPUT_DIR}/msbooster_params.txt" << 'MSBOOSTER_EOF'
numThreads = 62
DiasearchParams = null
rtModel = DIA-NN
spectraModel = DIA-NN
predFile = null
spectraRTPredFile = null
useDetect = false
usedSpectra = ${OUTPUT_DIR}
modelToSearch = null
massTolerance = 20
rtTolerance = 300
useMultipleCorrelatedFeatures = true
outputFolder = ${OUTPUT_DIR}
findBestRtModel = false
findBestSpectraModel = false
rtMinLoessBandwidth = 0.01
rtMaxLoessBandwidth = 0.25
rtLoessBandwidthIncrement = 0.02
useSpectraRT = true
MSBOOSTER_EOF

# Run MSBooster on all PIN files
${JAVA} -Xmx32G -jar "${MSBOOSTER_JAR}" \
    --paramsList "${OUTPUT_DIR}/msbooster_params.txt" \
    --pinFiles "${OUTPUT_DIR}"/*.pin \
    --spectraDir "${RAW_DIR}" \
    2>&1 | tee -a "${LOG_FILE}"

echo "[STEP 2] MSBooster completed: $(date)" | tee -a "${LOG_FILE}"

# =============================================================================
# STEP 3: Merge Boosted PIN Files
# =============================================================================
echo "" | tee -a "${LOG_FILE}"
echo "[STEP 3] Merging Boosted PIN Files" | tee -a "${LOG_FILE}"

# Merge all boosted PIN files
FIRST_FILE=1
for f in "${OUTPUT_DIR}"/*_edited.pin; do
    if [ $FIRST_FILE -eq 1 ]; then
        cat "$f" > "${OUTPUT_DIR}/phase2_merged_boosted.pin"
        FIRST_FILE=0
    else
        tail -n +2 "$f" >> "${OUTPUT_DIR}/phase2_merged_boosted.pin"
    fi
done

echo "Merged PIN file created: phase2_merged_boosted.pin" | tee -a "${LOG_FILE}"

# =============================================================================
# STEP 4: Percolator FDR Control
# =============================================================================
echo "" | tee -a "${LOG_FILE}"
echo "[STEP 4] Percolator FDR Control" | tee -a "${LOG_FILE}"

${PERCOLATOR} \
    --num-threads 62 \
    --results-psms "${OUTPUT_DIR}/phase2_percolator_psms.tsv" \
    --results-peptides "${OUTPUT_DIR}/phase2_percolator_peptides.tsv" \
    --decoy-results-psms "${OUTPUT_DIR}/phase2_percolator_decoy_psms.tsv" \
    --decoy-results-peptides "${OUTPUT_DIR}/phase2_percolator_decoy_peptides.tsv" \
    --decoy-prefix rev_ \
    --only-psms \
    --post-processing-tdc \
    "${OUTPUT_DIR}/phase2_merged_boosted.pin" \
    2>&1 | tee -a "${LOG_FILE}"

echo "[STEP 4] Percolator completed: $(date)" | tee -a "${LOG_FILE}"

# =============================================================================
# STEP 5: Generate Summary Statistics
# =============================================================================
echo "" | tee -a "${LOG_FILE}"
echo "[STEP 5] Generating Summary Statistics" | tee -a "${LOG_FILE}"

# Count PSMs at 1% FDR
PSM_COUNT=$(awk -F'\t' 'BEGIN{count=0} NR>1 && $3+0<=0.01 {count++} END{print count}' "${OUTPUT_DIR}/phase2_percolator_psms.tsv")
echo "PSMs at 1% FDR: ${PSM_COUNT}" | tee -a "${LOG_FILE}"

# Count unique peptides at 1% FDR
PEPTIDE_COUNT=$(awk -F'\t' 'NR>1 && $3+0<=0.01 {peptides[$5]=1} END{print length(peptides)}' "${OUTPUT_DIR}/phase2_percolator_psms.tsv")
echo "Unique peptides at 1% FDR: ${PEPTIDE_COUNT}" | tee -a "${LOG_FILE}"

# Count unique proteins at 1% FDR
PROTEIN_COUNT=$(awk -f "${SCRIPTS_DIR}/count_proteins.awk" "${OUTPUT_DIR}/phase2_percolator_psms.tsv")
echo "Unique proteins at 1% FDR: ${PROTEIN_COUNT}" | tee -a "${LOG_FILE}"

echo "" | tee -a "${LOG_FILE}"
echo "============================================" | tee -a "${LOG_FILE}"
echo "Phase 2 Pipeline COMPLETED: $(date)" | tee -a "${LOG_FILE}"
echo "============================================" | tee -a "${LOG_FILE}"

# Create completion marker
touch "${OUTPUT_DIR}/PHASE2_COMPLETE"
echo "Results in: ${OUTPUT_DIR}" | tee -a "${LOG_FILE}"
