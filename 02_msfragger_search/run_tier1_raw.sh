#!/bin/bash
#===============================================================================
# Tier 1 Canonical Search - Native .raw files
# Pipeline: MSFragger → MSBooster → Percolator
# PXD035699: IQDMA Treatment of SeAx CTCL Cells
#===============================================================================

set -e

# Configuration
PROJECT_DIR="/mnt/storage_4t/pxdo35699_SPS_deep_2025"
JAVA_HOME="${PROJECT_DIR}/tools/jdk-21.0.2"
TOOLS_DIR="${PROJECT_DIR}/tools/fragpipe/tools"
TOOLS_DIR_23="${PROJECT_DIR}/tools/fragpipe-23.1/tools"
DATABASE="${PROJECT_DIR}/databases/pass1_target_decoy_database.fasta"
RAW_DIR="${PROJECT_DIR}/raw_data_30112025"
WORKDIR="${PROJECT_DIR}/analyzed_dataset_30112025/tier1_canonical_raw"
MZML_DIR="${PROJECT_DIR}/mzml_30112025"
SCRIPTS_DIR="${PROJECT_DIR}/Scripts_30112025"

# Tool paths
MSFRAGGER_JAR="${TOOLS_DIR}/MSFragger-4.3/MSFragger-4.3.jar"
MSBOOSTER_JAR="${TOOLS_DIR_23}/MSBooster-1.3.17.jar"
PERCOLATOR="${TOOLS_DIR_23}/percolator_3_7_1/linux/percolator"

# Java settings
export JAVA_HOME
export PATH="${JAVA_HOME}/bin:${PATH}"

# Thread settings
THREADS=62

mkdir -p "${WORKDIR}"
cd "${WORKDIR}"

LOGFILE="${WORKDIR}/tier1_pipeline_$(date +%Y%m%d_%H%M%S).log"

exec > >(tee -a "${LOGFILE}") 2>&1

echo "=============================================="
echo "TIER 1 CANONICAL SEARCH - NATIVE .RAW FILES"
echo "=============================================="
echo "Start: $(date)"
echo "Threads: ${THREADS}"
echo "RAM: 256 GB"
echo "Database: ${DATABASE}"
echo ""

#===============================================================================
# STEP 1: MSFragger Search on .raw files
#===============================================================================
echo "=============================================="
echo "STEP 1: MSFragger Search (.raw files)"
echo "=============================================="
echo "Start: $(date)"

java -Xmx256G \
    -jar "${MSFRAGGER_JAR}" \
    "${SCRIPTS_DIR}/tier1_canonical.params" \
    ${RAW_DIR}/*.raw

echo "MSFragger completed: $(date)"
echo ""

# Check output
echo "Generated PIN files:"
ls -la *.pin 2>/dev/null || echo "ERROR: No PIN files generated"

# Merge PIN files
echo "Merging PIN files..."
FIRST_PIN=$(ls *.pin | head -1)
head -1 "${FIRST_PIN}" > tier1_merged.pin
for pin in *.pin; do
    if [ "$pin" != "tier1_merged.pin" ]; then
        tail -n +2 "$pin" >> tier1_merged.pin
    fi
done
echo "Merged: tier1_merged.pin ($(wc -l < tier1_merged.pin) lines)"
echo ""

#===============================================================================
# STEP 2: MSBooster AI Rescoring
#===============================================================================
echo "=============================================="
echo "STEP 2: MSBooster AI Rescoring"
echo "=============================================="
echo "Start: $(date)"

java -Xmx64G \
    -jar "${MSBOOSTER_JAR}" \
    --pinPaths "${WORKDIR}/tier1_merged.pin" \
    --spectraDir "${MZML_DIR}" \
    --spectraRTPredModel DIA-NN \
    --useRT true \
    --useSpectra true \
    --numThreads ${THREADS}

echo "MSBooster completed: $(date)"

# Find MSBooster output
BOOSTED_PIN=$(ls *_rescore.pin 2>/dev/null | head -1)
if [ -n "${BOOSTED_PIN}" ]; then
    echo "MSBooster output: ${BOOSTED_PIN}"
else
    echo "ERROR: MSBooster output not found"
    exit 1
fi
echo ""

#===============================================================================
# STEP 3: Percolator FDR Control
#===============================================================================
echo "=============================================="
echo "STEP 3: Percolator FDR Control"
echo "=============================================="
echo "Start: $(date)"

"${PERCOLATOR}" \
    --only-psms \
    --no-terminate \
    --post-processing-tdc \
    --num-threads ${THREADS} \
    --results-psms "${WORKDIR}/tier1_percolator_psms.tsv" \
    --results-peptides "${WORKDIR}/tier1_percolator_peptides.tsv" \
    --decoy-results-psms "${WORKDIR}/tier1_percolator_decoy_psms.tsv" \
    "${BOOSTED_PIN}"

echo "Percolator completed: $(date)"
echo ""

#===============================================================================
# STEP 4: QC Summary
#===============================================================================
echo "=============================================="
echo "STEP 4: QC Summary"
echo "=============================================="

if [ -f "${WORKDIR}/tier1_percolator_psms.tsv" ]; then
    PSMS_1PCT=$(awk -F'\t' 'NR>1 && $3 <= 0.01' "${WORKDIR}/tier1_percolator_psms.tsv" | wc -l)
    PEPTIDES_1PCT=$(awk -F'\t' 'NR>1 && $3 <= 0.01 {print $5}' "${WORKDIR}/tier1_percolator_psms.tsv" | sort -u | wc -l)
    PROTEINS_1PCT=$(awk -F'\t' 'NR>1 && $3 <= 0.01 {print $6}' "${WORKDIR}/tier1_percolator_psms.tsv" | tr ';' '\n' | grep -v '^rev_' | grep -v '^$' | sort -u | wc -l)

    echo "Results at 1% FDR:"
    echo "  PSMs: ${PSMS_1PCT}"
    echo "  Peptides: ${PEPTIDES_1PCT}"
    echo "  Proteins: ${PROTEINS_1PCT}"
else
    echo "ERROR: Percolator output not found"
    exit 1
fi

echo ""
echo "=============================================="
echo "TIER 1 PIPELINE COMPLETED"
echo "=============================================="
echo "End: $(date)"
echo "Log: ${LOGFILE}"
