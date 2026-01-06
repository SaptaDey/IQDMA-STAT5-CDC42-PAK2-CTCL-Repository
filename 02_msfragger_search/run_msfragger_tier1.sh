#!/bin/bash
#===============================================================================
# MSFragger Tier 1 Canonical Search
# PXD035699: IQDMA Treatment of SeAx CTCL Cells
#
# Step 1 of pipeline: MSFragger -> MSBooster -> Percolator
#
# Generated: 2025-12-06
#===============================================================================

set -e

# Configuration
PROJECT_DIR="/mnt/storage_4t/pxdo35699_SPS_deep_2025"
JAVA_HOME="${PROJECT_DIR}/tools/jdk-21.0.2"
MSFRAGGER_JAR="${PROJECT_DIR}/tools/fragpipe/tools/MSFragger-4.3/MSFragger-4.3.jar"
PARAMS="${PROJECT_DIR}/Scripts_30112025/tier1_canonical.params"
RAW_DIR="${PROJECT_DIR}/raw_data_30112025"
WORKDIR="${PROJECT_DIR}/analyzed_dataset_30112025/tier1_canonical_raw"

# Java settings
export JAVA_HOME
export PATH="${JAVA_HOME}/bin:${PATH}"

# Create output directory
mkdir -p "${WORKDIR}"
cd "${WORKDIR}"

# Log file
LOGFILE="${WORKDIR}/tier1_msfragger_$(date +%Y%m%d_%H%M%S).log"

echo "=============================================="
echo "MSFragger Tier 1 Canonical Search"
echo "=============================================="
echo ""
echo "Configuration:"
echo "  Java: $(java -version 2>&1 | head -1)"
echo "  MSFragger: ${MSFRAGGER_JAR}"
echo "  Params: ${PARAMS}"
echo "  Output: ${WORKDIR}"
echo ""
echo "Start time: $(date)"
echo ""

# List raw files
echo "Raw files to process:"
ls -1 ${RAW_DIR}/*.raw
echo ""

# Run MSFragger
echo "Running MSFragger..."
echo ""

java -Xmx256G \
    -jar "${MSFRAGGER_JAR}" \
    "${PARAMS}" \
    ${RAW_DIR}/*.raw \
    2>&1 | tee "${LOGFILE}"

echo ""
echo "=============================================="
echo "MSFragger completed!"
echo "=============================================="
echo "End time: $(date)"
echo ""

# Check output
echo "Generated files:"
ls -la *.pepXML *.pin 2>/dev/null || echo "Check log for errors"
echo ""
echo "Log file: ${LOGFILE}"
