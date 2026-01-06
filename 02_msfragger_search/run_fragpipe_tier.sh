#!/bin/bash
#===============================================================================
# FragPipe Tier Execution Script
# PXD035699: IQDMA Treatment of SeAx CTCL Cells
#
# Usage: ./run_fragpipe_tier.sh <tier_number>
#        tier_number: 1 (canonical), 2a (semi-specific), 2b (phospho), 3 (open-mod)
#
# This script runs FragPipe 23.1 in headless mode with:
#   - MSFragger 4.3 for database search
#   - MSBooster 1.3.17 for AI rescoring
#   - Percolator 3.7.1 for FDR control
#   - Philosopher 5.1.2 for post-processing
#   - TMT-Integrator 6.1.1 for TMT quantification
#
# System: 64 cores, 256 GB RAM allocated
# Input: Native .raw files (8 fractions)
# Database: pass1_target_decoy_database.fasta (85,452 entries)
#
# Generated: 2025-12-06
#===============================================================================

set -e  # Exit on error

# Configuration
PROJECT_DIR="/mnt/storage_4t/pxdo35699_SPS_deep_2025"
FRAGPIPE_DIR="${PROJECT_DIR}/tools/fragpipe-23.1"
JAVA_HOME="${PROJECT_DIR}/tools/jdk-21.0.2"
SCRIPTS_DIR="${PROJECT_DIR}/Scripts_30112025"
RESULTS_BASE="${PROJECT_DIR}/analyzed_dataset_30112025"

# FragPipe settings
RAM=256
THREADS=0  # Auto-allocate all available cores

# Export Java
export JAVA_HOME
export PATH="${JAVA_HOME}/bin:${PATH}"

# Manifest file (shared across all tiers)
MANIFEST="${SCRIPTS_DIR}/fragpipe_manifest.fp-manifest"

# Function to display usage
usage() {
    echo "Usage: $0 <tier_number>"
    echo "  tier_number: 1, 2a, 2b, or 3"
    echo ""
    echo "  1  - Tier 1: Canonical tryptic search"
    echo "  2a - Tier 2A: Semi-specific search"
    echo "  2b - Tier 2B: Phosphoproteomics search"
    echo "  3  - Tier 3: Open modification search"
    echo ""
    echo "Example: $0 1"
    exit 1
}

# Check arguments
if [ $# -ne 1 ]; then
    usage
fi

TIER="$1"

# Set tier-specific variables
case "${TIER}" in
    1)
        TIER_NAME="tier1_canonical"
        WORKFLOW="${SCRIPTS_DIR}/workflows/tier1_canonical.workflow"
        WORKDIR="${RESULTS_BASE}/tier1_canonical_raw"
        ;;
    2a)
        TIER_NAME="tier2a_semi_specific"
        WORKFLOW="${SCRIPTS_DIR}/workflows/tier2a_semi_specific.workflow"
        WORKDIR="${RESULTS_BASE}/tier2a_semi_specific_raw"
        ;;
    2b)
        TIER_NAME="tier2b_phospho"
        WORKFLOW="${SCRIPTS_DIR}/workflows/tier2b_phospho.workflow"
        WORKDIR="${RESULTS_BASE}/tier2b_phospho_raw"
        ;;
    3)
        TIER_NAME="tier3_open_mod"
        WORKFLOW="${SCRIPTS_DIR}/workflows/tier3_open_mod.workflow"
        WORKDIR="${RESULTS_BASE}/tier3_open_mod_raw"
        ;;
    *)
        echo "ERROR: Unknown tier '${TIER}'"
        usage
        ;;
esac

# Verify files exist
echo "=============================================="
echo "FragPipe Tier Execution: ${TIER_NAME}"
echo "=============================================="
echo ""
echo "Checking prerequisites..."

if [ ! -f "${MANIFEST}" ]; then
    echo "ERROR: Manifest file not found: ${MANIFEST}"
    exit 1
fi
echo "  [OK] Manifest: ${MANIFEST}"

if [ ! -f "${WORKFLOW}" ]; then
    echo "ERROR: Workflow file not found: ${WORKFLOW}"
    exit 1
fi
echo "  [OK] Workflow: ${WORKFLOW}"

if [ ! -x "${FRAGPIPE_DIR}/bin/fragpipe" ]; then
    echo "ERROR: FragPipe not found or not executable: ${FRAGPIPE_DIR}/bin/fragpipe"
    exit 1
fi
echo "  [OK] FragPipe: ${FRAGPIPE_DIR}/bin/fragpipe"

# Check Java
java -version 2>&1 | head -1
echo ""

# Create output directory
mkdir -p "${WORKDIR}"
echo "  [OK] Output directory: ${WORKDIR}"

# Log file
LOGFILE="${WORKDIR}/${TIER_NAME}_fragpipe_$(date +%Y%m%d_%H%M%S).log"

echo ""
echo "=============================================="
echo "Starting FragPipe execution..."
echo "=============================================="
echo "  Tier: ${TIER_NAME}"
echo "  RAM: ${RAM} GB"
echo "  Threads: ${THREADS} (0 = auto)"
echo "  Log: ${LOGFILE}"
echo ""
echo "Pipeline: MSFragger -> MSBooster -> Percolator -> Philosopher -> TMT-Integrator"
echo ""
echo "Start time: $(date)"
echo ""

# Run FragPipe
"${FRAGPIPE_DIR}/bin/fragpipe" \
    --headless \
    --workflow "${WORKFLOW}" \
    --manifest "${MANIFEST}" \
    --workdir "${WORKDIR}" \
    --ram ${RAM} \
    --threads ${THREADS} \
    --config-tools-folder "${PROJECT_DIR}/tools/fragpipe/tools" \
    2>&1 | tee "${LOGFILE}"

# Check exit status
EXIT_STATUS=$?
echo ""
echo "=============================================="
if [ ${EXIT_STATUS} -eq 0 ]; then
    echo "FragPipe completed successfully!"
else
    echo "FragPipe FAILED with exit status: ${EXIT_STATUS}"
fi
echo "=============================================="
echo "End time: $(date)"
echo "Log file: ${LOGFILE}"
echo ""

exit ${EXIT_STATUS}
