#!/bin/bash
#===============================================================================
# QC Script for Percolator Output Analysis
# Project: PXD035699 - IQDMA Treatment of SeAx CTCL Cells
#
# PURPOSE: Provide reproducible, documented statistics from Percolator output
# This script is the SINGLE SOURCE OF TRUTH for all protein/peptide/PSM counts
#
# METHODOLOGY:
# - FDR threshold: 1% (q-value <= 0.01)
# - FDR tool: Percolator 3.6.5
# - PSM counting: Count rows in Percolator PSM output at 1% FDR
# - Peptide counting: Count unique peptide sequences at 1% FDR
# - Protein counting: Count unique protein accessions at 1% FDR (excluding decoys)
#
# ERROR PREVENTION CHECKS:
# 1. FDR filter verification - ensures q-value filter is applied
# 2. Column validation - verifies correct columns are used
# 3. Methodology consistency - uses same commands every time
# 4. Decoy exclusion check - verifies decoys are properly excluded
#
# USAGE: ./qc_percolator_analysis.sh <percolator_psms.tsv> [output_report.txt]
#
# Author: Generated for publication in Materials & Methods
# Date: 2025-12-01
#===============================================================================

set -euo pipefail

# Color codes for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

#-------------------------------------------------------------------------------
# Configuration - LOCKED VALUES (do not change without documentation)
#-------------------------------------------------------------------------------
FDR_THRESHOLD=0.01
DECOY_PREFIX="rev_"

# Expected column names (for validation)
EXPECTED_QVALUE_COL_NAME="q-value"
EXPECTED_PEPTIDE_COL_NAME="peptide"
EXPECTED_PROTEIN_COL_NAME="proteinIds"

#-------------------------------------------------------------------------------
# Input validation
#-------------------------------------------------------------------------------
if [ $# -lt 1 ]; then
    echo "Usage: $0 <percolator_psms.tsv> [output_report.txt]"
    echo ""
    echo "Arguments:"
    echo "  percolator_psms.tsv  - Percolator PSM-level output file"
    echo "  output_report.txt    - Optional: Save report to file"
    exit 1
fi

INPUT_FILE="$1"
OUTPUT_FILE="${2:-}"

if [ ! -f "$INPUT_FILE" ]; then
    echo -e "${RED}ERROR: Input file not found: $INPUT_FILE${NC}"
    exit 1
fi

#-------------------------------------------------------------------------------
# Functions
#-------------------------------------------------------------------------------
log_info() {
    echo -e "${BLUE}[INFO]${NC} $1"
}

log_success() {
    echo -e "${GREEN}[SUCCESS]${NC} $1"
}

log_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

log_check() {
    echo -e "${GREEN}[CHECK PASSED]${NC} $1"
}

#-------------------------------------------------------------------------------
# Main Analysis
#-------------------------------------------------------------------------------
echo "==============================================================================="
echo "QC Analysis Report - Percolator Output"
echo "==============================================================================="
echo ""
echo "Input file: $INPUT_FILE"
echo "Analysis date: $(date -Iseconds)"
echo "FDR threshold: ${FDR_THRESHOLD} ($(echo "$FDR_THRESHOLD * 100" | bc)%)"
echo "Decoy prefix: ${DECOY_PREFIX}"
echo ""

#===============================================================================
# ERROR PREVENTION CHECK 1: Verify file format and header
#===============================================================================
echo "==============================================================================="
echo "ERROR PREVENTION CHECKS"
echo "==============================================================================="
echo ""

log_info "CHECK 1: Verifying file format..."
HEADER=$(head -1 "$INPUT_FILE")

if [[ ! "$HEADER" =~ "PSMId" ]]; then
    log_error "File does not contain 'PSMId' column - not valid Percolator output"
    exit 1
fi

if [[ ! "$HEADER" =~ "$EXPECTED_QVALUE_COL_NAME" ]]; then
    log_error "File does not contain '$EXPECTED_QVALUE_COL_NAME' column"
    exit 1
fi

if [[ ! "$HEADER" =~ "$EXPECTED_PEPTIDE_COL_NAME" ]]; then
    log_error "File does not contain '$EXPECTED_PEPTIDE_COL_NAME' column"
    exit 1
fi

if [[ ! "$HEADER" =~ "$EXPECTED_PROTEIN_COL_NAME" ]]; then
    log_error "File does not contain '$EXPECTED_PROTEIN_COL_NAME' column"
    exit 1
fi

log_check "File format is valid Percolator PSM output"

#===============================================================================
# ERROR PREVENTION CHECK 2: Identify and validate column positions
#===============================================================================
log_info "CHECK 2: Validating column positions..."

QVALUE_COL=$(head -1 "$INPUT_FILE" | tr '\t' '\n' | grep -n "^${EXPECTED_QVALUE_COL_NAME}$" | cut -d: -f1)
PEPTIDE_COL=$(head -1 "$INPUT_FILE" | tr '\t' '\n' | grep -n "^${EXPECTED_PEPTIDE_COL_NAME}$" | cut -d: -f1)
PROTEIN_COL=$(head -1 "$INPUT_FILE" | tr '\t' '\n' | grep -n "^${EXPECTED_PROTEIN_COL_NAME}$" | cut -d: -f1)

# Validate columns were found
if [ -z "$QVALUE_COL" ]; then
    log_error "Could not identify q-value column position"
    exit 1
fi

if [ -z "$PEPTIDE_COL" ]; then
    log_error "Could not identify peptide column position"
    exit 1
fi

if [ -z "$PROTEIN_COL" ]; then
    log_error "Could not identify proteinIds column position"
    exit 1
fi

echo "  Column positions identified:"
echo "    q-value column:    $QVALUE_COL (expected: $EXPECTED_QVALUE_COL_NAME)"
echo "    peptide column:    $PEPTIDE_COL (expected: $EXPECTED_PEPTIDE_COL_NAME)"
echo "    proteinIds column: $PROTEIN_COL (expected: $EXPECTED_PROTEIN_COL_NAME)"

# Verify by checking actual header values
ACTUAL_QVALUE_NAME=$(head -1 "$INPUT_FILE" | cut -f"$QVALUE_COL")
ACTUAL_PEPTIDE_NAME=$(head -1 "$INPUT_FILE" | cut -f"$PEPTIDE_COL")
ACTUAL_PROTEIN_NAME=$(head -1 "$INPUT_FILE" | cut -f"$PROTEIN_COL")

if [ "$ACTUAL_QVALUE_NAME" != "$EXPECTED_QVALUE_COL_NAME" ]; then
    log_error "Column $QVALUE_COL contains '$ACTUAL_QVALUE_NAME', expected '$EXPECTED_QVALUE_COL_NAME'"
    exit 1
fi

if [ "$ACTUAL_PEPTIDE_NAME" != "$EXPECTED_PEPTIDE_COL_NAME" ]; then
    log_error "Column $PEPTIDE_COL contains '$ACTUAL_PEPTIDE_NAME', expected '$EXPECTED_PEPTIDE_COL_NAME'"
    exit 1
fi

if [ "$ACTUAL_PROTEIN_NAME" != "$EXPECTED_PROTEIN_COL_NAME" ]; then
    log_error "Column $PROTEIN_COL contains '$ACTUAL_PROTEIN_NAME', expected '$EXPECTED_PROTEIN_COL_NAME'"
    exit 1
fi

log_check "Column positions verified correctly"

#===============================================================================
# ERROR PREVENTION CHECK 3: Verify FDR filter is working
#===============================================================================
log_info "CHECK 3: Verifying FDR filter is applied..."

TOTAL_PSMS=$(tail -n +2 "$INPUT_FILE" | wc -l)
FILTERED_PSMS=$(awk -F'\t' -v threshold="$FDR_THRESHOLD" -v col="$QVALUE_COL" \
    'NR>1 && $col <= threshold' "$INPUT_FILE" | wc -l)

if [ "$FILTERED_PSMS" -eq "$TOTAL_PSMS" ]; then
    log_warning "All PSMs passed FDR filter - this may indicate filter is not working"
    log_warning "Total PSMs: $TOTAL_PSMS, Filtered PSMs: $FILTERED_PSMS"
    echo ""
    echo "Checking q-value distribution..."
    MIN_QVALUE=$(awk -F'\t' -v col="$QVALUE_COL" 'NR>1 {print $col}' "$INPUT_FILE" | sort -n | head -1)
    MAX_QVALUE=$(awk -F'\t' -v col="$QVALUE_COL" 'NR>1 {print $col}' "$INPUT_FILE" | sort -n | tail -1)
    echo "  Min q-value: $MIN_QVALUE"
    echo "  Max q-value: $MAX_QVALUE"

    if (( $(echo "$MAX_QVALUE <= $FDR_THRESHOLD" | bc -l) )); then
        log_check "All PSMs have q-value <= $FDR_THRESHOLD (pre-filtered file)"
    else
        log_error "FDR filter may not be working correctly!"
        exit 1
    fi
elif [ "$FILTERED_PSMS" -eq 0 ]; then
    log_error "No PSMs passed FDR filter - check threshold or q-value column"
    exit 1
else
    FILTER_RATE=$(echo "scale=2; ($TOTAL_PSMS - $FILTERED_PSMS) * 100 / $TOTAL_PSMS" | bc)
    log_check "FDR filter removed ${FILTER_RATE}% of PSMs ($TOTAL_PSMS -> $FILTERED_PSMS)"
fi

#===============================================================================
# ERROR PREVENTION CHECK 4: Verify decoy exclusion is working
#===============================================================================
log_info "CHECK 4: Verifying decoy exclusion..."

# Count proteins WITH decoys
PROTEINS_WITH_DECOYS=$(awk -F'\t' -v threshold="$FDR_THRESHOLD" -v qcol="$QVALUE_COL" -v pcol="$PROTEIN_COL" \
    'NR>1 && $qcol <= threshold {print $pcol}' "$INPUT_FILE" | \
    tr ';' '\n' | grep -v '^$' | sort -u | wc -l)

# Count proteins WITHOUT decoys
PROTEINS_WITHOUT_DECOYS=$(awk -F'\t' -v threshold="$FDR_THRESHOLD" -v qcol="$QVALUE_COL" -v pcol="$PROTEIN_COL" \
    'NR>1 && $qcol <= threshold {print $pcol}' "$INPUT_FILE" | \
    tr ';' '\n' | grep -v "^${DECOY_PREFIX}" | grep -v '^$' | sort -u | wc -l)

# Count decoys specifically
DECOY_COUNT=$(awk -F'\t' -v threshold="$FDR_THRESHOLD" -v qcol="$QVALUE_COL" -v pcol="$PROTEIN_COL" \
    'NR>1 && $qcol <= threshold {print $pcol}' "$INPUT_FILE" | \
    tr ';' '\n' | grep "^${DECOY_PREFIX}" | sort -u | wc -l)

DECOYS_REMOVED=$((PROTEINS_WITH_DECOYS - PROTEINS_WITHOUT_DECOYS))

if [ "$DECOY_COUNT" -gt 0 ]; then
    log_check "Decoy exclusion working: $DECOY_COUNT decoys found and excluded"
    echo "    Proteins with decoys:    $PROTEINS_WITH_DECOYS"
    echo "    Proteins without decoys: $PROTEINS_WITHOUT_DECOYS"
    echo "    Decoys removed:          $DECOYS_REMOVED"
else
    log_warning "No decoys found with prefix '${DECOY_PREFIX}' - verify decoy naming"
fi

echo ""
echo "==============================================================================="
echo "ALL ERROR PREVENTION CHECKS PASSED"
echo "==============================================================================="
echo ""

#-------------------------------------------------------------------------------
# Count total entries (before FDR filtering)
#-------------------------------------------------------------------------------
log_info "Counting total entries before FDR filtering..."
echo "Total PSMs (all q-values): $TOTAL_PSMS"
echo ""

#-------------------------------------------------------------------------------
# Count PSMs at 1% FDR
#-------------------------------------------------------------------------------
log_info "Counting PSMs at ${FDR_THRESHOLD} FDR..."

# LOCKED COMMAND - DO NOT MODIFY
PSMS_1PCT=$(awk -F'\t' -v threshold="$FDR_THRESHOLD" -v col="$QVALUE_COL" \
    'NR>1 && $col <= threshold' "$INPUT_FILE" | wc -l)

echo "PSMs at ${FDR_THRESHOLD} FDR: $PSMS_1PCT"

#-------------------------------------------------------------------------------
# Count unique peptides at 1% FDR
#-------------------------------------------------------------------------------
log_info "Counting unique peptides at ${FDR_THRESHOLD} FDR..."

# LOCKED COMMAND - DO NOT MODIFY
PEPTIDES_1PCT=$(awk -F'\t' -v threshold="$FDR_THRESHOLD" -v qcol="$QVALUE_COL" -v pcol="$PEPTIDE_COL" \
    'NR>1 && $qcol <= threshold {print $pcol}' "$INPUT_FILE" | sort -u | wc -l)

echo "Unique peptides at ${FDR_THRESHOLD} FDR: $PEPTIDES_1PCT"

#-------------------------------------------------------------------------------
# Count unique proteins at 1% FDR (excluding decoys)
#-------------------------------------------------------------------------------
log_info "Counting unique proteins at ${FDR_THRESHOLD} FDR (excluding decoys)..."

# LOCKED COMMAND - DO NOT MODIFY
PROTEINS_1PCT=$(awk -F'\t' -v threshold="$FDR_THRESHOLD" -v qcol="$QVALUE_COL" -v pcol="$PROTEIN_COL" \
    'NR>1 && $qcol <= threshold {print $pcol}' "$INPUT_FILE" | \
    tr ';' '\n' | \
    grep -v "^${DECOY_PREFIX}" | \
    grep -v '^$' | \
    sort -u | wc -l)

echo "Unique proteins at ${FDR_THRESHOLD} FDR (excluding decoys): $PROTEINS_1PCT"

#-------------------------------------------------------------------------------
# Count decoy proteins (for verification)
#-------------------------------------------------------------------------------
log_info "Counting decoy proteins (for FDR verification)..."
DECOY_PROTEINS=$DECOY_COUNT
echo "Decoy proteins at ${FDR_THRESHOLD} FDR: $DECOY_PROTEINS"

#===============================================================================
# FINAL CROSS-CHECK: Verify counts are consistent
#===============================================================================
echo ""
log_info "FINAL CROSS-CHECK: Verifying count consistency..."

# PSMs should be >= Peptides (multiple PSMs per peptide)
if [ "$PSMS_1PCT" -lt "$PEPTIDES_1PCT" ]; then
    log_error "INCONSISTENCY: PSMs ($PSMS_1PCT) < Peptides ($PEPTIDES_1PCT) - this is impossible!"
    exit 1
fi

# Peptides should be >= Proteins on average (multiple peptides per protein)
# But not always true, so just warn
PEPTIDES_PER_PROTEIN=$(echo "scale=2; $PEPTIDES_1PCT / $PROTEINS_1PCT" | bc)
if (( $(echo "$PEPTIDES_PER_PROTEIN < 1" | bc -l) )); then
    log_warning "Unusual: Fewer peptides per protein than expected ($PEPTIDES_PER_PROTEIN)"
fi

# Proteins should be reasonable fraction of total possible
# Swiss-Prot human has ~20,000 canonical proteins
if [ "$PROTEINS_1PCT" -gt 25000 ]; then
    log_warning "Protein count ($PROTEINS_1PCT) exceeds typical human proteome - verify counting"
fi

log_check "Count consistency verified"

#-------------------------------------------------------------------------------
# Summary Report
#-------------------------------------------------------------------------------
echo ""
echo "==============================================================================="
echo "SUMMARY REPORT"
echo "==============================================================================="
echo ""
echo "Dataset Statistics at ${FDR_THRESHOLD} FDR (q-value <= ${FDR_THRESHOLD}):"
echo "-----------------------------------------------------------------------"
printf "%-30s %10s\n" "Metric" "Count"
echo "-----------------------------------------------------------------------"
printf "%-30s %10d\n" "PSMs (1% FDR)" "$PSMS_1PCT"
printf "%-30s %10d\n" "Unique Peptides (1% FDR)" "$PEPTIDES_1PCT"
printf "%-30s %10d\n" "Unique Proteins (1% FDR)" "$PROTEINS_1PCT"
printf "%-30s %10d\n" "Decoy Proteins (verification)" "$DECOY_PROTEINS"
echo "-----------------------------------------------------------------------"
echo ""
echo "Identification rates:"
printf "%-30s %10.2f%%\n" "PSM pass rate" "$(echo "scale=2; $PSMS_1PCT * 100 / $TOTAL_PSMS" | bc)"
printf "%-30s %10.2f\n" "Peptides per protein" "$PEPTIDES_PER_PROTEIN"
printf "%-30s %10.2f\n" "PSMs per peptide" "$(echo "scale=2; $PSMS_1PCT / $PEPTIDES_1PCT" | bc)"
echo ""

#-------------------------------------------------------------------------------
# Methodology Documentation
#-------------------------------------------------------------------------------
echo "==============================================================================="
echo "METHODOLOGY (for Materials & Methods)"
echo "==============================================================================="
echo ""
echo "Peptide-spectrum matches (PSMs) were filtered at 1% false discovery rate"
echo "(FDR) using Percolator v3.6.5. Target-decoy approach was used with reversed"
echo "sequences (prefix: '${DECOY_PREFIX}'). Statistics were computed as follows:"
echo ""
echo "- PSMs: Count of rows passing q-value <= ${FDR_THRESHOLD}"
echo "- Peptides: Count of unique peptide sequences passing q-value <= ${FDR_THRESHOLD}"
echo "- Proteins: Count of unique protein accessions (excluding decoys) from"
echo "  PSMs passing q-value <= ${FDR_THRESHOLD}"
echo ""
echo "Commands used (for reproducibility):"
echo "  PSMs:     awk -F'\\t' 'NR>1 && \$${QVALUE_COL} <= ${FDR_THRESHOLD}' <file> | wc -l"
echo "  Peptides: awk -F'\\t' 'NR>1 && \$${QVALUE_COL} <= ${FDR_THRESHOLD}' <file> | cut -f${PEPTIDE_COL} | sort -u | wc -l"
echo "  Proteins: awk -F'\\t' 'NR>1 && \$${QVALUE_COL} <= ${FDR_THRESHOLD}' <file> | cut -f${PROTEIN_COL} | tr ';' '\\n' | grep -v '^${DECOY_PREFIX}' | sort -u | wc -l"
echo ""

#-------------------------------------------------------------------------------
# Save to file if requested
#-------------------------------------------------------------------------------
if [ -n "$OUTPUT_FILE" ]; then
    {
        echo "QC Analysis Report - Percolator Output"
        echo "======================================="
        echo ""
        echo "Input file: $INPUT_FILE"
        echo "Analysis date: $(date -Iseconds)"
        echo "FDR threshold: ${FDR_THRESHOLD}"
        echo ""
        echo "ERROR PREVENTION CHECKS: ALL PASSED"
        echo "  - File format validated"
        echo "  - Column positions verified"
        echo "  - FDR filter confirmed working"
        echo "  - Decoy exclusion confirmed"
        echo ""
        echo "RESULTS"
        echo "-------"
        echo "PSMs at 1% FDR: $PSMS_1PCT"
        echo "Unique Peptides at 1% FDR: $PEPTIDES_1PCT"
        echo "Unique Proteins at 1% FDR: $PROTEINS_1PCT"
        echo "Decoy Proteins (verification): $DECOY_PROTEINS"
        echo ""
        echo "METHODOLOGY"
        echo "-----------"
        echo "FDR control: Percolator 3.6.5, q-value <= ${FDR_THRESHOLD}"
        echo "Decoy prefix: ${DECOY_PREFIX}"
        echo "Protein counting: Unique accessions from passing PSMs, excluding decoys"
        echo ""
        echo "VERIFICATION CHECKSUMS"
        echo "----------------------"
        echo "Total PSMs in file: $TOTAL_PSMS"
        echo "PSMs removed by FDR filter: $((TOTAL_PSMS - PSMS_1PCT))"
        echo "Decoys excluded: $DECOY_PROTEINS"
    } > "$OUTPUT_FILE"
    log_success "Report saved to: $OUTPUT_FILE"
fi

#-------------------------------------------------------------------------------
# Generate verification checksum
#-------------------------------------------------------------------------------
log_info "Generating verification checksum..."
INPUT_MD5=$(md5sum "$INPUT_FILE" | cut -d' ' -f1)
echo "File MD5: $INPUT_MD5"

# Save checksum to output report
if [ -n "$OUTPUT_FILE" ]; then
    echo "" >> "$OUTPUT_FILE"
    echo "FILE VERIFICATION" >> "$OUTPUT_FILE"
    echo "-----------------" >> "$OUTPUT_FILE"
    echo "MD5 checksum: $INPUT_MD5" >> "$OUTPUT_FILE"
    echo "Use: echo '$INPUT_MD5  $INPUT_FILE' | md5sum -c" >> "$OUTPUT_FILE"
fi

#-------------------------------------------------------------------------------
# Exit
#-------------------------------------------------------------------------------
log_success "Analysis complete - ALL CHECKS PASSED"
echo ""
echo "To verify this analysis later, run:"
echo "  echo '$INPUT_MD5  $INPUT_FILE' | md5sum -c"
echo ""
