#!/bin/bash
#===============================================================================
# Priority Protein Verification Script
# Project: PXD035699 - IQDMA Treatment of SeAx CTCL Cells
#
# PURPOSE: Verify detection of biologically important proteins
# These proteins were validated by Western Blot in the original publication
#
# PRIORITY PROTEINS:
# - STAT3  (P40763) - Signal transducer and activator of transcription 3
# - STAT5A (P42229) - Signal transducer and activator of transcription 5A
# - STAT5B (P51692) - Signal transducer and activator of transcription 5B (WB validated)
# - PAK1   (Q13153) - Serine/threonine-protein kinase PAK 1
# - PAK2   (Q13177) - Serine/threonine-protein kinase PAK 2
# - PAK4   (O96013) - Serine/threonine-protein kinase PAK 4
# - CDC42  (P60953) - Cell division control protein 42 homolog
# - RAC1   (P63000) - Ras-related C3 botulinum toxin substrate 1
#
# USAGE: ./verify_priority_proteins.sh <percolator_psms.tsv> [output_report.txt]
#
# Author: Generated for publication verification
# Date: 2025-12-01
#===============================================================================

set -euo pipefail

#-------------------------------------------------------------------------------
# Configuration
#-------------------------------------------------------------------------------
FDR_THRESHOLD=0.01

#-------------------------------------------------------------------------------
# Input validation
#-------------------------------------------------------------------------------
if [ $# -lt 1 ]; then
    echo "Usage: $0 <percolator_psms.tsv> [output_report.txt]"
    exit 1
fi

INPUT_FILE="$1"
OUTPUT_FILE="${2:-}"

if [ ! -f "$INPUT_FILE" ]; then
    echo "ERROR: Input file not found: $INPUT_FILE"
    exit 1
fi

#-------------------------------------------------------------------------------
# Main Analysis
#-------------------------------------------------------------------------------
echo "==============================================================================="
echo "Priority Protein Verification Report"
echo "==============================================================================="
echo ""
echo "Input file: $INPUT_FILE"
echo "Analysis date: $(date -Iseconds)"
echo "FDR threshold: ${FDR_THRESHOLD}"
echo ""

# Identify column positions
QVALUE_COL=$(head -1 "$INPUT_FILE" | tr '\t' '\n' | grep -n "q-value" | cut -d: -f1)
PEPTIDE_COL=$(head -1 "$INPUT_FILE" | tr '\t' '\n' | grep -n "^peptide$" | cut -d: -f1)
PROTEIN_COL=$(head -1 "$INPUT_FILE" | tr '\t' '\n' | grep -n "proteinIds" | cut -d: -f1)

# Extract all PSMs passing FDR threshold to temp file
TEMP_FILE=$(mktemp)
awk -F'\t' -v threshold="$FDR_THRESHOLD" -v col="$QVALUE_COL" \
    'NR>1 && $col <= threshold' "$INPUT_FILE" > "$TEMP_FILE"

TOTAL_PSMS=$(wc -l < "$TEMP_FILE")
echo "Total PSMs at 1% FDR: $TOTAL_PSMS"
echo ""

#-------------------------------------------------------------------------------
# Check each priority protein
#-------------------------------------------------------------------------------
echo "==============================================================================="
echo "PRIORITY PROTEIN DETECTION STATUS"
echo "==============================================================================="
echo ""
printf "%-10s | %-8s | %-10s | %-8s | %-8s | %s\n" "Protein" "UniProt" "Detected" "PSMs" "Peptides" "WB Validated"
echo "--------------------------------------------------------------------------------"

TOTAL_DETECTED=0

check_protein() {
    local PROTEIN="$1"
    local UNIPROT="$2"
    local WB_STATUS="$3"

    # Count PSMs for this protein (search in protein column)
    PSM_COUNT=$(cut -f"$PROTEIN_COL" "$TEMP_FILE" | grep -c "$UNIPROT" 2>/dev/null || echo "0")

    # Count unique peptides for this protein
    if [ "$PSM_COUNT" -gt 0 ]; then
        PEPTIDE_COUNT=$(grep "$UNIPROT" "$TEMP_FILE" | cut -f"$PEPTIDE_COL" | sort -u | wc -l)
        DETECTED="YES"
        ((TOTAL_DETECTED++)) || true
    else
        PEPTIDE_COUNT=0
        DETECTED="NO"
    fi

    printf "%-10s | %-8s | %-10s | %-8d | %-8d | %s\n" "$PROTEIN" "$UNIPROT" "$DETECTED" "$PSM_COUNT" "$PEPTIDE_COUNT" "$WB_STATUS"

    # Return peptides for detailed output
    if [ "$PSM_COUNT" -gt 0 ]; then
        echo "PEPTIDES:$PROTEIN:$(grep "$UNIPROT" "$TEMP_FILE" | cut -f"$PEPTIDE_COL" | sort -u | tr '\n' ',')" >> "${TEMP_FILE}.peptides"
    fi
}

# Check each protein
check_protein "STAT3" "P40763" "-"
check_protein "STAT5A" "P42229" "-"
check_protein "STAT5B" "P51692" "YES"
check_protein "PAK1" "Q13153" "-"
check_protein "PAK2" "Q13177" "-"
check_protein "PAK4" "O96013" "-"
check_protein "CDC42" "P60953" "-"
check_protein "RAC1" "P63000" "-"

echo "--------------------------------------------------------------------------------"
echo ""
echo "Summary: $TOTAL_DETECTED / 8 priority proteins detected"
echo ""

#-------------------------------------------------------------------------------
# Detailed peptide evidence for detected proteins
#-------------------------------------------------------------------------------
if [ -f "${TEMP_FILE}.peptides" ]; then
    echo "==============================================================================="
    echo "PEPTIDE EVIDENCE FOR DETECTED PROTEINS"
    echo "==============================================================================="
    echo ""

    while IFS= read -r line; do
        PROTEIN=$(echo "$line" | cut -d: -f2)
        PEPTIDES=$(echo "$line" | cut -d: -f3 | tr ',' '\n' | head -10)
        echo "--- $PROTEIN ---"
        echo "Unique peptides (first 10):"
        echo "$PEPTIDES"
        echo ""
    done < "${TEMP_FILE}.peptides"

    rm -f "${TEMP_FILE}.peptides"
fi

#-------------------------------------------------------------------------------
# Warnings for missing proteins
#-------------------------------------------------------------------------------
echo "==============================================================================="
echo "MISSING PROTEIN CHECK"
echo "==============================================================================="
echo ""

# Check for missing WB-validated proteins
for ITEM in "STAT5B:P51692"; do
    PROTEIN=$(echo "$ITEM" | cut -d: -f1)
    UNIPROT=$(echo "$ITEM" | cut -d: -f2)
    PSM_COUNT=$(cut -f"$PROTEIN_COL" "$TEMP_FILE" | grep -c "$UNIPROT" 2>/dev/null || echo "0")
    if [ "$PSM_COUNT" -eq 0 ]; then
        echo "CRITICAL WARNING: $PROTEIN ($UNIPROT) was validated by Western Blot but NOT detected!"
        echo "Action required: Check database, consider semi-specific search"
    else
        echo "OK: $PROTEIN ($UNIPROT) - Western Blot validated protein detected with $PSM_COUNT PSMs"
    fi
done

echo ""

#-------------------------------------------------------------------------------
# Cleanup
#-------------------------------------------------------------------------------
rm -f "$TEMP_FILE"

#-------------------------------------------------------------------------------
# Save report if requested
#-------------------------------------------------------------------------------
if [ -n "$OUTPUT_FILE" ]; then
    {
        echo "Priority Protein Verification Report"
        echo "====================================="
        echo ""
        echo "Input: $INPUT_FILE"
        echo "Date: $(date -Iseconds)"
        echo "FDR: ${FDR_THRESHOLD}"
        echo ""
        echo "Protein,UniProt,Detected,PSMs"
        for ITEM in "STAT3:P40763" "STAT5A:P42229" "STAT5B:P51692" "PAK1:Q13153" "PAK2:Q13177" "PAK4:O96013" "CDC42:P60953" "RAC1:P63000"; do
            PROTEIN=$(echo "$ITEM" | cut -d: -f1)
            UNIPROT=$(echo "$ITEM" | cut -d: -f2)
            PSM_COUNT=$(awk -F'\t' -v threshold="$FDR_THRESHOLD" -v qcol="$QVALUE_COL" -v pcol="$PROTEIN_COL" -v uniprot="$UNIPROT" \
                'NR>1 && $qcol <= threshold && $pcol ~ uniprot' "$INPUT_FILE" | wc -l)
            if [ "$PSM_COUNT" -gt 0 ]; then
                DETECTED="YES"
            else
                DETECTED="NO"
            fi
            echo "$PROTEIN,$UNIPROT,$DETECTED,$PSM_COUNT"
        done
    } > "$OUTPUT_FILE"
    echo "Report saved to: $OUTPUT_FILE"
fi

echo ""
echo "Verification complete."
