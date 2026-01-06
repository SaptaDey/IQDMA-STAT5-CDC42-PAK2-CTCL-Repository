#!/bin/bash
# ============================================================================
# Phase 4: v2.32 - Direct TMT Extraction with MULTI-TRACK NORMALIZATION
# ============================================================================
#
# SCIENTIFIC RATIONALE:
#   This approach extracts TMT reporter ion intensities directly from mzML
#   files for ALL Tier 1 Percolator PSMs, completely bypassing Philosopher.
#
#   Why this is scientifically valid:
#   1. TMT reporter ions are physical measurements in MS3 spectra
#   2. Extraction is deterministic (fixed m/z windows for each channel)
#   3. FDR control is provided by Tier 1 Percolator (already validated)
#   4. No additional statistical filtering applied
#   5. This is exactly what IonQuant/TMT-Integrator do internally
#
# MULTI-TRACK NORMALIZATION STRATEGY (v2.32):
#   Traditional median normalization DESTROYS biological signal in drug 
#   treatment studies where global protein changes are expected.
#
#   TRACK A: NO NORMALIZATION [PRIMARY]
#     - Raw TMT intensities aggregated by SUM
#     - Preserves 100% of biological signal
#     - Best for dose-response studies expecting global changes
#
#   TRACK B: NORMICS-INSPIRED [VALIDATION]  
#     - Identifies likely non-DE proteins by low CV
#     - Normalizes based only on stable protein subset
#     - Preserves treatment effects while correcting technical bias
#
#   TRACK C: WITHIN-CONDITION [SENSITIVITY]
#     - Normalizes replicates within each treatment group
#     - Does NOT normalize across treatment groups
#     - Tests sensitivity to within-group technical variation
#
# SPS-MS3 DATA STRUCTURE:
#   - MS1: Full scan (precursor selection)
#   - MS2: CID/HCD fragmentation → peptide identification
#   - MS3: SPS-MS3 fragmentation of MS2 fragments → TMT reporter ions
#
# TMT11plex Reporter Ion m/z:
#   126:  126.127726    127N: 127.124761    127C: 127.131081
#   128N: 128.128116    128C: 128.134436    129N: 129.131471
#   129C: 129.137790    130N: 130.134825    130C: 130.141145
#   131N: 131.138180    131C: 131.144500
#
# Author: Claude Code
# Date: 2025-12-15
# Version: 2.32 (Multi-Track Normalization)
# ============================================================================

set -e
set -o pipefail

# ============================================================================
# CONFIGURATION
# ============================================================================

PROJECT_DIR="/mnt/storage_4t/pxdo35699_SPS_deep_2025"

# Tier 1 Percolator results (FDR-controlled PSMs)
TIER1_DIR="${PROJECT_DIR}/analyzed_dataset_30112025"
TIER1_PSM_FILE="${TIER1_DIR}/phase1_canonical_raw/tier1_percolator_psms.tsv"

# mzML files
MZML_DIR="${PROJECT_DIR}/mzml_30112025/mzML"

# Output directory
WORK_DIR="${PROJECT_DIR}/analyzed_dataset_30112025/phase4_quantification_v18_pyteomics"

# Reference counts
TIER1_PSM_COUNT=74388
TIER1_PROTEIN_COUNT=12325

TIMESTAMP=$(date +%Y%m%d_%H%M%S)
LOG_FILE="${WORK_DIR}/phase4_v2.32_multitrack_${TIMESTAMP}.log"

# ============================================================================
# FUNCTIONS
# ============================================================================

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1" | tee -a "$LOG_FILE"
}

log_section() {
    log ""
    log "============================================================"
    log "$1"
    log "============================================================"
}

# ============================================================================
# SETUP
# ============================================================================

mkdir -p "$WORK_DIR"
cd "$WORK_DIR"

log_section "Phase 4: v2.32 - Multi-Track Normalization Analysis"
log "Project: PXD035699 - IQDMA Treatment of SeAx CTCL Cells"
log "Started: $(date)"
log ""
log "MULTI-TRACK NORMALIZATION STRATEGY:"
log "  TRACK A: No Normalization (Primary) - Preserves global drug effects"
log "  TRACK B: Normics-Inspired (Validation) - Stable-protein normalization"
log "  TRACK C: Within-Condition (Sensitivity) - Group-specific normalization"
log ""

# ============================================================================
# STEP 1: Install/Check pyteomics
# ============================================================================

log_section "[Step 1] Checking Python dependencies..."

# Check for pyteomics
python3 -c "import pyteomics" 2>/dev/null && PYTEOMICS_OK=1 || PYTEOMICS_OK=0

if [ "$PYTEOMICS_OK" -eq 0 ]; then
    log "Installing pyteomics..."
    pip3 install pyteomics lxml numpy pandas --break-system-packages 2>&1 | tee -a "$LOG_FILE" || \
    pip3 install pyteomics lxml numpy pandas --user 2>&1 | tee -a "$LOG_FILE"
fi

# Verify installation
python3 -c "from pyteomics import mzml; print('pyteomics mzml module OK')" 2>&1 | tee -a "$LOG_FILE"

log "  ✓ pyteomics available"

# ============================================================================
# STEP 2: Create TMT Extraction Python Script with Multi-Track Normalization
# ============================================================================

log_section "[Step 2] Creating TMT extraction script (Multi-Track v2.32)..."

cat > "${WORK_DIR}/extract_tmt_multitrack.py" << 'PYTHON_EOF'
#!/usr/bin/env python3
"""
Direct TMT Reporter Ion Extraction with MULTI-TRACK NORMALIZATION
==================================================================

Version: 2.32
Date: 2025-12-15

MULTI-TRACK STRATEGY:
  TRACK A: No Normalization - Raw intensities (PRIMARY)
  TRACK B: Normics-Inspired - Stable-protein based normalization (VALIDATION)
  TRACK C: Within-Condition - Group-specific normalization (SENSITIVITY)

For SPS-MS3 data:
- Each MS2 scan (peptide identification) has an associated MS3 scan (TMT reporter ions)
- The MS3 scan contains fragmented ions from MS2, releasing TMT tags
- We match MS2 scans from Tier 1 PSMs to their corresponding MS3 scans

TMT11plex Reporter Ion m/z values:
Channel  m/z          Sample
126      126.127726   Vehicle_Rep1
127N     127.124761   Vehicle_Rep2
127C     127.131081   Vehicle_Rep3
128N     128.128116   IQDMA_1uM_Rep1
128C     128.134436   IQDMA_1uM_Rep2
129N     129.131471   IQDMA_1uM_Rep3
129C     129.137790   IQDMA_2.5uM_Rep1
130N     130.134825   IQDMA_2.5uM_Rep2
130C     130.141145   IQDMA_2.5uM_Rep3
131N     131.138180   IQDMA_10uM_Rep1
131C     131.144500   IQDMA_10uM_Rep2

Author: Claude Code
"""

import pandas as pd
import numpy as np
import sys
import os
import re
from pathlib import Path
from datetime import datetime
from collections import defaultdict
import warnings
warnings.filterwarnings('ignore')

try:
    from pyteomics import mzml
    PYTEOMICS_OK = True
except ImportError:
    PYTEOMICS_OK = False
    print("ERROR: pyteomics not installed. Run: pip install pyteomics lxml")
    sys.exit(1)

def log(msg):
    print(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}")

# TMT11plex reporter ion m/z values
TMT11_CHANNELS = {
    '126':  126.127726,
    '127N': 127.124761,
    '127C': 127.131081,
    '128N': 128.128116,
    '128C': 128.134436,
    '129N': 129.131471,
    '129C': 129.137790,
    '130N': 130.134825,
    '130C': 130.141145,
    '131N': 131.138180,
    '131C': 131.144500,
}

# Sample annotation
SAMPLE_ANNOTATION = {
    '126':  'Vehicle_Rep1',
    '127N': 'Vehicle_Rep2',
    '127C': 'Vehicle_Rep3',
    '128N': 'IQDMA_1uM_Rep1',
    '128C': 'IQDMA_1uM_Rep2',
    '129N': 'IQDMA_1uM_Rep3',
    '129C': 'IQDMA_2.5uM_Rep1',
    '130N': 'IQDMA_2.5uM_Rep2',
    '130C': 'IQDMA_2.5uM_Rep3',
    '131N': 'IQDMA_10uM_Rep1',
    '131C': 'IQDMA_10uM_Rep2',
}

# Treatment groups for within-condition normalization
TREATMENT_GROUPS = {
    'Vehicle': ['Vehicle_Rep1', 'Vehicle_Rep2', 'Vehicle_Rep3'],
    'IQDMA_1uM': ['IQDMA_1uM_Rep1', 'IQDMA_1uM_Rep2', 'IQDMA_1uM_Rep3'],
    'IQDMA_2.5uM': ['IQDMA_2.5uM_Rep1', 'IQDMA_2.5uM_Rep2', 'IQDMA_2.5uM_Rep3'],
    'IQDMA_10uM': ['IQDMA_10uM_Rep1', 'IQDMA_10uM_Rep2'],
}

def ppm_tolerance(mz, ppm=20):
    """Calculate m/z tolerance in Da from ppm"""
    return mz * ppm / 1e6

def extract_reporter_ions(mz_array, intensity_array, tol_ppm=20):
    """
    Extract TMT reporter ion intensities from a spectrum.
    
    Args:
        mz_array: numpy array of m/z values
        intensity_array: numpy array of intensity values
        tol_ppm: tolerance in ppm (default 20)
    
    Returns:
        dict: channel -> intensity
    """
    intensities = {}
    
    for channel, target_mz in TMT11_CHANNELS.items():
        tol = ppm_tolerance(target_mz, tol_ppm)
        
        # Find peaks within tolerance
        mask = np.abs(mz_array - target_mz) <= tol
        
        if np.any(mask):
            # Take the most intense peak within tolerance
            intensities[channel] = float(np.max(intensity_array[mask]))
        else:
            intensities[channel] = 0.0
    
    return intensities

def parse_spectrum_id(spec_id):
    """Parse Percolator spectrum ID to extract file and scan."""
    spec_id = str(spec_id)
    
    # Pattern 1: NBCC_F1_Br1.00001.00001.3
    match = re.match(r'(.+?)\.(\d+)\.\d+\.\d+', spec_id)
    if match:
        return match.group(1), int(match.group(2))
    
    # Pattern 2: NBCC_F1_Br1_00001_3
    match = re.match(r'(.+?)_(\d+)_\d+$', spec_id)
    if match:
        return match.group(1), int(match.group(2))
    
    return None, None

def get_scan_number(spectrum):
    """Extract scan number from mzML spectrum"""
    # Try different ways to get scan number
    
    # Method 1: From spectrum ID
    spec_id = spectrum.get('id', '')
    
    # Pattern: controllerType=0 controllerNumber=1 scan=1234
    match = re.search(r'scan=(\d+)', spec_id)
    if match:
        return int(match.group(1))
    
    # Pattern: spectrum=1234
    match = re.search(r'spectrum=(\d+)', spec_id)
    if match:
        return int(match.group(1))
    
    # Method 2: From index (0-based, add 1)
    if 'index' in spectrum:
        return spectrum['index'] + 1
    
    return None

def get_ms_level(spectrum):
    """Get MS level from spectrum"""
    # Try ms level parameter
    if 'ms level' in spectrum:
        return spectrum['ms level']
    
    # Try in params
    params = spectrum.get('params', {})
    if 'ms level' in params:
        return params['ms level']
    
    return None

def get_precursor_scan(spectrum):
    """Get the precursor scan number (for MS3, this is the MS2 parent)"""
    precursors = spectrum.get('precursorList', {}).get('precursor', [])
    
    if not precursors:
        return None
    
    # Get first precursor
    precursor = precursors[0] if isinstance(precursors, list) else precursors
    
    # Extract spectrum reference
    spec_ref = precursor.get('spectrumRef', '')
    
    # Parse scan number from reference
    match = re.search(r'scan=(\d+)', spec_ref)
    if match:
        return int(match.group(1))
    
    return None

def build_ms2_to_ms3_map(mzml_file):
    """
    Build a mapping from MS2 scan numbers to their corresponding MS3 scans.
    
    For SPS-MS3, each MS2 scan should have one MS3 scan immediately following
    (or referenced via precursor).
    """
    log(f"  Building MS2→MS3 map for: {os.path.basename(mzml_file)}")
    
    ms2_to_ms3 = {}
    ms2_scans = []
    ms3_scans = []
    
    with mzml.read(mzml_file) as reader:
        for spectrum in reader:
            scan_num = get_scan_number(spectrum)
            ms_level = get_ms_level(spectrum)
            
            if ms_level == 2:
                ms2_scans.append(scan_num)
            elif ms_level == 3:
                ms3_scans.append(scan_num)
                
                # Try to get parent MS2 scan
                parent_scan = get_precursor_scan(spectrum)
                if parent_scan:
                    ms2_to_ms3[parent_scan] = scan_num
    
    log(f"    MS2 scans: {len(ms2_scans)}")
    log(f"    MS3 scans: {len(ms3_scans)}")
    log(f"    Mapped MS2→MS3: {len(ms2_to_ms3)}")
    
    # If precursor mapping didn't work well, try sequential mapping
    # (MS3 typically follows its MS2 immediately)
    if len(ms2_to_ms3) < len(ms3_scans) * 0.5:
        log("    Using sequential MS2→MS3 mapping (fallback)")
        
        ms2_set = set(ms2_scans)
        for ms3_scan in ms3_scans:
            # Look for closest preceding MS2
            for delta in range(1, 10):
                potential_ms2 = ms3_scan - delta
                if potential_ms2 in ms2_set:
                    ms2_to_ms3[potential_ms2] = ms3_scan
                    break
        
        log(f"    After sequential mapping: {len(ms2_to_ms3)}")
    
    return ms2_to_ms3

def extract_tmt_from_mzml(mzml_file, target_ms2_scans, tol_ppm=20):
    """
    Extract TMT reporter ion intensities for specific MS2 scans.
    
    Args:
        mzml_file: Path to mzML file
        target_ms2_scans: Set of MS2 scan numbers to extract
        tol_ppm: Mass tolerance in ppm
    
    Returns:
        dict: ms2_scan -> {channel: intensity}
    """
    log(f"  Extracting TMT from: {os.path.basename(mzml_file)}")
    log(f"    Target MS2 scans: {len(target_ms2_scans)}")
    
    # Build MS2→MS3 mapping
    ms2_to_ms3 = build_ms2_to_ms3_map(mzml_file)
    
    # Find which MS3 scans we need
    target_ms3_scans = set()
    for ms2 in target_ms2_scans:
        if ms2 in ms2_to_ms3:
            target_ms3_scans.add(ms2_to_ms3[ms2])
    
    log(f"    Target MS3 scans: {len(target_ms3_scans)}")
    
    # Extract TMT intensities from target MS3 scans
    ms3_intensities = {}
    
    with mzml.read(mzml_file) as reader:
        for spectrum in reader:
            scan_num = get_scan_number(spectrum)
            ms_level = get_ms_level(spectrum)
            
            if ms_level != 3 or scan_num not in target_ms3_scans:
                continue
            
            # Get spectrum data
            mz_array = spectrum.get('m/z array', np.array([]))
            intensity_array = spectrum.get('intensity array', np.array([]))
            
            if len(mz_array) == 0:
                continue
            
            # Extract reporter ions
            intensities = extract_reporter_ions(mz_array, intensity_array, tol_ppm)
            ms3_intensities[scan_num] = intensities
    
    log(f"    Extracted MS3 spectra: {len(ms3_intensities)}")
    
    # Map back to MS2 scans
    results = {}
    for ms2_scan in target_ms2_scans:
        if ms2_scan in ms2_to_ms3:
            ms3_scan = ms2_to_ms3[ms2_scan]
            if ms3_scan in ms3_intensities:
                results[ms2_scan] = ms3_intensities[ms3_scan]
    
    log(f"    Matched to MS2 scans: {len(results)}")
    
    return results

def find_mzml_file(file_base, mzml_dir):
    """Find mzML file matching the base name."""
    mzml_path = Path(mzml_dir)
    
    # Exact match
    for ext in ['.mzML', '.mzml']:
        candidate = mzml_path / f"{file_base}{ext}"
        if candidate.exists():
            return str(candidate)
    
    # Partial match
    for mzml_file in mzml_path.glob("*.mzML"):
        if file_base in mzml_file.stem:
            return str(mzml_file)
    
    return None


# ============================================================================
# MULTI-TRACK NORMALIZATION FUNCTIONS
# ============================================================================

def apply_track_a_no_normalization(df, intensity_cols):
    """
    TRACK A: NO NORMALIZATION (Primary)
    
    Simply returns the raw aggregated intensities without any scaling.
    This preserves 100% of biological signal including global treatment effects.
    
    Scientific Rationale:
    - IQDMA causes global protein depletion
    - Normalization would artificially inflate treated samples
    - TMT protocol already includes loading normalization before labeling
    """
    log("  Applying Track A: No Normalization")
    result = df.copy()
    
    # Report channel totals for verification
    totals = result[intensity_cols].sum()
    log(f"    Channel totals (should show dose-dependent pattern):")
    for col in intensity_cols[:3]:
        log(f"      {col}: {totals[col]:,.0f}")
    log(f"      ...")
    for col in intensity_cols[-2:]:
        log(f"      {col}: {totals[col]:,.0f}")
    
    return result


def apply_track_b_normics_inspired(df, intensity_cols, stable_percentile=30):
    """
    TRACK B: NORMICS-INSPIRED NORMALIZATION (Validation)
    
    Identifies likely non-differentially expressed proteins by low CV,
    then normalizes based only on this stable subset.
    
    This approach:
    - Does NOT assume all proteins are unchanged
    - Finds proteins that ARE stable across conditions
    - Uses only those for normalization factors
    - Preserves treatment effects for responsive proteins
    
    Based on: Dittrich et al., MCP 2022 (Normics algorithm)
    """
    log(f"  Applying Track B: Normics-Inspired (stable_percentile={stable_percentile}%)")
    result = df.copy()
    
    # Work with log2 values for CV calculation
    log_data = result[intensity_cols].copy()
    log_data = log_data.replace(0, np.nan)
    log_data = np.log2(log_data)
    
    # Calculate CV for each protein across all samples
    row_means = log_data.mean(axis=1)
    row_sds = log_data.std(axis=1)
    row_cvs = row_sds / np.abs(row_means)
    row_cvs = row_cvs.replace([np.inf, -np.inf], np.nan)
    
    # Identify stable proteins (low CV = likely not differentially expressed)
    cv_threshold = row_cvs.quantile(stable_percentile / 100)
    stable_mask = row_cvs <= cv_threshold
    n_stable = stable_mask.sum()
    
    log(f"    CV threshold (p{stable_percentile}): {cv_threshold:.3f}")
    log(f"    Stable proteins identified: {n_stable:,}")
    
    if n_stable < 100:
        log("    WARNING: Too few stable proteins, using top 200 by CV")
        stable_mask = row_cvs <= row_cvs.nsmallest(200).iloc[-1]
        n_stable = stable_mask.sum()
        log(f"    Adjusted stable proteins: {n_stable:,}")
    
    # Calculate normalization factors from STABLE proteins only
    stable_data = result.loc[stable_mask, intensity_cols]
    stable_medians = stable_data.median()
    global_median = stable_medians.median()
    
    log(f"    Global median (from stable): {global_median:,.0f}")
    
    # Apply normalization to ALL proteins
    for col in intensity_cols:
        if stable_medians[col] > 0:
            scale = global_median / stable_medians[col]
            result[col] = result[col] * scale
            log(f"    {col}: scale = {scale:.4f}")
    
    return result


def apply_track_c_within_condition(df, intensity_cols):
    """
    TRACK C: WITHIN-CONDITION NORMALIZATION (Sensitivity)
    
    Normalizes replicates to each other WITHIN each treatment group,
    but does NOT normalize ACROSS treatment groups.
    
    This preserves cross-condition biological differences while
    correcting technical variation between replicates.
    
    Groups:
    - Vehicle: Rep1, Rep2, Rep3
    - IQDMA_1uM: Rep1, Rep2, Rep3
    - IQDMA_2.5uM: Rep1, Rep2, Rep3
    - IQDMA_10uM: Rep1, Rep2 (only 2 replicates)
    """
    log("  Applying Track C: Within-Condition Normalization")
    result = df.copy()
    
    # Build column name mapping
    col_to_sample = {}
    for col in intensity_cols:
        for sample in SAMPLE_ANNOTATION.values():
            if sample in col:
                col_to_sample[col] = sample
                break
    
    # Process each treatment group separately
    for group_name, samples in TREATMENT_GROUPS.items():
        # Find columns for this group
        group_cols = [col for col in intensity_cols 
                     if col_to_sample.get(col) in samples]
        
        if not group_cols:
            continue
        
        # Calculate median total for this group
        group_totals = result[group_cols].sum()
        median_total = group_totals.median()
        
        log(f"    {group_name}: {len(group_cols)} channels, median total = {median_total:,.0f}")
        
        # Normalize each channel to group median
        for col in group_cols:
            if group_totals[col] > 0:
                scale = median_total / group_totals[col]
                result[col] = result[col] * scale
                log(f"      {col}: scale = {scale:.4f}")
    
    return result


def save_track_outputs(df, intensity_cols, output_prefix, track_name, track_label):
    """Save outputs for a single track."""
    log(f"\n  Saving {track_name} outputs...")
    
    # Add virtual reference
    df_out = df.copy()
    df_out['Virtual_Reference'] = df_out[intensity_cols].mean(axis=1)
    
    # Filter by valid values (>=50% non-zero)
    valid_frac = (df_out[intensity_cols] > 0).sum(axis=1) / len(intensity_cols)
    df_out = df_out[valid_frac >= 0.5]
    
    # Save protein matrix
    outfile = f"{output_prefix}_{track_label}.tsv"
    df_out.to_csv(outfile, sep='\t')
    log(f"    {outfile}: {len(df_out):,} proteins")
    
    # Save log2 transformed
    df_log2 = df_out.copy()
    for col in intensity_cols + ['Virtual_Reference']:
        with np.errstate(divide='ignore', invalid='ignore'):
            df_log2[col] = np.log2(df_log2[col])
            df_log2[col] = df_log2[col].replace([np.inf, -np.inf], np.nan)
    
    outfile_log2 = f"{output_prefix}_{track_label}_log2.tsv"
    df_log2.to_csv(outfile_log2, sep='\t')
    log(f"    {outfile_log2}")
    
    return len(df_out)


def main():
    tier1_file = sys.argv[1] if len(sys.argv) > 1 else "tier1_percolator_psms.tsv"
    mzml_dir = sys.argv[2] if len(sys.argv) > 2 else "./mzML"
    output_prefix = sys.argv[3] if len(sys.argv) > 3 else "tmt_protein_matrix_v2.32"
    tol_ppm = float(sys.argv[4]) if len(sys.argv) > 4 else 20.0
    
    log("=" * 70)
    log("Direct TMT Extraction with MULTI-TRACK NORMALIZATION v2.32")
    log("=" * 70)
    log(f"Tier 1 PSMs: {tier1_file}")
    log(f"mzML directory: {mzml_dir}")
    log(f"Output prefix: {output_prefix}")
    log(f"Mass tolerance: {tol_ppm} ppm")
    log("")
    log("MULTI-TRACK STRATEGY:")
    log("  Track A: No Normalization (Primary)")
    log("  Track B: Normics-Inspired (Validation)")
    log("  Track C: Within-Condition (Sensitivity)")
    log("")
    
    # ===================================================================
    # LOAD TIER 1 PERCOLATOR PSMs
    # ===================================================================
    
    log("Loading Tier 1 Percolator PSMs...")
    tier1_df = pd.read_csv(tier1_file, sep='\t')
    log(f"  Total rows: {len(tier1_df):,}")
    
    # Show columns
    log(f"  Columns: {list(tier1_df.columns)[:10]}...")
    
    # Filter by q-value
    qval_col = None
    for col in ['q-value', 'qvalue', 'q_value', 'percolator q-value']:
        if col in tier1_df.columns:
            qval_col = col
            break
    
    if qval_col:
        tier1_df = tier1_df[tier1_df[qval_col] <= 0.01]
        log(f"  At 1% FDR: {len(tier1_df):,}")
    
    # Find key columns
    spec_col = tier1_df.columns[0]  # Usually PSMId or similar
    
    prot_col = None
    for col in tier1_df.columns:
        if 'protein' in col.lower():
            prot_col = col
            break
    
    pep_col = None
    for col in tier1_df.columns:
        if 'peptide' in col.lower() or 'sequence' in col.lower():
            pep_col = col
            break
    
    log(f"  Spectrum ID column: {spec_col}")
    log(f"  Protein column: {prot_col}")
    log(f"  Peptide column: {pep_col}")
    
    # ===================================================================
    # PARSE SPECTRUM IDs AND GROUP BY FILE
    # ===================================================================
    
    log("\nParsing spectrum IDs...")
    
    tier1_df['_file_base'], tier1_df['_scan'] = zip(
        *tier1_df[spec_col].apply(parse_spectrum_id)
    )
    
    # Remove rows with unparseable spectrum IDs
    valid_mask = tier1_df['_file_base'].notna() & tier1_df['_scan'].notna()
    tier1_df = tier1_df[valid_mask]
    log(f"  Valid spectrum IDs: {len(tier1_df):,}")
    
    # Convert scan to int
    tier1_df['_scan'] = tier1_df['_scan'].astype(int)
    
    # Group by file
    file_groups = tier1_df.groupby('_file_base')
    log(f"  Unique files: {len(file_groups)}")
    
    for file_base, group in file_groups:
        log(f"    {file_base}: {len(group):,} PSMs")
    
    # ===================================================================
    # EXTRACT TMT INTENSITIES FROM EACH mzML FILE
    # ===================================================================
    
    log("\n" + "=" * 70)
    log("EXTRACTING TMT REPORTER IONS")
    log("=" * 70)
    
    all_tmt_data = {}  # spectrum_key -> {channel: intensity, ...}
    
    for file_base, group in file_groups:
        log(f"\nProcessing: {file_base}")
        
        # Find mzML file
        mzml_file = find_mzml_file(file_base, mzml_dir)
        
        if not mzml_file:
            log(f"  WARNING: mzML file not found for {file_base}")
            continue
        
        # Get target MS2 scans
        target_scans = set(group['_scan'].tolist())
        
        # Extract TMT intensities
        tmt_results = extract_tmt_from_mzml(mzml_file, target_scans, tol_ppm)
        
        # Store results with file context
        for ms2_scan, intensities in tmt_results.items():
            key = f"{file_base}_{ms2_scan}"
            all_tmt_data[key] = intensities
        
        log(f"  Extracted: {len(tmt_results):,} spectra")
    
    log(f"\nTotal TMT extractions: {len(all_tmt_data):,}")
    
    # ===================================================================
    # MERGE TMT DATA WITH TIER 1 PSMs
    # ===================================================================
    
    log("\n" + "=" * 70)
    log("MERGING TMT DATA WITH TIER 1 PSMs")
    log("=" * 70)
    
    # Create lookup key for tier1_df
    tier1_df['_key'] = tier1_df['_file_base'] + '_' + tier1_df['_scan'].astype(str)
    
    # Add TMT columns
    for channel in TMT11_CHANNELS.keys():
        col_name = f"Intensity {SAMPLE_ANNOTATION[channel]}"
        tier1_df[col_name] = tier1_df['_key'].apply(
            lambda k: all_tmt_data.get(k, {}).get(channel, 0.0)
        )
    
    # Get intensity column names
    intensity_cols = [f"Intensity {SAMPLE_ANNOTATION[ch]}" for ch in TMT11_CHANNELS.keys()]
    
    # Count successful extractions
    intensity_sum = tier1_df[intensity_cols].sum(axis=1)
    extracted_count = (intensity_sum > 0).sum()
    
    log(f"PSMs with TMT data: {extracted_count:,} / {len(tier1_df):,} ({100*extracted_count/len(tier1_df):.1f}%)")
    
    # Filter to PSMs with TMT data
    tier1_df = tier1_df[intensity_sum > 0]
    log(f"After filtering: {len(tier1_df):,} PSMs")
    
    # ===================================================================
    # COUNT PROTEINS (Tier 1 style - semicolon split)
    # ===================================================================
    
    log("\n" + "-" * 50)
    log("PROTEIN COUNTING (Tier 1 style)")
    log("-" * 50)
    
    all_proteins = set()
    for prot_str in tier1_df[prot_col].dropna():
        for p in str(prot_str).split(';'):
            p = p.strip()
            if p and not p.startswith('rev_') and not p.startswith('REV_'):
                all_proteins.add(p)
    
    log(f"Unique proteins (semicolon-split): {len(all_proteins):,}")
    
    # ===================================================================
    # AGGREGATE TO PROTEIN LEVEL (RAW - before any normalization)
    # ===================================================================
    
    log("\n" + "-" * 50)
    log("AGGREGATION TO PROTEIN LEVEL (RAW)")
    log("-" * 50)
    
    # Method 1: Leading protein (for DE analysis)
    tier1_df['_leading_protein'] = tier1_df[prot_col].apply(
        lambda x: str(x).split(';')[0].strip() if pd.notna(x) else ''
    )
    
    # Filter out empty and decoy
    tier1_df = tier1_df[tier1_df['_leading_protein'] != '']
    tier1_df = tier1_df[~tier1_df['_leading_protein'].str.startswith('rev_')]
    tier1_df = tier1_df[~tier1_df['_leading_protein'].str.startswith('REV_')]
    
    # Aggregate (SUM for TMT) - RAW, NO NORMALIZATION YET
    protein_df_raw = tier1_df.groupby('_leading_protein')[intensity_cols].sum()
    
    # Add metadata
    psm_counts = tier1_df.groupby('_leading_protein').size()
    protein_df_raw.insert(0, 'PSM_Count', psm_counts)
    
    if pep_col:
        pep_counts = tier1_df.groupby('_leading_protein')[pep_col].nunique()
        protein_df_raw.insert(1, 'Unique_Peptides', pep_counts)
    
    log(f"Raw aggregated proteins: {len(protein_df_raw):,}")
    
    # Method 2: Expanded (all group members - Tier 1 style)
    log("\nCreating expanded matrix...")
    
    expanded_rows = []
    for idx, row in tier1_df.iterrows():
        prot_str = str(row[prot_col]) if pd.notna(row[prot_col]) else ""
        proteins = [p.strip() for p in prot_str.split(';') if p.strip()]
        proteins = [p for p in proteins if not p.startswith('rev_') and not p.startswith('REV_')]
        
        for protein in proteins:
            new_row = {col: row[col] for col in intensity_cols}
            new_row['_protein'] = protein
            expanded_rows.append(new_row)
    
    expanded_df_raw = pd.DataFrame(expanded_rows)
    protein_expanded_raw = expanded_df_raw.groupby('_protein')[intensity_cols].sum()
    psm_exp = expanded_df_raw.groupby('_protein').size()
    protein_expanded_raw.insert(0, 'PSM_Count', psm_exp)
    
    log(f"Raw expanded proteins: {len(protein_expanded_raw):,}")
    
    # ===================================================================
    # SAVE PSM-LEVEL DATA (RAW - before any normalization)
    # ===================================================================
    
    log("\n" + "-" * 50)
    log("SAVING RAW PSM-LEVEL DATA")
    log("-" * 50)
    
    # PSM-level with TMT (RAW - no normalization applied)
    psm_output = tier1_df[[spec_col, pep_col, prot_col] + intensity_cols].copy()
    psm_output.to_csv(f"{output_prefix}_psm_raw.tsv", sep='\t', index=False)
    log(f"Saved: {output_prefix}_psm_raw.tsv ({len(tier1_df):,} PSMs)")
    
    # ===================================================================
    # MULTI-TRACK NORMALIZATION
    # ===================================================================
    
    log("\n" + "=" * 70)
    log("MULTI-TRACK NORMALIZATION ANALYSIS")
    log("=" * 70)
    log("")
    log("CRITICAL NOTE: Traditional median normalization destroys drug")
    log("treatment effects by equalizing channel totals. This multi-track")
    log("approach preserves biological signal while providing validation.")
    log("")
    
    track_counts = {}
    
    # -----------------------------------------------------------------
    # TRACK A: NO NORMALIZATION (PRIMARY)
    # -----------------------------------------------------------------
    log("\n" + "-" * 50)
    log("TRACK A: NO NORMALIZATION (Primary)")
    log("-" * 50)
    log("Scientific Rationale:")
    log("  - IQDMA causes global protein depletion")
    log("  - Raw intensities preserve 100% of drug effect")
    log("  - TMT protocol already normalizes at labeling step")
    log("")
    
    track_a_df = apply_track_a_no_normalization(protein_df_raw.copy(), intensity_cols)
    track_counts['A'] = save_track_outputs(track_a_df, intensity_cols, 
                                           output_prefix, "Track A", "track_a")
    
    # Also save expanded version for Track A
    track_a_expanded = apply_track_a_no_normalization(protein_expanded_raw.copy(), intensity_cols)
    track_a_expanded['Virtual_Reference'] = track_a_expanded[intensity_cols].mean(axis=1)
    valid_exp = (track_a_expanded[intensity_cols] > 0).sum(axis=1) / len(intensity_cols)
    track_a_expanded = track_a_expanded[valid_exp >= 0.5]
    track_a_expanded.to_csv(f"{output_prefix}_track_a_expanded.tsv", sep='\t')
    log(f"    {output_prefix}_track_a_expanded.tsv: {len(track_a_expanded):,} proteins")
    
    # -----------------------------------------------------------------
    # TRACK B: NORMICS-INSPIRED (VALIDATION)
    # -----------------------------------------------------------------
    log("\n" + "-" * 50)
    log("TRACK B: NORMICS-INSPIRED NORMALIZATION (Validation)")
    log("-" * 50)
    log("Scientific Rationale:")
    log("  - Identifies stable proteins by low CV")
    log("  - Normalizes based only on stable subset")
    log("  - Preserves treatment effects in responsive proteins")
    log("  - Based on: Dittrich et al., MCP 2022")
    log("")
    
    track_b_df = apply_track_b_normics_inspired(protein_df_raw.copy(), intensity_cols, 
                                                 stable_percentile=30)
    track_counts['B'] = save_track_outputs(track_b_df, intensity_cols,
                                           output_prefix, "Track B", "track_b")
    
    # Also save expanded version for Track B
    track_b_expanded = apply_track_b_normics_inspired(protein_expanded_raw.copy(), intensity_cols,
                                                       stable_percentile=30)
    track_b_expanded['Virtual_Reference'] = track_b_expanded[intensity_cols].mean(axis=1)
    valid_exp_b = (track_b_expanded[intensity_cols] > 0).sum(axis=1) / len(intensity_cols)
    track_b_expanded = track_b_expanded[valid_exp_b >= 0.5]
    track_b_expanded.to_csv(f"{output_prefix}_track_b_expanded.tsv", sep='\t')
    log(f"    {output_prefix}_track_b_expanded.tsv: {len(track_b_expanded):,} proteins")
    
    # -----------------------------------------------------------------
    # TRACK C: WITHIN-CONDITION (SENSITIVITY)
    # -----------------------------------------------------------------
    log("\n" + "-" * 50)
    log("TRACK C: WITHIN-CONDITION NORMALIZATION (Sensitivity)")
    log("-" * 50)
    log("Scientific Rationale:")
    log("  - Normalizes replicates within each treatment group")
    log("  - Does NOT normalize across treatment conditions")
    log("  - Preserves dose-dependent biological effects")
    log("  - Tests sensitivity to within-group technical variation")
    log("")
    
    track_c_df = apply_track_c_within_condition(protein_df_raw.copy(), intensity_cols)
    track_counts['C'] = save_track_outputs(track_c_df, intensity_cols,
                                           output_prefix, "Track C", "track_c")
    
    # Also save expanded version for Track C
    track_c_expanded = apply_track_c_within_condition(protein_expanded_raw.copy(), intensity_cols)
    track_c_expanded['Virtual_Reference'] = track_c_expanded[intensity_cols].mean(axis=1)
    valid_exp_c = (track_c_expanded[intensity_cols] > 0).sum(axis=1) / len(intensity_cols)
    track_c_expanded = track_c_expanded[valid_exp_c >= 0.5]
    track_c_expanded.to_csv(f"{output_prefix}_track_c_expanded.tsv", sep='\t')
    log(f"    {output_prefix}_track_c_expanded.tsv: {len(track_c_expanded):,} proteins")
    
    # ===================================================================
    # CREATE SYMLINKS FOR PRIMARY TRACK (Track A)
    # ===================================================================
    
    log("\n" + "-" * 50)
    log("CREATING SYMLINKS (Track A as Primary)")
    log("-" * 50)
    
    import os
    
    # Create symlinks pointing to Track A as primary
    primary_files = [
        (f"{output_prefix}_track_a.tsv", f"{output_prefix}.tsv"),
        (f"{output_prefix}_track_a_log2.tsv", f"{output_prefix}_log2.tsv"),
        (f"{output_prefix}_track_a_expanded.tsv", f"{output_prefix}_expanded.tsv"),
    ]
    
    for src, dst in primary_files:
        if os.path.exists(src):
            if os.path.exists(dst) or os.path.islink(dst):
                os.remove(dst)
            os.symlink(os.path.basename(src), dst)
            log(f"  {dst} -> {src}")
    
    # ===================================================================
    # SUMMARY
    # ===================================================================
    
    log("\n" + "=" * 70)
    log("MULTI-TRACK ANALYSIS SUMMARY")
    log("=" * 70)
    log("")
    log("TIER 1 REFERENCE:")
    log(f"  PSMs at 1% FDR:     74,388")
    log(f"  Unique Proteins:    12,325 (semicolon-split)")
    log("")
    log("v2.32 MULTI-TRACK RESULTS:")
    log(f"  PSMs with TMT data: {extracted_count:,} ({100*extracted_count/74388:.1f}% of Tier 1)")
    log("")
    log("  TRACK A (No Normalization - PRIMARY):")
    log(f"    Leading Proteins:   {track_counts['A']:,}")
    log(f"    Expanded Proteins:  {len(track_a_expanded):,}")
    log("")
    log("  TRACK B (Normics-Inspired - VALIDATION):")
    log(f"    Leading Proteins:   {track_counts['B']:,}")
    log(f"    Expanded Proteins:  {len(track_b_expanded):,}")
    log("")
    log("  TRACK C (Within-Condition - SENSITIVITY):")
    log(f"    Leading Proteins:   {track_counts['C']:,}")
    log(f"    Expanded Proteins:  {len(track_c_expanded):,}")
    log("")
    log("OUTPUT FILES:")
    log(f"  Primary (Track A):  {output_prefix}.tsv (symlink)")
    log(f"  Track A Raw:        {output_prefix}_track_a.tsv")
    log(f"  Track B Normics:    {output_prefix}_track_b.tsv")
    log(f"  Track C Within:     {output_prefix}_track_c.tsv")
    log(f"  PSM-level (raw):    {output_prefix}_psm_raw.tsv")
    log("")
    log("RECOMMENDATION:")
    log("  Use Track A as PRIMARY for dose-response analysis")
    log("  Compare concordance across tracks for high-confidence DEPs")
    log("  Report Track A results, note concordance in manuscript")
    log("")
    
    return 0

if __name__ == '__main__':
    sys.exit(main())
PYTHON_EOF

chmod +x "${WORK_DIR}/extract_tmt_multitrack.py"
log "  ✓ Created extract_tmt_multitrack.py"

# ============================================================================
# STEP 3: Verify Tier 1 and mzML files
# ============================================================================

log_section "[Step 3] Verifying input files..."

# Check Tier 1 file
if [ -f "$TIER1_PSM_FILE" ]; then
    TIER1_LINES=$(($(wc -l < "$TIER1_PSM_FILE") - 1))
    log "Tier 1 PSM file: $TIER1_LINES rows"
    
    # Show first few columns
    log "Columns:"
    head -1 "$TIER1_PSM_FILE" | tr '\t' '\n' | nl | head -10 | tee -a "$LOG_FILE"
else
    log "ERROR: Tier 1 file not found: $TIER1_PSM_FILE"
    exit 1
fi

# Check mzML files
log ""
log "mzML files:"
for mzml in ${MZML_DIR}/*.mzML; do
    if [ -f "$mzml" ]; then
        log "  $(basename "$mzml")"
    fi
done | head -10

MZML_COUNT=$(ls ${MZML_DIR}/*.mzML 2>/dev/null | wc -l)
log "Total mzML files: $MZML_COUNT"

# ============================================================================
# STEP 4: Run TMT extraction with Multi-Track Normalization
# ============================================================================

log_section "[Step 4] Running TMT extraction with Multi-Track Normalization..."

python3 "${WORK_DIR}/extract_tmt_multitrack.py" \
    "$TIER1_PSM_FILE" \
    "$MZML_DIR" \
    "${WORK_DIR}/tmt_protein_matrix_v2.32" \
    20.0 \
    2>&1 | tee -a "$LOG_FILE"

# ============================================================================
# STEP 5: Verify outputs
# ============================================================================

log_section "[Step 5] Verifying outputs..."

# Count proteins in each track
for track in track_a track_b track_c; do
    if [ -f "${WORK_DIR}/tmt_protein_matrix_v2.32_${track}.tsv" ]; then
        COUNT=$(($(wc -l < "${WORK_DIR}/tmt_protein_matrix_v2.32_${track}.tsv") - 1))
        log "  ${track}: ${COUNT} proteins"
    else
        log "  WARNING: ${track} output not found"
    fi
done

# ============================================================================
# SUMMARY
# ============================================================================

log_section "FINAL SUMMARY"

# Gather counts
TRACK_A_COUNT=0
TRACK_B_COUNT=0
TRACK_C_COUNT=0
PSM_COUNT=0

if [ -f "${WORK_DIR}/tmt_protein_matrix_v2.32_track_a.tsv" ]; then
    TRACK_A_COUNT=$(($(wc -l < "${WORK_DIR}/tmt_protein_matrix_v2.32_track_a.tsv") - 1))
fi

if [ -f "${WORK_DIR}/tmt_protein_matrix_v2.32_track_b.tsv" ]; then
    TRACK_B_COUNT=$(($(wc -l < "${WORK_DIR}/tmt_protein_matrix_v2.32_track_b.tsv") - 1))
fi

if [ -f "${WORK_DIR}/tmt_protein_matrix_v2.32_track_c.tsv" ]; then
    TRACK_C_COUNT=$(($(wc -l < "${WORK_DIR}/tmt_protein_matrix_v2.32_track_c.tsv") - 1))
fi

if [ -f "${WORK_DIR}/tmt_protein_matrix_v2.32_psm_raw.tsv" ]; then
    PSM_COUNT=$(($(wc -l < "${WORK_DIR}/tmt_protein_matrix_v2.32_psm_raw.tsv") - 1))
fi

log ""
log "MULTI-TRACK NORMALIZATION COMPARISON:"
log ""
log "  | Track | Method                  | Proteins | Preserves Drug Effect |"
log "  |-------|-------------------------|----------|----------------------|"
log "  | A     | No Normalization        | $TRACK_A_COUNT      | ✓ YES (Primary)      |"
log "  | B     | Normics-Inspired        | $TRACK_B_COUNT      | ✓ Partial            |"
log "  | C     | Within-Condition        | $TRACK_C_COUNT      | ✓ YES                |"
log ""
log "  PSM-level raw data: $PSM_COUNT PSMs"
log ""

# Generate summary markdown
cat > "${WORK_DIR}/PHASE4_V2.32_MULTITRACK_SUMMARY.md" << SUMMARY_EOF
# Phase 4: v2.32 Multi-Track Normalization Summary
**Generated:** $(date)
**Version:** 2.32

## Multi-Track Normalization Strategy

### The Problem with Traditional Median Normalization
Traditional median normalization assumes all samples should have equal total protein.
This assumption is **WRONG** for drug treatment studies like IQDMA where:
- The drug causes global protein depletion
- Treated samples should have LOWER total protein
- Normalization artificially inflates treated samples, DESTROYING the drug effect

### Solution: Three-Track Analysis

| Track | Method | Description | Use Case |
|-------|--------|-------------|----------|
| **A** | No Normalization | Raw intensities, no scaling | **PRIMARY** - Preserves 100% biological signal |
| **B** | Normics-Inspired | Normalizes only to stable proteins | **VALIDATION** - Tests for technical artifacts |
| **C** | Within-Condition | Normalizes within groups only | **SENSITIVITY** - Tests within-group variation |

## Results

| Track | Leading Proteins | Description |
|-------|-----------------|-------------|
| Track A | $TRACK_A_COUNT | Raw aggregated (PRIMARY) |
| Track B | $TRACK_B_COUNT | Stable-protein normalized |
| Track C | $TRACK_C_COUNT | Within-condition normalized |

PSMs with TMT data: $PSM_COUNT

## Output Files

### Track A (Primary - No Normalization)
- \`tmt_protein_matrix_v2.32_track_a.tsv\` - Protein intensities
- \`tmt_protein_matrix_v2.32_track_a_log2.tsv\` - Log2 transformed
- \`tmt_protein_matrix_v2.32_track_a_expanded.tsv\` - Tier 1 counting style

### Track B (Validation - Normics-Inspired)
- \`tmt_protein_matrix_v2.32_track_b.tsv\` - Protein intensities
- \`tmt_protein_matrix_v2.32_track_b_log2.tsv\` - Log2 transformed
- \`tmt_protein_matrix_v2.32_track_b_expanded.tsv\` - Tier 1 counting style

### Track C (Sensitivity - Within-Condition)
- \`tmt_protein_matrix_v2.32_track_c.tsv\` - Protein intensities
- \`tmt_protein_matrix_v2.32_track_c_log2.tsv\` - Log2 transformed
- \`tmt_protein_matrix_v2.32_track_c_expanded.tsv\` - Tier 1 counting style

### Raw Data
- \`tmt_protein_matrix_v2.32_psm_raw.tsv\` - PSM-level (completely raw)

### Primary Symlinks (Point to Track A)
- \`tmt_protein_matrix_v2.32.tsv\` → track_a
- \`tmt_protein_matrix_v2.32_log2.tsv\` → track_a_log2
- \`tmt_protein_matrix_v2.32_expanded.tsv\` → track_a_expanded

## Recommended Workflow

1. **Use Track A** for primary dose-response analysis
2. **Compare** differential expression results across all three tracks
3. **High-confidence DEPs** = proteins identified in all tracks
4. **Report Track A** as primary, note concordance in manuscript

## Concordance Analysis

After running differential expression analysis on each track:
- Proteins significant in A, B, AND C = **HIGH CONFIDENCE**
- Proteins significant only in A = **May need validation**
- Proteins significant in B/C but not A = **Possible technical artifacts**

---
*Log: ${LOG_FILE}*
SUMMARY_EOF

log ""
log "Summary: ${WORK_DIR}/PHASE4_V2.32_MULTITRACK_SUMMARY.md"
log "Log: $LOG_FILE"
log ""
log "============================================================"
log "Phase 4 v2.32 Multi-Track Complete"
log "============================================================"
log ""
log "NEXT STEPS:"
log "  1. Review channel totals in Track A (should show dose-dependent pattern)"
log "  2. Run protein categorization on each track"
log "  3. Generate visualizations for each track"
log "  4. Compare differential expression concordance"
log ""
