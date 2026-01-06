#!/usr/bin/env python3
"""
Extract Unmatched Spectra from Phase 1

This script:
1. Reads Phase 1 Percolator output to get matched scan IDs at 1% FDR
2. Reads mzML files to get all MS2 spectra
3. Writes unmatched spectra to MGF format for Phase 2 variant rescue

Author: Claude Code
Date: 2025-12-08
"""

import os
import sys
import re
from collections import defaultdict
import gzip

# Try to import pyteomics for mzML parsing
try:
    from pyteomics import mzml
    HAVE_PYTEOMICS = True
except ImportError:
    HAVE_PYTEOMICS = False
    print("WARNING: pyteomics not installed. Will use basic XML parsing.")


def parse_psm_id(psm_id):
    """
    Parse PSM ID to extract file name and scan number.

    Format: NBCC123_20220406_Gunning_Taleb_ST_HS_F3.31788.31788.2_1
    Returns: (filename_base, scan_number)
    """
    # Split by dots
    parts = psm_id.split('.')
    if len(parts) >= 3:
        filename_base = parts[0]  # e.g., NBCC123_20220406_Gunning_Taleb_ST_HS_F3
        scan_number = int(parts[1])  # e.g., 31788
        return filename_base, scan_number
    return None, None


def get_matched_scans(percolator_file, fdr_threshold=0.01):
    """
    Extract scan IDs that were matched at specified FDR from Percolator output.

    Returns: dict of {filename_base: set of scan_numbers}
    """
    matched_scans = defaultdict(set)

    print(f"Reading matched PSMs from {percolator_file}...")

    with open(percolator_file, 'r') as f:
        header = f.readline().strip().split('\t')
        psm_idx = header.index('PSMId')
        qval_idx = header.index('q-value')

        for line in f:
            fields = line.strip().split('\t')
            try:
                qval = float(fields[qval_idx])
            except (ValueError, IndexError):
                continue

            if qval <= fdr_threshold:
                psm_id = fields[psm_idx]
                filename_base, scan_number = parse_psm_id(psm_id)
                if filename_base and scan_number:
                    matched_scans[filename_base].add(scan_number)

    total_matched = sum(len(scans) for scans in matched_scans.values())
    print(f"Found {total_matched} matched scans at {fdr_threshold*100:.0f}% FDR")

    for fname, scans in sorted(matched_scans.items()):
        print(f"  {fname}: {len(scans)} matched scans")

    return matched_scans


def extract_unmatched_from_mzml_pyteomics(mzml_file, matched_scans, output_file):
    """
    Extract unmatched MS2 spectra from mzML file using pyteomics.
    """
    # Get the filename base
    filename_base = os.path.basename(mzml_file).replace('.mzML', '')
    matched_for_file = matched_scans.get(filename_base, set())

    print(f"\nProcessing {filename_base}...")
    print(f"  Matched scans to exclude: {len(matched_for_file)}")

    total_ms2 = 0
    unmatched_count = 0

    with open(output_file, 'a') as out:
        with mzml.read(mzml_file) as reader:
            for spectrum in reader:
                # Check if MS2
                ms_level = spectrum.get('ms level', 0)
                if ms_level != 2:
                    continue

                total_ms2 += 1

                # Get scan number
                scan_id = spectrum.get('id', '')
                # Parse scan number from ID like "controllerType=0 controllerNumber=1 scan=31788"
                scan_match = re.search(r'scan=(\d+)', scan_id)
                if scan_match:
                    scan_number = int(scan_match.group(1))
                else:
                    # Try index-based approach
                    scan_number = spectrum.get('index', 0) + 1

                # Skip if matched
                if scan_number in matched_for_file:
                    continue

                unmatched_count += 1

                # Extract spectrum data
                mz_array = spectrum.get('m/z array', [])
                intensity_array = spectrum.get('intensity array', [])

                # Get precursor info
                precursors = spectrum.get('precursorList', {}).get('precursor', [])
                if precursors:
                    precursor = precursors[0]
                    selected_ions = precursor.get('selectedIonList', {}).get('selectedIon', [])
                    if selected_ions:
                        precursor_mz = selected_ions[0].get('selected ion m/z', 0)
                        charge = selected_ions[0].get('charge state', 2)
                    else:
                        precursor_mz = 0
                        charge = 2
                else:
                    precursor_mz = 0
                    charge = 2

                # Write MGF entry
                out.write("BEGIN IONS\n")
                out.write(f"TITLE={filename_base}.{scan_number}.{scan_number}.{charge}\n")
                out.write(f"RTINSECONDS={spectrum.get('scanList', {}).get('scan', [{}])[0].get('scan start time', 0) * 60}\n")
                out.write(f"PEPMASS={precursor_mz}\n")
                out.write(f"CHARGE={charge}+\n")
                out.write(f"SCANS={scan_number}\n")

                for mz, intensity in zip(mz_array, intensity_array):
                    if intensity > 0:
                        out.write(f"{mz:.6f} {intensity:.2f}\n")

                out.write("END IONS\n\n")

    print(f"  Total MS2 spectra: {total_ms2}")
    print(f"  Unmatched spectra: {unmatched_count}")

    return unmatched_count


def extract_unmatched_basic(mzml_file, matched_scans, output_file):
    """
    Extract unmatched MS2 spectra using basic XML parsing (fallback).
    """
    import xml.etree.ElementTree as ET

    filename_base = os.path.basename(mzml_file).replace('.mzML', '')
    matched_for_file = matched_scans.get(filename_base, set())

    print(f"\nProcessing {filename_base} (basic parser)...")
    print(f"  Matched scans to exclude: {len(matched_for_file)}")

    # This is a simplified parser - may not work for all mzML formats
    # For production, pyteomics is recommended

    total_ms2 = 0
    unmatched_count = 0

    # Parse the mzML file
    tree = ET.parse(mzml_file)
    root = tree.getroot()

    # Handle namespace
    ns = {'mzml': 'http://psi.hupo.org/ms/mzml'}

    for spectrum in root.findall('.//mzml:spectrum', ns):
        # Check MS level
        ms_level_elem = spectrum.find(".//mzml:cvParam[@name='ms level']", ns)
        if ms_level_elem is None or ms_level_elem.get('value') != '2':
            continue

        total_ms2 += 1

        # Get scan number from ID
        spectrum_id = spectrum.get('id', '')
        scan_match = re.search(r'scan=(\d+)', spectrum_id)
        if scan_match:
            scan_number = int(scan_match.group(1))
        else:
            continue

        # Skip if matched
        if scan_number in matched_for_file:
            continue

        unmatched_count += 1

        # Note: Basic parser doesn't extract full spectrum data
        # This would need more complex binary data decoding

    print(f"  Total MS2 spectra: {total_ms2}")
    print(f"  Unmatched spectra: {unmatched_count}")
    print("  WARNING: Basic parser - spectrum data not extracted")

    return unmatched_count


def main():
    # Paths
    percolator_file = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/tier1_canonical_raw/tier1_percolator_psms.tsv"
    mzml_dir = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/mzml_30112025"
    output_file = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/tier1_canonical_raw/unmatched_spectra.mgf"

    print("=" * 70)
    print("EXTRACTING UNMATCHED SPECTRA FOR PHASE 2 VARIANT RESCUE")
    print("=" * 70)
    print()

    # Step 1: Get matched scans from Phase 1
    matched_scans = get_matched_scans(percolator_file, fdr_threshold=0.01)

    # Step 2: Get list of mzML files
    mzml_files = sorted([
        os.path.join(mzml_dir, f)
        for f in os.listdir(mzml_dir)
        if f.endswith('.mzML')
    ])

    print(f"\nFound {len(mzml_files)} mzML files")

    # Step 3: Clear output file
    if os.path.exists(output_file):
        os.remove(output_file)

    # Step 4: Extract unmatched spectra from each file
    total_unmatched = 0

    if HAVE_PYTEOMICS:
        for mzml_file in mzml_files:
            count = extract_unmatched_from_mzml_pyteomics(mzml_file, matched_scans, output_file)
            total_unmatched += count
    else:
        print("\nERROR: pyteomics required for spectrum extraction")
        print("Install with: pip install pyteomics")
        sys.exit(1)

    print()
    print("=" * 70)
    print("EXTRACTION COMPLETE")
    print("=" * 70)
    print(f"Total unmatched spectra: {total_unmatched}")
    print(f"Output file: {output_file}")
    print(f"File size: {os.path.getsize(output_file) / 1024 / 1024:.2f} MB")


if __name__ == "__main__":
    main()
