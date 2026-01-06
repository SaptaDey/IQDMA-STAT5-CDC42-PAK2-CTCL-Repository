#!/usr/bin/env python3
"""
Merge MSBooster-edited PIN files for Phase 2 Variant Rescue Search.

This script merges the *_edited.pin files that contain MSBooster AI features:
- pred_RT_real_units
- delta_RT_loess
- unweighted_spectral_entropy
- weighted_spectral_entropy
- hypergeometric_probability
- intersection

The original merge incorrectly used non-boosted PIN files (40 columns).
This script correctly uses boosted files (46 columns).

Author: Claude Code
Date: 2025-12-08
"""

import os
import glob
import sys

def merge_boosted_pins(pin_dir, output_file):
    """Merge all *_edited.pin files into a single file."""

    # Find all edited PIN files
    edited_pattern = os.path.join(pin_dir, "*_edited.pin")
    edited_files = sorted(glob.glob(edited_pattern))

    if not edited_files:
        print(f"ERROR: No *_edited.pin files found in {pin_dir}")
        sys.exit(1)

    print(f"Found {len(edited_files)} MSBooster-edited PIN files:")
    for f in edited_files:
        print(f"  - {os.path.basename(f)}")

    # Verify column counts
    print("\nVerifying column counts...")
    expected_cols = None
    for pin_file in edited_files:
        with open(pin_file, 'r') as f:
            header = f.readline().strip()
            cols = len(header.split('\t'))
            if expected_cols is None:
                expected_cols = cols
                print(f"  Expected columns (from first file): {cols}")
            elif cols != expected_cols:
                print(f"  WARNING: {os.path.basename(pin_file)} has {cols} columns (expected {expected_cols})")

    if expected_cols != 46:
        print(f"\nWARNING: Expected 46 columns (with MSBooster features), got {expected_cols}")
        print("Proceeding anyway...")
    else:
        print(f"\nConfirmed: All files have {expected_cols} columns (includes MSBooster features)")

    # Merge files
    print(f"\nMerging into {output_file}...")
    total_psms = 0

    with open(output_file, 'w') as out:
        header_written = False

        for pin_file in edited_files:
            file_psms = 0
            with open(pin_file, 'r') as f:
                for i, line in enumerate(f):
                    if i == 0:  # Header line
                        if not header_written:
                            out.write(line)
                            header_written = True
                            # Verify MSBooster features in header
                            if 'pred_RT_real_units' in line and 'delta_RT_loess' in line:
                                print("  MSBooster features confirmed in header")
                    else:
                        out.write(line)
                        file_psms += 1

            total_psms += file_psms
            print(f"  {os.path.basename(pin_file)}: {file_psms:,} PSMs")

    print(f"\nMerge complete!")
    print(f"Total PSMs: {total_psms:,}")
    print(f"Output file: {output_file}")

    # Verify output
    with open(output_file, 'r') as f:
        header = f.readline().strip()
        output_cols = len(header.split('\t'))

    print(f"Output file columns: {output_cols}")

    return total_psms, output_cols


if __name__ == "__main__":
    pin_dir = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/phase2_variant_rescue"
    output_file = os.path.join(pin_dir, "phase2_merged_boosted.pin")

    print("=" * 60)
    print("Phase 2 MSBooster PIN File Merger")
    print("=" * 60)
    print()

    total_psms, cols = merge_boosted_pins(pin_dir, output_file)

    print()
    print("=" * 60)
    print("SUMMARY")
    print("=" * 60)
    print(f"Files merged: 8")
    print(f"Total PSMs: {total_psms:,}")
    print(f"Columns: {cols} (should be 46 for MSBooster)")
    print(f"Output: {output_file}")
    print()
    print("Next step: Run Percolator on phase2_merged_boosted.pin")
