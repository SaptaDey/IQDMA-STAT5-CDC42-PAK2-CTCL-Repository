#!/usr/bin/env python3
"""
Split large MGF file into per-fraction MGF files.
MSFragger has a 2GB limit for MGF files.

Author: Claude Code
Date: 2025-12-08
"""

import os
import re
from collections import defaultdict

def split_mgf(input_file, output_dir):
    """Split MGF file by fraction name in TITLE field."""

    print(f"Reading {input_file}...")

    # Dictionary to hold file handles for each fraction
    fraction_files = {}
    fraction_counts = defaultdict(int)

    current_spectrum = []
    current_fraction = None

    with open(input_file, 'r') as f:
        for line in f:
            if line.startswith('BEGIN IONS'):
                current_spectrum = [line]
            elif line.startswith('TITLE='):
                current_spectrum.append(line)
                # Extract fraction name from TITLE
                # Format: NBCC123_20220406_Gunning_Taleb_ST_HS_F1.3.3.2
                match = re.match(r'TITLE=([^\.]+)', line)
                if match:
                    current_fraction = match.group(1)
            elif line.startswith('END IONS'):
                current_spectrum.append(line)
                current_spectrum.append('\n')

                if current_fraction:
                    # Create file handle if not exists
                    if current_fraction not in fraction_files:
                        outpath = os.path.join(output_dir, f"{current_fraction}_unmatched.mgf")
                        fraction_files[current_fraction] = open(outpath, 'w')
                        print(f"  Creating {outpath}")

                    # Write spectrum to fraction file
                    fraction_files[current_fraction].writelines(current_spectrum)
                    fraction_counts[current_fraction] += 1

                current_spectrum = []
                current_fraction = None
            else:
                current_spectrum.append(line)

    # Close all file handles
    for fh in fraction_files.values():
        fh.close()

    print("\n" + "="*60)
    print("SPLIT COMPLETE")
    print("="*60)

    for fraction, count in sorted(fraction_counts.items()):
        outpath = os.path.join(output_dir, f"{fraction}_unmatched.mgf")
        size_mb = os.path.getsize(outpath) / 1024 / 1024
        print(f"  {fraction}: {count:,} spectra ({size_mb:.1f} MB)")

    total = sum(fraction_counts.values())
    print(f"\nTotal spectra: {total:,}")


if __name__ == "__main__":
    input_file = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/tier1_canonical_raw/unmatched_spectra.mgf"
    output_dir = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/phase2_variant_rescue_v2"

    split_mgf(input_file, output_dir)
