#!/usr/bin/env python3
"""Merge multiple PIN files for Percolator."""
import sys
import os

pin_dir = "/mnt/storage_4t/pxdo35699_SPS_deep_2025/analyzed_dataset_30112025/phase2_variant_rescue"
output_file = os.path.join(pin_dir, "phase2_merged_clean.pin")

pin_files = [
    "NBCC123_20220406_Gunning_Taleb_ST_HS_F1.pin",
    "NBCC123_20220406_Gunning_Taleb_ST_HS_F2.pin",
    "NBCC123_20220406_Gunning_Taleb_ST_HS_F3.pin",
    "NBCC123_20220406_Gunning_Taleb_ST_HS_F4.pin",
    "NBCC123_20220406_Gunning_Taleb_ST_HS_F5_rerun.pin",
    "NBCC123_20220406_Gunning_Taleb_ST_HS_F6.pin",
    "NBCC123_20220406_Gunning_Taleb_ST_HS_F7.pin",
    "NBCC123_20220406_Gunning_Taleb_ST_HS_F8.pin",
]

first_file = True
header_cols = None
total_psms = 0

with open(output_file, 'w') as out:
    for pin_file in pin_files:
        filepath = os.path.join(pin_dir, pin_file)
        print(f"Processing {pin_file}...")

        with open(filepath, 'r') as f:
            for i, line in enumerate(f):
                if i == 0:  # Header
                    if first_file:
                        out.write(line)
                        header_cols = len(line.strip().split('\t'))
                        print(f"  Header columns: {header_cols}")
                        first_file = False
                    continue

                # Check column count
                cols = line.strip().split('\t')
                if len(cols) != header_cols:
                    print(f"  Warning: Line {i+1} has {len(cols)} cols (expected {header_cols}), skipping")
                    continue

                out.write(line)
                total_psms += 1

print(f"\nTotal PSMs written: {total_psms}")
print(f"Output file: {output_file}")
