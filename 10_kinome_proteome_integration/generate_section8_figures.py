#!/usr/bin/env python3
"""
Generate All Section 8 Comprehensive Analysis Figures
=====================================================
Master script to generate all modern visualization figures for:
- 02_concordance_stats (RRHO, Quadrant plots)
- 03_substrate_enrichment (Forest plots, Networks)
- 04_kea3_inference (Multi-library heatmaps, Concordance)

Author: Claude Code
Date: 2025-12-30
"""

import sys
import subprocess
from pathlib import Path

BASE_DIR = Path("/mnt/storage_4t/pxdo35699_SPS_deep_2025/Kinome_Proteomics_Integration")
SCRIPTS_DIR = BASE_DIR / "scripts"
OUTPUT_DIR = BASE_DIR / "figures/section8_comprehensive"


def run_script(script_name):
    """Run a Python script and capture output."""
    script_path = SCRIPTS_DIR / script_name
    print(f"\n{'='*60}")
    print(f"Running: {script_name}")
    print('='*60)

    try:
        result = subprocess.run(
            [sys.executable, str(script_path)],
            capture_output=True,
            text=True,
            cwd=str(BASE_DIR)
        )
        print(result.stdout)
        if result.stderr:
            print("STDERR:", result.stderr)
        return result.returncode == 0
    except Exception as e:
        print(f"Error running {script_name}: {e}")
        return False


def main():
    """Run all Section 8 figure scripts."""
    print("="*70)
    print("SECTION 8: COMPREHENSIVE ANALYSIS FIGURES")
    print("Modern Visualization for Kinome-Proteomics Integration")
    print("="*70)

    # Ensure output directory exists
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    scripts = [
        "figure_08_1_rrho_concordance.py",
        "figure_08_2_quadrant_scatter.py",
        "figure_08_3_forest_plot.py",
        "figure_08_4_ks_network.py",
        "figure_08_5_kea3_heatmap.py",
        "figure_08_7_circos_integration.py",
    ]

    results = {}
    for script in scripts:
        success = run_script(script)
        results[script] = success

    # Summary
    print("\n" + "="*70)
    print("GENERATION SUMMARY")
    print("="*70)

    for script, success in results.items():
        status = "✓ SUCCESS" if success else "✗ FAILED"
        print(f"  {script}: {status}")

    # List generated files
    print("\nGenerated figures:")
    for f in sorted(OUTPUT_DIR.glob("*.png")):
        size_kb = f.stat().st_size / 1024
        print(f"  {f.name} ({size_kb:.1f} KB)")

    print("\n" + "="*70)
    print("All Section 8 figures generated!")
    print(f"Output directory: {OUTPUT_DIR}")
    print("="*70)


if __name__ == "__main__":
    main()
