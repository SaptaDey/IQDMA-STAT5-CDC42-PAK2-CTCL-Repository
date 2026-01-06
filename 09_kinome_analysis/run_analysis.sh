#!/bin/bash
# Quick execution script for kinome screen analysis

echo "========================================="
echo "IQDMA Kinome Screen Analysis Pipeline"
echo "Multi-Agent Coordination System"
echo "========================================="
echo ""

# Check Python version
echo "Checking Python environment..."
python3 --version

# Check for required packages
echo ""
echo "Checking required Python packages..."
python3 -c "import pandas; import numpy; import matplotlib; import seaborn; print('✓ All required packages available')" 2>/dev/null

if [ $? -ne 0 ]; then
    echo "⚠ Some packages may be missing. Attempting to install..."
    pip install pandas numpy matplotlib seaborn openpyxl -q
fi

echo ""
echo "========================================="
echo "Starting Multi-Agent Coordinator"
echo "========================================="
echo ""

# Execute master coordinator
python3 /mnt/storage_1t/rebuttal_iqdma/kinomescreen_raw_data_iqdma/master_coordinator.py

# Check exit code
if [ $? -eq 0 ]; then
    echo ""
    echo "========================================="
    echo "✓ Analysis completed successfully!"
    echo "========================================="
    echo ""
    echo "Results location:"
    echo "/mnt/storage_1t/rebuttal_iqdma/kinomescreen_raw_data_iqdma/analysis_results/"
    echo ""
    ls -lh /mnt/storage_1t/rebuttal_iqdma/kinomescreen_raw_data_iqdma/analysis_results/
else
    echo ""
    echo "========================================="
    echo "✗ Analysis encountered errors"
    echo "========================================="
    echo "Check logs at:"
    echo "/mnt/storage_1t/rebuttal_iqdma/kinomescreen_raw_data_iqdma/analysis_results/coordination.log"
fi
