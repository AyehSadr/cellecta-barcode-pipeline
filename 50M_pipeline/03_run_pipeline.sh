#!/bin/bash

# ========================================== 
# R68 50M Barcode Analysis - Master Pipeline
# ==========================================

echo "=========================================="
echo "R68 50M Barcode Analysis Pipeline"
echo "=========================================="
echo ""

BASE_DIR="/data/scratch/DMP/DUDMP/PAEDCANC/${USER}/barcode_50M_analysis"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ============================================
# Check prerequisites
# ============================================

echo "Step 1: Checking prerequisites..."
echo ""

if [ ! -d "$BASE_DIR" ]; then
    echo "  Creating BASE_DIR: $BASE_DIR"
    mkdir -p "$BASE_DIR"
fi

cd "$BASE_DIR" || { echo "ERROR: Cannot cd to $BASE_DIR"; exit 1; }

# Check Cellecta software
if [ ! -f "cellecta_files/Cellecta-NGS-Alignment-Linux/Cellecta_NGS" ]; then
    echo "  ✗ ERROR: Cellecta executable not found"
    echo "    Expected: ${BASE_DIR}/cellecta_files/Cellecta-NGS-Alignment-Linux/Cellecta_NGS"
    echo ""
    echo "    Please download Cellecta NGS software and place in cellecta_files/"
    exit 1
fi

# Check config file
if [ ! -f "cellecta_files/Cellecta-CONFIG-CloneTracker-XP-50M-Barcode-Library-LNGS-300.json" ]; then
    echo "  ✗ ERROR: Config file not found"
    echo "    Expected: ${BASE_DIR}/cellecta_files/Cellecta-CONFIG-CloneTracker-XP-50M-Barcode-Library-LNGS-300.json"
    echo ""
    echo "    Please place Cellecta config file in cellecta_files/"
    exit 1
fi

# Copy R script to BASE_DIR
if [ -f "${SCRIPT_DIR}/02_process_cellecta_results.R" ]; then
    cp "${SCRIPT_DIR}/02_process_cellecta_results.R" "${BASE_DIR}/"
    echo "  ✓ R processing script copied to BASE_DIR"
else
    echo "  ✗ ERROR: R processing script not found: ${SCRIPT_DIR}/02_process_cellecta_results.R"
    exit 1
fi

echo "  ✓ All prerequisites met"
echo ""

# ============================================
# Submit jobs
# ============================================

echo "Step 2: Submitting SLURM jobs..."
echo ""

# Job 1: Cellecta alignment array
echo "  Submitting Job 1: Cellecta alignment (array 1-10, max 3 concurrent)..."
JOB1=$(sbatch --parsable "${SCRIPT_DIR}/01_cellecta_align_array.sh")

if [ -z "$JOB1" ]; then
    echo "  ✗ ERROR: Failed to submit Job 1"
    exit 1
fi

echo "    Job ID: $JOB1"
echo ""

# Job 2: Process results (depends on Job 1 completion)
echo "  Submitting Job 2: Process results (after Job 1 completes)..."
JOB2=$(sbatch --parsable --dependency=afterok:$JOB1 "${SCRIPT_DIR}/02_process_results.sh")

if [ -z "$JOB2" ]; then
    echo "  ✗ ERROR: Failed to submit Job 2"
    exit 1
fi

echo "    Job ID: $JOB2"
echo ""

# ============================================
# Summary
# ============================================

echo "=========================================="
echo "Pipeline Submitted Successfully!"
echo "=========================================="
echo ""
echo "Jobs:"
echo "  1. Cellecta Alignment:  $JOB1 (array 1-10)"
echo "  2. Process Results:     $JOB2 (depends on $JOB1)"
echo ""
echo "Monitor jobs:"
echo "  squeue -u $USER"
echo "  squeue -j $JOB1,$JOB2"
echo ""
echo "Check logs:"
echo "  ${BASE_DIR}/logs/"
echo ""
echo "Results will be in:"
echo "  ${BASE_DIR}/results/     (individual sample count tables)"
echo "  ${BASE_DIR}/reports/     (combined analysis and plots)"
echo ""
echo "=========================================="

