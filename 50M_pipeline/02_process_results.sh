#!/bin/bash
#SBATCH --job-name=R68_Process_Results
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --partition=compute
#SBATCH --output=logs/02_process_results_%j.out
#SBATCH --error=logs/02_process_results_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@icr.ac.uk

echo "=========================================="
echo "R68 50M Barcode Analysis - Process Results"
echo "=========================================="
echo "Job ID: ${SLURM_JOB_ID}"
echo "Start: $(date)"
echo ""

# Load R environment
module use /opt/software/easybuild/modules/all/
module load Mamba
source ~/.bashrc
mamba activate r_env

BASE_DIR="/data/scratch/DMP/DUDMP/PAEDCANC/${USER}/barcode_50M_analysis"
cd $BASE_DIR || { echo "ERROR: Cannot cd to $BASE_DIR"; exit 1; }

# Check if R script exists
R_SCRIPT="${BASE_DIR}/02_process_cellecta_results.R"
if [ ! -f "$R_SCRIPT" ]; then
    echo "ERROR: R processing script not found: $R_SCRIPT"
    echo "Please ensure 02_process_cellecta_results.R is in BASE_DIR"
    exit 1
fi

# Check if results directory exists and has files
if [ ! -d "results" ] || [ -z "$(ls -A results/*.tsv 2>/dev/null)" ]; then
    echo "ERROR: No result files found in results/"
    echo "Please run 01_cellecta_align_array.sh first"
    exit 1
fi

echo "Running R processing script..."
echo ""

Rscript "$R_SCRIPT"

EXIT_CODE=$?

echo ""
if [ $EXIT_CODE -eq 0 ]; then
    echo "=========================================="
    echo "✓ SUCCESS: Results processing complete"
    echo "=========================================="
    echo ""
    echo "Output files:"
    ls -lh reports/*.csv reports/*.pdf 2>/dev/null || echo "  No output files found"
else
    echo "=========================================="
    echo "✗ FAILED: Results processing failed"
    echo "Exit code: $EXIT_CODE"
    echo "=========================================="
    exit 1
fi

echo ""
echo "Completed: $(date)"

