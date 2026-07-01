#!/bin/bash
#SBATCH --job-name=R68_Cellecta_Align
#SBATCH --array=1-10%3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=48:00:00
#SBATCH --partition=smp
#SBATCH --output=logs/cellecta_align_%A_%a.out
#SBATCH --error=logs/cellecta_align_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@icr.ac.uk

# ============================================
# Cellecta 50M Barcode Alignment for R68
# ============================================

set -euo pipefail

echo "======================================================================"
echo "CELLECTA 50M BARCODE ALIGNMENT"
echo "======================================================================"
echo "Sample: ${SLURM_ARRAY_TASK_ID} of 10"
echo "Job ID: ${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
echo "Node: ${SLURM_NODELIST}"
echo "Started: $(date '+%Y-%m-%d %H:%M:%S')"
echo "======================================================================"

# ============================================
# CONFIGURATION
# ============================================

BASE_DIR="/data/scratch/DMP/DUDMP/PAEDCANC/${USER}/barcode_50M_analysis"
FASTQ_DIR="${BASE_DIR}/fastq"
CELLECTA_DIR="${BASE_DIR}/cellecta_files"
CELLECTA_EXE="${CELLECTA_DIR}/Cellecta-NGS-Alignment-Linux/Cellecta_NGS"
CONFIG_JSON="${CELLECTA_DIR}/Cellecta-CONFIG-CloneTracker-XP-50M-Barcode-Library-LNGS-300.json"

# Sample list
SAMPLES=(
    "R68_0001_S123_L005"
    "R68_0002_S124_L005"
    "R68_0003_S125_L005"
    "R68_0004_S126_L005"
    "R68_0005_S127_L005"
    "R68_0006_S128_L005"
    "R68_0007_S129_L005"
    "R68_0008_S130_L005"
    "R68_0009_S131_L005"
    "R68_0010_S132_L005"
)

SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"

echo "Processing: ${SAMPLE}"

# ============================================
# VALIDATE PREREQUISITES
# ============================================

if [ ! -x "$CELLECTA_EXE" ]; then
    echo "ERROR: Cellecta executable not found or not executable"
    echo "  Path: $CELLECTA_EXE"
    exit 1
fi

if [ ! -f "$CONFIG_JSON" ]; then
    echo "ERROR: Config file not found"
    echo "  Path: $CONFIG_JSON"
    exit 1
fi

echo "✓ Cellecta executable: $(basename $CELLECTA_EXE)"
echo "✓ Config file: $(basename $CONFIG_JSON)"

# ============================================
# PREPARE SAMPLE DIRECTORY
# ============================================

SAMPLE_DIR="${BASE_DIR}/sample_fastq/${SAMPLE}"
mkdir -p "$SAMPLE_DIR"

# Find FASTQ files
R1_FILE=$(find "$FASTQ_DIR" -name "${SAMPLE}*R1*.fastq.gz" | head -1)
R2_FILE=$(find "$FASTQ_DIR" -name "${SAMPLE}*R2*.fastq.gz" | head -1)

if [ -z "$R1_FILE" ] || [ ! -f "$R1_FILE" ]; then
    echo "ERROR: R1 file not found for ${SAMPLE}"
    exit 1
fi

if [ -z "$R2_FILE" ] || [ ! -f "$R2_FILE" ]; then
    echo "ERROR: R2 file not found for ${SAMPLE}"
    exit 1
fi

# Create symlinks
ln -sf "$R1_FILE" "$SAMPLE_DIR/"
ln -sf "$R2_FILE" "$SAMPLE_DIR/"

echo "Input files:"
echo "  R1: $(basename $R1_FILE) ($(du -h $R1_FILE | cut -f1))"
echo "  R2: $(basename $R2_FILE) ($(du -h $R2_FILE | cut -f1))"

# Count reads
TOTAL_READS=$(zcat "$R1_FILE" | wc -l | awk '{print int($1/4)}')
echo "  Total read pairs: $(printf "%'d" $TOTAL_READS)"

# ============================================
# SETUP OUTPUT
# ============================================

RESULTS_DIR="${BASE_DIR}/results"
mkdir -p "$RESULTS_DIR"

OUTPUT_PREFIX="${RESULTS_DIR}/${SAMPLE}_barcode_counts"

echo "Output: ${OUTPUT_PREFIX}.tsv"

# ============================================
# RUN CELLECTA ALIGNMENT
# ============================================

echo ""
echo "======================================================================"
echo "RUNNING CELLECTA ALIGNMENT"
echo "======================================================================"

START_TIME=$(date +%s)

"$CELLECTA_EXE" \
    "$OUTPUT_PREFIX" \
    "$CONFIG_JSON" \
    "$SAMPLE_DIR/"

EXIT_CODE=$?
END_TIME=$(date +%s)
ELAPSED=$((END_TIME - START_TIME))
ELAPSED_MIN=$((ELAPSED / 60))

echo ""
echo "======================================================================"

# ============================================
# CHECK RESULTS
# ============================================

if [ $EXIT_CODE -eq 0 ]; then
    echo "✓ ALIGNMENT SUCCESSFUL"
    echo "======================================================================"
    echo "Runtime: ${ELAPSED_MIN} minutes"
    
    if [ -f "${OUTPUT_PREFIX}.tsv" ]; then
        echo ""
        echo "Count Matrix: ${OUTPUT_PREFIX}.tsv"
        echo "  Size: $(du -h ${OUTPUT_PREFIX}.tsv | cut -f1)"
        echo "  Total lines: $(wc -l < ${OUTPUT_PREFIX}.tsv)"
        
        # Count unique barcodes
        UNIQUE_BARCODES=$(($(wc -l < ${OUTPUT_PREFIX}.tsv) - 1))
        echo "  Unique barcodes detected: $(printf "%'d" $UNIQUE_BARCODES)"
        
        # Calculate detection rate
        DETECTION_RATE=$(awk "BEGIN {printf \"%.2f\", ($UNIQUE_BARCODES / 50000000.0) * 100}")
        echo "  Detection rate: ${DETECTION_RATE}% of 50M pool"
        
        echo ""
        echo "Preview (first 5 barcodes):"
        head -6 "${OUTPUT_PREFIX}.tsv" | column -t
    fi
    
    if [ -f "${OUTPUT_PREFIX}.log" ]; then
        echo ""
        echo "Alignment Statistics:"
        cat "${OUTPUT_PREFIX}.log"
    fi
    
    # Optional: Clean up sample directory to save space
    # rm -rf "$SAMPLE_DIR"
    
    echo ""
    echo "======================================================================"
    echo "✓ Sample ${SAMPLE} completed successfully"
    echo "======================================================================"
    
else
    echo "✗ ALIGNMENT FAILED (Exit code: $EXIT_CODE)"
    echo "======================================================================"
    echo ""
    echo "Troubleshooting:"
    echo "  1. Check error log: logs/cellecta_align_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}.err"
    echo "  2. Verify FASTQ format (Illumina standard)"
    echo "  3. Confirm config matches library (50M pool)"
    echo "  4. Check BC14 position in reads (should be at position 51)"
    echo ""
    exit $EXIT_CODE
fi

echo "Finished: $(date '+%Y-%m-%d %H:%M:%S')"