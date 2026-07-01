#!/usr/bin/env bash

# ------------------------------------------------------------------------------
# run_pipeline_example.sh
# ------------------------------------------------------------------------------
# Example execution script demonstrating how to run the Cellecta Barcode and
# Clonal Dynamics pipeline.
# ------------------------------------------------------------------------------

# Stop execution on any error
set -e

echo "=== Starting Cellecta DNA Barcode Analysis Pipeline ==="

# Step 0: Reference Index Generation (Combinatorial FASTA + SAF)
# Optional: only run this if you need to build a new barcode library
# echo "--- Step 0: Reference Library Index Generation ---"
# Rscript scripts/00_bwa_index_generation.R \
#   --bc14 config/bc14_barcodes.xlsx \
#   --bc30 config/bc30_barcodes.xlsx \
#   --linker TGCTCAGGTAGCCTCACCTCC \
#   --out_dir references/pool2 \
#   --name barcodes_full_pool_2 \
#   --index

# Step 1: Read Alignment (FASTQ -> BAM)
# Map your sequencing reads to the reference library
echo "--- Step 1: Aligning FASTQ reads to reference library ---"
Rscript scripts/01_barcode_alignment.R \
  --fastq_dir raw_fastq/ \
  --genome references/pool2/barcodes_full_pool_2.fasta \
  --out_dir alignment_bams/ \
  --cores 16 \
  --pattern "_R1_001.fastq.gz$"

# Step 2: Feature Counts (BAM -> Counts TSV)
# Extract raw counts and normalize to proportions using sample metadata
echo "--- Step 2: Quantifying clone abundance (Feature Counts) ---"
Rscript scripts/02_feature_counts.R \
  --bam_dir alignment_bams/ \
  --saf references/pool2/barcodes_full_pool_2_saf.tsv \
  --metadata config/sample_metadata.csv \
  --output results/all_barcodes_counts.tsv \
  --cores 16 \
  --min_count 3 \
  --plot results/barcode_distribution.pdf

# Step 3: Clonal Dynamics Analysis (Diversity, trajectories, clone classifications)
# Run downstream clonal analysis and generate standard figures
echo "--- Step 3: Performing Clonal Dynamics analysis ---"
Rscript scripts/03_clonal_dynamics.R \
  --counts results/all_barcodes_counts.tsv \
  --metadata config/sample_metadata.csv \
  --out_dir results/clonal_dynamics/ \
  --min_reads 3 \
  --top_n 25

# Step 4: Cross-Project POT Reference Analysis
# Compare baseline (POT) populations across multiple sequencing runs/projects
# echo "--- Step 4: Comparing POT populations across projects ---"
# Rscript scripts/04_cross_project_pot_analysis.R \
#   --config config/cross_project_config.csv \
#   --out_dir results/cross_project_comparison/ \
#   --min_count 3

echo "=== Pipeline run complete! ==="
