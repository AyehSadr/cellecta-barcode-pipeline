# Cellecta Clonal Dynamics Pipeline

A robust, modular, and parameterized R-based analysis pipeline for processing Cellecta DNA barcode (e.g., 1M or 50M libraries) sequencing datasets. The pipeline automates the workflow from reference library construction and FASTQ alignment to clone feature counting, diversity profiling, replicate concordance mapping, and clonal trajectory analysis.

```mermaid
flowchart TD
    subgraph 1M Pipeline [1M Library Alignment & Analysis]
        A[Excel/CSV Barcode Lists] -->|00_bwa_index_generation.R| B[BWA FASTA & SAF References]
        C[Paired FASTQ Files] -->|01_barcode_alignment.R| D[Aligned sorted BAMs]
        B & D -->|02_feature_counts.R| E[Normalized counts TSV]
        E -->|03_clonal_dynamics.R| F[Diversity & Clonal Trajectories]
    end
    
    subgraph 50M Pipeline [50M Library NGS Alignment]
        H[Raw FASTQs] -->|01_cellecta_align_array.sh| I[Cellecta NGS Alignment Counts]
        I -->|02_process_results.sh / R| J[Stats, Shannon Diversity & Plots]
    end
```

## Features

- **Reference Index Generation**: Combinatorially builds FASTA and SAF files from BC14 and BC30 lists with configurable adapter flanking sequences.
- **Scalable Alignment**: Leverages `bwa mem` and `samtools` for paired-end mapping, supporting local multithreading, SLURM array jobs (`SLURM_ARRAY_TASK_ID`), or automated scheduler execution via the `easypar` package.
- **Metadata-Driven Feature Counting**: Utilizes `Rsubread` to count reads mapping to barcodes, dynamically mapping files to treatments/conditions via a simple metadata CSV configuration.
- **Clonal Trajectory Analysis**:
  - Computes Shannon diversity index, richness, and Gini coefficient.
  - Plots cumulative rank-abundance curves.
  - Determines clonal reduction relative to reference (POT) control populations.
  - Identifies replicate concordance (e.g., present in $\ge$ 2/3 replicates).
  - Categorizes clones into functional groups (e.g., persistent, drug-tolerant persister-like, lost, emerging).
  - Visualizes trajectories with alluvial flow maps and top-clone bubble plots.
- **Cross-Project POT baseline comparison**: Evaluates baseline library complexity, overlaps (Jaccard matrices, Venn diagrams), and culture drift dynamics across different experimental runs.

---

## Dependencies & Setup

Ensure you have the following system packages installed and added to your `PATH`:
- **BWA** ($\ge$ 0.7.17)
- **Samtools** ($\ge$ 1.9)

### R Packages

Run the following in R to set up the environment:

```R
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("Rsubread", "Rsamtools"))

install.packages(c("optparse", "dplyr", "tidyr", "data.table", "ggplot2", 
                   "scales", "vegan", "ggVennDiagram", "ggalluvial", 
                   "forcats", "patchwork", "readxl", "reshape2"))
```

---

## Directory Structure

```
cellecta-barcode-pipeline/
├── README.md               # Pipeline documentation
├── .gitignore              # Git filter rules for sequencing data
├── run_pipeline_example.sh # Example bash pipeline execution script
├── config/                 # Config files and templates
│   └── metadata_template.csv
├── scripts/                # 1M Barcode Alignment & Analysis scripts
│   ├── 00_bwa_index_generation.R
│   ├── 01_barcode_alignment.R
│   ├── 02_feature_counts.R
│   └── 03_clonal_dynamics.R
└── 50M_pipeline/           # 50M Cellecta NGS Alignment-based pipeline
    ├── 01_cellecta_align_array.sh   # SLURM array alignment
    ├── 02_process_results.sh         # SLURM execution script
    ├── 02_process_cellecta_results.R # R diversity analysis
    └── 03_run_pipeline.sh            # Master submission runner
```

---

## Pipeline Execution Guide

### Step 0: Reference Index Generation
Generate a combinatorial FASTA reference library and a matching SAF annotation file:
```bash
Rscript scripts/00_bwa_index_generation.R \
  --bc14 path/to/bc14_list.xlsx \
  --bc30 path/to/bc30_list.xlsx \
  --linker TGCTCAGGTAGCCTCACCTCC \
  --out_dir references/pool2 \
  --name barcodes_full_pool_2 \
  --index
```

### Step 1: Read Alignment
Align raw paired-end FASTQ reads to your reference index (FASTQs are matched as `sample_R1_001.fastq.gz` and `sample_R2_001.fastq.gz`):
```bash
Rscript scripts/01_barcode_alignment.R \
  --fastq_dir raw_fastq/ \
  --genome references/pool2/barcodes_full_pool_2.fasta \
  --out_dir alignment_bams/ \
  --cores 12
```

> [!TIP]
> If running on an HPC cluster with SLURM, you can run this script inside a SLURM job array. The script will automatically parse `SLURM_ARRAY_TASK_ID` and process the single matching sample prefix to scale horizontally.

### Step 2: Feature Counting
Map BAM files against the SAF barcode library coordinate file, merge with metadata, apply a noise filter, and plot distributions:
```bash
Rscript scripts/02_feature_counts.R \
  --bam_dir alignment_bams/ \
  --saf references/pool2/barcodes_full_pool_2_saf.tsv \
  --metadata config/sample_metadata.csv \
  --output results/all_barcodes_counts.tsv \
  --cores 12 \
  --min_count 3
```

### Step 3: Clonal Dynamics Analysis
Calculate downstream clonal profiles and generate figures (diversity, trajectories, classifications):
```bash
Rscript scripts/03_clonal_dynamics.R \
  --counts results/all_barcodes_counts.tsv \
  --metadata config/sample_metadata.csv \
  --out_dir results/clonal_dynamics/ \
  --min_reads 3
```

## Cellecta 50M Barcode Analysis Pipeline (`50M_pipeline/`)

A dedicated pipeline for processing CloneTracker XP 50M library sequencing datasets using the Cellecta NGS Alignment Linux software (`Cellecta_NGS` executable). 

### Setup and Running:
Ensure the `Cellecta_NGS` executable and the `.json` library configuration files are placed in a `cellecta_files/` folder under your scratch directory.

To run the complete pipeline on the Cardiff Falcon cluster:
```bash
# Master pipeline submit script (checks pre-requisites and schedules dependencies)
bash 50M_pipeline/03_run_pipeline.sh
```

This master script submits two sequential jobs:
1. **`01_cellecta_align_array.sh`**: SLURM array job that runs the `Cellecta_NGS` software to extract and count 50M library barcodes for all samples.
2. **`02_process_results.sh`**: Runs the R processing script (`02_process_cellecta_results.R`) to merge counts, calculate Shannon and Simpson diversity indices, and generate statistics/figures.
```

---

## Metadata CSV Format

The metadata sheet drives the sample mapping and conditions. Ensure your CSV file follows this format:

| Column | Type | Description | Example |
| :--- | :--- | :--- | :--- |
| `sample_id` | character | Name of the BAM/FASTQ file prefix | `T100_0001` |
| `treatment_name` | character | Readable name for sample plots | `POT` |
| `treatment` | character | Drug or treatment applied | `Cisplatin` |
| `timepoint` | character | Time point in experiment | `IC50_Off` |
| `replicate` | character | Replicate ID (e.g. A, B, C, D, Control) | `A` |
| `is_pot` | logical | `TRUE` if sample is starting reference population | `TRUE` |
| `is_recovery` | logical | `TRUE` if sample is a recovery time point | `FALSE` |

---

## Output Plots & Tables

Downstream runs in `results/clonal_dynamics/` will output:
- **`diversity_metrics.tsv`**: Shannon and Richness scores for each sample.
- **`clone_categories.tsv`**: Behavior classifications based on replicate presence.
- **`shannon_diversity.pdf` & `barcode_richness.pdf`**: Diversity comparison charts.
- **`cumulative_frequency.pdf`**: Cumulative abundance curves highlighting clonal dominance.
- **`clonal_reduction.pdf`**: Representation loss percentages compared to POT reference.
- **`clonal_alluvial_trajectories.pdf`**: Trajectory visualization of top clones across stages.
- **`top_clones_bubble.pdf`**: Relative abundance dot-plots for top clones.
- **`venn_[condition]_replicates.pdf`**: Inter-replicate clonal overlap Venn diagrams.
