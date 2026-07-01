#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# 01_barcode_alignment.R
# ------------------------------------------------------------------------------
# Align paired-end FASTQ reads to a reference BWA index.
# Supports local multicore execution, SLURM arrays, or easypar scheduler.
# ------------------------------------------------------------------------------

# Set CRAN mirror
options(repos = c(CRAN = "https://cloud.r-project.org/"))

required_packages <- c("optparse", "dplyr", "glue")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

# Parse options
option_list <- list(
  make_option(c("-f", "--fastq_dir"), type = "character", default = "fastq",
              help = "Directory containing FASTQ files [default: %default]"),
  make_option(c("-g", "--genome"), type = "character", default = NULL,
              help = "Path to BWA index reference genome FASTA"),
  make_option(c("-o", "--out_dir"), type = "character", default = "bam_files",
              help = "Output directory for BAM files [default: %default]"),
  make_option(c("-c", "--cores"), type = "integer", default = NULL,
              help = "Number of threads for BWA and samtools [default: SLURM_CPUS_PER_TASK or 12]"),
  make_option(c("-p", "--pattern"), type = "character", default = "_R1_001.fastq.gz$",
              help = "Pattern to identify R1 FASTQ files [default: %default]"),
  make_option(c("-e", "--easypar"), action = "store_true", default = FALSE,
              help = "Use easypar R package to manage SLURM job submission"),
  make_option(c("-j", "--jobs"), type = "integer", default = 50,
              help = "N_simultaneous_jobs parameter for easypar [default: %default]"),
  make_option(c("-t", "--per_task"), type = "integer", default = 5,
              help = "per_task parameter for easypar [default: %default]"),
  make_option(c("--force"), action = "store_true", default = FALSE,
              help = "Force realignment and overwrite existing BAM files")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$genome)) {
  print_help(opt_parser)
  stop("Path to BWA index --genome must be provided.", call. = FALSE)
}

dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

# Determine thread count
n_cores <- opt$cores
if (is.null(n_cores)) {
  n_cores <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK", "12"))
}
message("Using ", n_cores, " threads for alignment and sorting.")

# Scan for FASTQ files
fastq_r1 <- list.files(opt$fastq_dir, pattern = opt$pattern, recursive = TRUE, full.names = TRUE)
if (length(fastq_r1) == 0) {
  stop(glue("No R1 files found matching pattern '{opt$pattern}' in directory '{opt$fastq_dir}'."))
}

# Resolve prefix for sample list
samples <- gsub(opt$pattern, "", fastq_r1) %>% unique()
message("Found ", length(samples), " paired-end samples to align.")

# Core alignment function
align_sample <- function(sample_prefix) {
  library(glue)
  
  # Resolve R1 and R2 paths
  # Replace R1 pattern with R2 pattern
  r1_path <- paste0(sample_prefix, gsub("R1", "R1", gsub("\\$", "", opt$pattern)))
  r2_pattern <- gsub("R1", "R2", opt$pattern)
  r2_path <- paste0(sample_prefix, gsub("_R2_001.fastq.gz\\$", "_R2_001.fastq.gz", gsub("\\$", "", r2_pattern)))
  
  sample_basename <- basename(sample_prefix)
  output_bam <- file.path(opt$out_dir, paste0(sample_basename, ".bam"))
  
  if (file.exists(output_bam) && !opt$force) {
    message("BAM file already exists for: ", sample_basename, " - skipping alignment.")
    return(output_bam)
  }
  
  message("Starting alignment for: ", sample_basename)
  
  # Run BWA mem and samtools sort
  command <- glue("bwa mem -T 30 -t {n_cores} {opt$genome} {r1_path} {r2_path} | samtools sort -@{n_cores} -o {output_bam} - ")
  exit_code <- system(command)
  
  if (exit_code != 0) {
    stop(glue("Alignment/sorting failed for sample: {sample_basename} (exit code {exit_code})"))
  }
  
  message("Successfully completed alignment for: ", sample_basename)
  return(output_bam)
}

# Check for SLURM Array Task ID
slurm_task <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")

if (nzchar(slurm_task)) {
  task_idx <- as.integer(slurm_task)
  if (is.na(task_idx) || task_idx < 1 || task_idx > length(samples)) {
    message("SLURM_ARRAY_TASK_ID ", slurm_task, " out of bounds (1 to ", length(samples), "). Exiting.")
    quit(save = "no", status = 0)
  }
  message("Running as SLURM array task ", task_idx, " for sample: ", samples[task_idx])
  align_sample(samples[task_idx])
  
} else if (opt$easypar) {
  # Run via easypar package
  if (!require("easypar", quietly = TRUE)) {
    message("easypar package is not installed. Attempting installation from GitHub...")
    if (!require("devtools", quietly = TRUE)) install.packages("devtools")
    devtools::install_github("caravagnalab/easypar", force = TRUE)
    library(easypar)
  }
  
  message("Running alignment via easypar SLURM runner...")
  easypar::run_SLURM(
    FUN = align_sample, 
    PARAMS = data.frame(sample_prefix = samples, stringsAsFactors = FALSE),
    N_simultaneous_jobs = opt$jobs,
    per_task = opt$per_task
  )
  
} else {
  # Run locally (multicore parallel if possible, or sequential)
  if (length(samples) > 1 && require("parallel", quietly = TRUE)) {
    # Run samples in parallel across available cores locally if desired,
    # but BWA itself uses n_cores. We process samples sequentially to prevent thread thrashing,
    # letting BWA multithread.
    message("Running alignments sequentially locally...")
    invisible(lapply(samples, align_sample))
  } else {
    message("Running alignments sequentially...")
    invisible(lapply(samples, align_sample))
  }
}

message("Alignment step complete.")
