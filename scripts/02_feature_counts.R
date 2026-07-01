#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# 02_feature_counts.R
# ------------------------------------------------------------------------------
# Run featureCounts (Rsubread) to count barcode reads in BAM files,
# merge with metadata, filter out low-count noise, and plot distributions.
# ------------------------------------------------------------------------------

# Suppress package masking warnings
options(warn = -1)

# Check dependencies
required_packages <- c("optparse", "dplyr", "glue", "data.table", "ggplot2", "reshape2")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    options(repos = c(CRAN = "https://cloud.r-project.org/"))
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

# Bioconductor packages
bioc_packages <- c("Rsubread", "Rsamtools")
if (!all(bioc_packages %in% installed.packages()[,"Package"])) {
  if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  for (pkg in bioc_packages) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
      library(pkg, character.only = TRUE)
    }
  }
}

# Optional packages
polychrome_available <- require("Polychrome", character.only = TRUE, quietly = TRUE)

options(warn = 0)

# Parse options
option_list <- list(
  make_option(c("-b", "--bam_dir"), type = "character", default = "bam_files",
              help = "Directory containing BAM files [default: %default]"),
  make_option(c("-s", "--saf"), type = "character", default = NULL,
              help = "Path to SAF reference file mapping barcode coordinates"),
  make_option(c("-m", "--metadata"), type = "character", default = NULL,
              help = "Path to metadata CSV file mapping sample_id to treatment details"),
  make_option(c("-o", "--output"), type = "character", default = "all_barcodes.tsv",
              help = "Path for output TSV counts [default: %default]"),
  make_option(c("-c", "--cores"), type = "integer", default = NULL,
              help = "Number of threads for featureCounts [default: SLURM_CPUS_PER_TASK or 16]"),
  make_option(c("-n", "--min_count"), type = "integer", default = 3,
              help = "Noise filter threshold: drop barcodes with count < min_count [default: %default]"),
  make_option(c("-p", "--plot"), type = "character", default = "barcode_distribution.pdf",
              help = "Path for output distribution PDF [default: %default]")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$saf)) {
  print_help(opt_parser)
  stop("Path to SAF file --saf must be provided.", call. = FALSE)
}

# Find BAM files
bam_files <- sort(list.files(opt$bam_dir, pattern = "\\.bam$", recursive = TRUE, full.names = TRUE))
if (length(bam_files) == 0) {
  stop(glue("No BAM files found in directory: '{opt$bam_dir}'"))
}
cat("Found", length(bam_files), "BAM files for counting.\n")

# Check for BAI index files and index if missing
cat("Checking BAM index files...\n")
for (bam in bam_files) {
  bai1 <- paste0(bam, ".bai")
  bai2 <- gsub("\\.bam$", ".bai", bam)
  if (!file.exists(bai1) && !file.exists(bai2)) {
    cat("Indexing missing BAM file: ", basename(bam), "\n")
    Rsamtools::indexBam(bam)
  }
}

# Load SAF reference
saf <- data.table::fread(opt$saf, data.table = FALSE)
saf_required <- c("GeneID", "Chr", "Start", "End", "Strand")
if (!all(saf_required %in% names(saf))) {
  stop("SAF file must contain columns: ", paste(saf_required, collapse = ", "))
}

# Determine thread count
n_threads <- opt$cores
if (is.null(n_threads)) {
  n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "16"))
}

# Run featureCounts
cat("Running featureCounts with", n_threads, "threads...\n")
counts_result <- Rsubread::featureCounts(
  bam_files,
  isPairedEnd = TRUE,
  annot.ext = saf,
  nthreads = n_threads,
  verbose = FALSE,
  minMQS = 30,
  maxMOp = 16,
  countChimericFragments = FALSE,
  allowMultiOverlap = FALSE,
  nonSplitOnly = TRUE,
  requireBothEndsMapped = TRUE,
  countMultiMappingReads = FALSE,
  primaryOnly = TRUE
)

# Convert counts to long table format
cnt_matrix <- counts_result$counts
df_counts <- data.table::as.data.table(cnt_matrix, keep.rownames = "real_bc44")
df_counts <- data.table::melt(df_counts,
  id.vars = "real_bc44",
  variable.name = "bam_path", value.name = "N"
)

# Strip directories and extensions from sample names
df_counts[, sample_id := gsub("\\.bam$", "", basename(as.character(bam_path)))]
df_counts[, bam_path := NULL]

# Apply noise filter
cat("Applying noise filter (N >= ", opt$min_count, ")...\n", sep="")
df_counts <- df_counts[N >= opt$min_count]

# Calculate total read counts and proportions per sample
df_counts[, N_tot := sum(N), by = sample_id]
df_counts[, proportion := N / N_tot]

# Load and join metadata if provided
if (!is.null(opt$metadata) && file.exists(opt$metadata)) {
  cat("Loading sample metadata from:", opt$metadata, "\n")
  meta <- data.table::fread(opt$metadata)
  if (!"sample_id" %in% names(meta)) {
    warning("Metadata file missing 'sample_id' column. Skipping metadata merge.")
    df_counts[, treatment_name := sample_id]
  } else {
    df_counts <- merge(df_counts, meta, by = "sample_id", all.x = TRUE)
    # Ensure treatment_name exists, fallback to sample_id if missing in merge
    if (!"treatment_name" %in% names(df_counts)) {
      df_counts[, treatment_name := sample_id]
    } else {
      df_counts[is.na(treatment_name), treatment_name := sample_id]
    }
  }
} else {
  cat("No metadata file provided or found. Using sample IDs as treatment names.\n")
  df_counts[, treatment_name := sample_id]
}

# Write output counts file
data.table::fwrite(df_counts, opt$output, sep = "\t")
cat("Successfully wrote counts table to:", opt$output, "(", nrow(df_counts), "rows)\n")

# Top 500 barcodes per sample for visual palette plotting
df_top_clones <- df_counts %>%
  dplyr::group_by(sample_id) %>%
  dplyr::slice_max(order_by = proportion, n = 500, with_ties = FALSE) %>%
  dplyr::ungroup()

# Set up visual color palette
set.seed(42)
top_bc_unique <- unique(df_top_clones$real_bc44)
n_colors <- length(top_bc_unique)

if (polychrome_available && n_colors > 0) {
  palette_colors <- createPalette(min(500, n_colors), c("#ff0000", "#00ff00", "#0000ff"), M = 200)
  palette_colors <- as.vector(t(matrix(palette_colors)))
} else {
  palette_colors <- sample(rainbow(max(1, min(500, n_colors)), s = 0.7, v = 0.8))
}
names(palette_colors) <- head(top_bc_unique, length(palette_colors))

# Generate distribution plot
tryCatch({
  # Order samples by treatment if metadata columns allow
  if ("treatment_name" %in% names(df_top_clones)) {
    # Check if there is an explicit order we can use, otherwise default alphabetical
    df_top_clones$treatment_name <- factor(df_top_clones$treatment_name)
  }
  
  plot_dist <- ggplot(df_top_clones, aes(
    y = proportion, x = treatment_name,
    fill = reorder(real_bc44, -proportion)
  )) +
    geom_col() +
    scale_fill_manual(values = palette_colors, na.value = "grey80") +
    theme_classic() +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      plot.title = element_text(face = "bold", size = 11)
    ) +
    labs(
      title = "Cellecta Barcode Distribution by Sample (top 500 clones)",
      x = "Experimental Sample", y = "Proportion of Reads"
    )

  ggsave(opt$plot, plot_dist, width = 8, height = 5)
  cat("Saved barcode distribution plot to:", opt$plot, "\n")
}, error = function(e) {
  warning("Distribution plotting failed (TSV dataset is still saved successfully): ", e$message)
})

cat("Feature counts step complete.\n")
