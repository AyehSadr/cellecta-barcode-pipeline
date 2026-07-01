#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# 00_bwa_index_generation.R
# ------------------------------------------------------------------------------
# Consolidates and automates barcode combinatorial library creation,
# FASTA generation, SAF creation, and optional BWA indexing.
# ------------------------------------------------------------------------------

# Set CRAN mirror
options(repos = c(CRAN = "https://cloud.r-project.org/"))

# Check dependencies
required_packages <- c("optparse", "readxl", "data.table")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

# Parse options
option_list <- list(
  make_option(c("-a", "--bc14"), type = "character", default = NULL,
              help = "Path to Excel or CSV file containing BC14 barcodes", metavar = "file"),
  make_option(c("-b", "--bc30"), type = "character", default = NULL,
              help = "Path to Excel or CSV file containing BC30 barcodes", metavar = "file"),
  make_option(c("-l", "--linker"), type = "character", default = "TGCTCAGGTAGCCTCACCTCC",
              help = "Linker sequence between BC14 and BC30 [default: %default]"),
  make_option(c("-p", "--prefix"), type = "character", default = "ACCGAACGCAACGCACGCA",
              help = "Adapter prefix sequence [default: %default]"),
  make_option(c("-s", "--suffix"), type = "character", default = "TGGTGCAGCTGGAGCAGGTCGTCTGTCGTGGTAGTGAAGTGGTATCTGGTGAGTACTGTCGTGGTTCGGGTCGGTCGTGGTCGT",
              help = "Adapter suffix sequence [default: %default]"),
  make_option(c("-o", "--out_dir"), type = "character", default = "bwa_index",
              help = "Output directory for the reference and index files [default: %default]"),
  make_option(c("-n", "--name"), type = "character", default = "cellecta_ref",
              help = "Name prefix for FASTA, SAF and index files [default: %default]"),
  make_option(c("-i", "--index"), action = "store_true", default = FALSE,
              help = "Run BWA index automatically after FASTA creation")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$bc14) || is.null(opt$bc30)) {
  print_help(opt_parser)
  stop("Both --bc14 and --bc30 files must be provided.", call. = FALSE)
}

dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

# Helper function to read Excel or CSV
read_barcode_file <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xls", "xlsx")) {
    df <- as.data.frame(readxl::read_excel(path))
  } else if (ext == "csv") {
    df <- as.data.frame(data.table::fread(path))
  } else {
    stop(paste("Unsupported file format:", ext))
  }
  
  # Try to find a Sequence column
  seq_col <- grep("sequence", tolower(names(df)))
  if (length(seq_col) > 0) {
    return(as.character(df[[seq_col[1]]]))
  }
  
  # Fallback: find any column that has DNA sequence-like text
  for (i in 1:ncol(df)) {
    vals <- as.character(df[[i]])
    if (any(grepl("^[ACTGN]+$", vals, ignore.case = TRUE))) {
      return(vals[grepl("^[ACTGN]+$", vals, ignore.case = TRUE)])
    }
  }
  
  stop(paste("Could not automatically locate sequence column in", path))
}

message("Reading BC14 barcodes...")
bc14_seqs <- read_barcode_file(opt$bc14)
message("Found ", length(bc14_seqs), " BC14 sequences.")

message("Reading BC30 barcodes...")
bc30_seqs <- read_barcode_file(opt$bc30)
message("Found ", length(bc30_seqs), " BC30 sequences.")

# Generate combinations directly to the library file to save memory
library_csv <- file.path(opt$out_dir, paste0(opt$name, "_library.csv"))
fasta_file  <- file.path(opt$out_dir, paste0(opt$name, ".fasta"))
saf_file    <- file.path(opt$out_dir, paste0(opt$name, "_saf.tsv"))

message("Writing combinations and generating FASTA + SAF files...")
con_fasta <- file(fasta_file, open = "w")
con_saf   <- file(saf_file, open = "w")

# Write SAF header
writeLines("GeneID\tChr\tStart\tEnd\tStrand", con_saf)

barcode_counter <- 1
for (b14 in bc14_seqs) {
  # Construct barcode sequences
  combined_bcs <- paste0(b14, opt$linker, bc30_seqs)
  
  for (seq in combined_bcs) {
    name <- paste0("barcode_", barcode_counter)
    full_seq <- paste0(opt$prefix, seq, opt$suffix)
    
    # Write to FASTA
    writeLines(paste0(">", name), con_fasta)
    writeLines(full_seq, con_fasta)
    
    # Write to SAF: we map the entire sequence length
    writeLines(paste0(name, "\t", name, "\t1\t", nchar(full_seq), "\t+"), con_saf)
    
    barcode_counter <- barcode_counter + 1
  }
}

close(con_fasta)
close(con_saf)
message("FASTA reference generated at: ", fasta_file)
message("SAF reference generated at: ", saf_file)
message("Total barcodes in library: ", barcode_counter - 1)

# Run BWA index if requested
if (opt$index) {
  message("Attempting to run BWA index...")
  cmd <- paste("bwa index", shQuote(fasta_file))
  exit_code <- system(cmd)
  if (exit_code == 0) {
    message("BWA indexing completed successfully.")
  } else {
    warning("BWA indexing failed or 'bwa' command was not found. Please index the FASTA manually.")
  }
}

message("Index generation step complete.")
