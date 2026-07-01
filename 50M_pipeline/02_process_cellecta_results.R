#!/usr/bin/env Rscript

# Process Cellecta 50M Barcode Results for R68 Samples

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(data.table)
})

# Use current working directory (already set by calling shell script)
# setwd("/data/scratch/DMP/DUDMP/PAEDCANC/asadr/barcode_50M_analysis")

cat("========================================\n")
cat("Cellecta Results Processing\n")
cat("========================================\n\n")

# ============================================
# Read all result files
# ============================================

cat("Step 1: Reading result files...\n")

result_files <- list.files("results", 
                          pattern = "_barcode_counts\\.tsv$", 
                          full.names = TRUE)

cat("Found", length(result_files), "result files\n\n")

if (length(result_files) == 0) {
    stop("ERROR: No result files found in results/")
}

# Read and combine
all_counts <- data.frame()

for (file in result_files) {
    sample_name <- gsub("_barcode_counts\\.tsv$", "", basename(file))
    
    cat("  Reading:", sample_name, "...")
    
    tryCatch({
        data <- read.delim(file, header = TRUE, stringsAsFactors = FALSE)
        
        # Transform to long format
        if (ncol(data) > 1) {
            data_long <- data %>%
                pivot_longer(cols = -1, 
                           names_to = "variable", 
                           values_to = "count") %>%
                rename(barcode_id = 1) %>%
                mutate(sample_id = sample_name) %>%
                filter(count > 0)
            
            all_counts <- bind_rows(all_counts, data_long)
            cat(" ✓\n")
        }
    }, error = function(e) {
        cat(" ✗ Error:", e$message, "\n")
    })
}

cat("\nTotal observations:", nrow(all_counts), "\n\n")

# ============================================
# Calculate statistics
# ============================================

cat("Step 2: Calculating statistics...\n")

# Filter low-count barcodes
all_counts <- all_counts %>%
    filter(count >= 3)

cat("  After filtering (count >= 3):", nrow(all_counts), "observations\n")

# Calculate proportions
all_counts <- all_counts %>%
    group_by(sample_id) %>%
    mutate(
        total_reads = sum(count),
        proportion = count / total_reads
    ) %>%
    ungroup()

# Summary statistics
summary_stats <- all_counts %>%
    group_by(sample_id) %>%
    summarise(
        total_reads = first(total_reads),
        unique_barcodes = n_distinct(barcode_id),
        shannon_diversity = -sum(proportion * log(proportion)),
        simpson_diversity = 1 - sum(proportion^2),
        top_barcode_pct = max(proportion) * 100,
        top10_pct = sum(sort(proportion, decreasing = TRUE)[1:min(10, n())]) * 100,
        .groups = "drop"
    ) %>%
    arrange(sample_id)

print(summary_stats)
cat("\n")

# Overall statistics
cat("Overall Statistics:\n")
cat("  Total samples:", n_distinct(all_counts$sample_id), "\n")
cat("  Total reads:", format(sum(summary_stats$total_reads), big.mark = ","), "\n")
cat("  Total unique barcodes detected:", format(n_distinct(all_counts$barcode_id), big.mark = ","), "\n")
cat("  Mean barcodes per sample:", round(mean(summary_stats$unique_barcodes)), "\n")
cat("  Median barcodes per sample:", round(median(summary_stats$unique_barcodes)), "\n")
cat("\n")

# ============================================
# Save results
# ============================================

cat("Step 3: Saving results...\n")

# Save combined data
fwrite(all_counts, "reports/all_samples_barcode_counts.csv")
cat("  ✓ reports/all_samples_barcode_counts.csv\n")

# Save summary
write.csv(summary_stats, "reports/summary_statistics.csv", row.names = FALSE)
cat("  ✓ reports/summary_statistics.csv\n")

# ============================================
# Generate plots
# ============================================

cat("\nStep 4: Generating plots...\n")

# Plot 1: Unique barcodes per sample
p1 <- ggplot(summary_stats, aes(x = reorder(sample_id, unique_barcodes), 
                                 y = unique_barcodes)) +
    geom_col(fill = "steelblue") +
    geom_text(aes(label = format(unique_barcodes, big.mark = ",")), 
              hjust = -0.1, size = 3) +
    coord_flip() +
    theme_minimal() +
    labs(
        title = "Unique Barcodes Detected per Sample",
        subtitle = "50M CloneTracker XP Library (count >= 3)",
        x = "Sample",
        y = "Number of Unique Barcodes"
    ) +
    theme(
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10)
    )

ggsave("reports/01_unique_barcodes_per_sample.pdf", p1, width = 10, height = 6)
cat("  ✓ reports/01_unique_barcodes_per_sample.pdf\n")

# Plot 2: Total reads per sample
p2 <- ggplot(summary_stats, aes(x = reorder(sample_id, total_reads), 
                                 y = total_reads/1e6)) +
    geom_col(fill = "darkgreen") +
    geom_text(aes(label = sprintf("%.1fM", total_reads/1e6)), 
              hjust = -0.1, size = 3) +
    coord_flip() +
    theme_minimal() +
    labs(
        title = "Total Aligned Reads per Sample",
        x = "Sample",
        y = "Millions of Reads"
    ) +
    theme(plot.title = element_text(face = "bold", size = 14))

ggsave("reports/02_total_reads_per_sample.pdf", p2, width = 10, height = 6)
cat("  ✓ reports/02_total_reads_per_sample.pdf\n")

# Plot 3: Shannon diversity
p3 <- ggplot(summary_stats, aes(x = reorder(sample_id, shannon_diversity), 
                                 y = shannon_diversity)) +
    geom_col(fill = "purple") +
    geom_text(aes(label = sprintf("%.2f", shannon_diversity)), 
              hjust = -0.1, size = 3) +
    coord_flip() +
    theme_minimal() +
    labs(
        title = "Shannon Diversity Index",
        subtitle = "Higher values indicate more even barcode distribution",
        x = "Sample",
        y = "Shannon Diversity"
    ) +
    theme(
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10)
    )

ggsave("reports/03_shannon_diversity.pdf", p3, width = 10, height = 6)
cat("  ✓ reports/03_shannon_diversity.pdf\n")

# Plot 4: Barcode distribution (top 100)
top_barcodes <- all_counts %>%
    group_by(sample_id) %>%
    arrange(desc(count)) %>%
    slice(1:100) %>%
    mutate(rank = row_number())

p4 <- ggplot(top_barcodes, aes(x = rank, y = count, color = sample_id)) +
    geom_line(size = 1) +
    scale_y_log10() +
    theme_minimal() +
    labs(
        title = "Barcode Abundance Distribution (Top 100)",
        x = "Barcode Rank",
        y = "Read Count (log scale)",
        color = "Sample"
    ) +
    theme(
        plot.title = element_text(face = "bold", size = 14),
        legend.position = "right"
    )

ggsave("reports/04_barcode_distribution.pdf", p4, width = 12, height = 6)
cat("  ✓ reports/04_barcode_distribution.pdf\n")

cat("\n========================================\n")
cat("Processing Complete!\n")
cat("========================================\n")
cat("\nAll results saved in reports/\n")

