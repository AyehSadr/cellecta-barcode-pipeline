#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# 03_clonal_dynamics.R
# ------------------------------------------------------------------------------
# Downstream analysis script: Diversity, Cumulative rank-abundance, Clonal
# reduction vs POT, Replicate Venns, Clone categorization, and visualizations.
# ------------------------------------------------------------------------------

options(warn = -1)

# Check and load packages
required_packages <- c("optparse", "dplyr", "tidyr", "data.table", "ggplot2", 
                       "scales", "vegan", "ggVennDiagram", "forcats", "patchwork")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    options(repos = c(CRAN = "https://cloud.r-project.org/"))
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

# Load ggalluvial if available
ggalluvial_available <- require("ggalluvial", quietly = TRUE)
if (!ggalluvial_available) {
  tryCatch({
    install.packages("ggalluvial")
    library(ggalluvial)
    ggalluvial_available <- TRUE
  }, error = function(e) {
    warning("ggalluvial package not found. Alluvial plotting will be skipped.")
  })
}

polychrome_available <- require("Polychrome", quietly = TRUE)

options(warn = 0)

# Parse options
option_list <- list(
  make_option(c("-c", "--counts"), type = "character", default = NULL,
              help = "Path to counts TSV file (output of 02_feature_counts.R)", metavar = "file"),
  make_option(c("-m", "--metadata"), type = "character", default = NULL,
              help = "Path to sample metadata CSV file", metavar = "file"),
  make_option(c("-o", "--out_dir"), type = "character", default = "clonal_dynamics_output",
              help = "Output directory for plots and tables [default: %default]"),
  make_option(c("-r", "--min_reads"), type = "integer", default = 3,
              help = "Minimum reads threshold to consider a barcode present [default: %default]"),
  make_option(c("-n", "--top_n"), type = "integer", default = 25,
              help = "Number of top clones to show in tracking plots [default: %default]")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$counts) || is.null(opt$metadata)) {
  print_help(opt_parser)
  stop("Both --counts and --metadata parameters must be provided.", call. = FALSE)
}

dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. Load Data and Metadata
# ------------------------------------------------------------------------------
message("Loading counts and metadata...")
df <- as.data.frame(data.table::fread(opt$counts))
meta <- as.data.frame(data.table::fread(opt$metadata))

# Clean sample IDs and join
df$sample_id <- sub("\\.bam$", "", basename(as.character(df$sample_id)))
meta$sample_id <- as.character(meta$sample_id)

# Perform metadata join (preserving columns if already merged in 02_feature_counts.R)
df <- df %>%
  dplyr::select(real_bc44, sample_id, N, N_tot, proportion) %>%
  dplyr::left_join(meta, by = "sample_id")

# Ensure critical columns exist or create defaults
if (!"treatment_name" %in% names(df)) df$treatment_name <- df$sample_id
if (!"condition" %in% names(df)) df$condition <- df$treatment_name
if (!"replicate" %in% names(df)) df$replicate <- "A"
if (!"is_pot" %in% names(df)) {
  df$is_pot <- df$condition == "POT" | df$treatment_name == "POT"
}
if (!"is_recovery" %in% names(df)) {
  df$is_recovery <- grepl("recovery", tolower(df$condition)) | grepl("recovery", tolower(df$treatment_name))
}

# Ensure logical types for indicators
df$is_pot <- as.logical(df$is_pot)
df$is_recovery <- as.logical(df$is_recovery)

# Percentage column for P81 capability
df <- df %>% dplyr::mutate(barcode_percentage = proportion * 100)

# Write annotated full barcode output
data.table::fwrite(df, file.path(opt$out_dir, "annotated_barcodes_full.csv"))

# Quick counts check
all_barcodes <- unique(df$real_bc44)
message("Total unique barcodes in dataset: ", length(all_barcodes))

# ------------------------------------------------------------------------------
# 2. Shannon Diversity and Richness
# ------------------------------------------------------------------------------
message("Calculating diversity metrics...")
diversity_summary <- df %>%
  dplyr::group_by(sample_id, treatment_name, condition, replicate) %>%
  dplyr::summarise(
    shannon  = (-1) * sum(proportion * log(proportion + 1e-15), na.rm = TRUE),
    richness = dplyr::n_distinct(real_bc44),
    .groups  = "drop"
  )

data.table::fwrite(diversity_summary, file.path(opt$out_dir, "diversity_metrics.tsv"), sep = "\t")

# Plot Shannon Diversity
plot_shannon <- ggplot(diversity_summary, aes(x = reorder(treatment_name, shannon), y = shannon, fill = condition)) +
  geom_bar(stat = "identity", colour = "black", alpha = 0.8) +
  theme_bw() +
  labs(title = "Shannon Diversity Index Across Samples", x = "Sample", y = "Shannon Index") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

ggsave(file.path(opt$out_dir, "shannon_diversity.pdf"), plot_shannon, width = 7, height = 5)

# Plot Richness (Complexity)
plot_richness <- ggplot(diversity_summary, aes(x = reorder(treatment_name, -richness), y = richness, fill = condition)) +
  geom_bar(stat = "identity", colour = "black", alpha = 0.8) +
  theme_bw() +
  labs(title = "Barcode Richness (Unique Clones) Across Samples", x = "Sample", y = "Number of Clones") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

ggsave(file.path(opt$out_dir, "barcode_richness.pdf"), plot_richness, width = 7, height = 5)

# Run t-test between replicated conditions if possible
conditions_with_reps <- diversity_summary %>%
  dplyr::group_by(condition) %>%
  dplyr::summarise(n = n()) %>%
  dplyr::filter(n >= 2) %>%
  dplyr::pull(condition)

if (length(conditions_with_reps) >= 2) {
  # Perform pairwise comparison if we have at least two replicated groups
  pairs <- combn(conditions_with_reps, 2, simplify = FALSE)
  t_results <- list()
  for (p in pairs) {
    grpA <- diversity_summary$shannon[diversity_summary$condition == p[1]]
    grpB <- diversity_summary$shannon[diversity_summary$condition == p[2]]
    tt <- t.test(grpA, grpB)
    t_results[[paste(p, collapse="_vs_")]] <- data.frame(
      GroupA = p[1], GroupB = p[2], p_value = tt$p.value, stringsAsFactors = FALSE
    )
  }
  t_df <- do.call(rbind, t_results)
  data.table::fwrite(t_df, file.path(opt$out_dir, "diversity_t_tests.csv"))
  message("Performed diversity t-tests between replicated conditions.")
}

# ------------------------------------------------------------------------------
# 3. Cumulative Rank Frequency Plot
# ------------------------------------------------------------------------------
message("Generating cumulative rank-frequency curves...")
cum_freq <- df %>%
  dplyr::group_by(treatment_name, real_bc44) %>%
  dplyr::summarise(abundance = sum(N), .groups = "drop") %>%
  dplyr::group_by(treatment_name) %>%
  dplyr::arrange(desc(abundance)) %>%
  dplyr::mutate(
    cumulative_prop = cumsum(abundance) / sum(abundance),
    rank = dplyr::row_number()
  ) %>%
  dplyr::ungroup()

plot_cum <- ggplot(cum_freq, aes(x = rank, y = cumulative_prop, colour = treatment_name)) +
  geom_line(size = 0.8) +
  scale_x_log10(labels = trans_format("log10", math_format(10^.x))) +
  theme_bw() +
  labs(title = "Cumulative Clone Frequency Rank Curves", x = "Clone Rank (Log Scale)", y = "Cumulative Proportion") +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(opt$out_dir, "cumulative_frequency.pdf"), plot_cum, width = 7, height = 5)

# ------------------------------------------------------------------------------
# 4. POT-anchored Clonal Reduction (only if POT sample exists)
# ------------------------------------------------------------------------------
pot_samples <- unique(df$treatment_name[df$is_pot])

if (length(pot_samples) > 0) {
  message("Performing POT-anchored analysis...")
  
  # Fetch all barcodes present in POT
  POT.barcodes <- unique(df$real_bc44[df$is_pot & df$N >= opt$min_reads])
  
  if (length(POT.barcodes) > 0) {
    # Filter dataset for POT barcodes
    filtered.df <- df %>% dplyr::filter(real_bc44 %in% POT.barcodes)
    n_pot <- length(POT.barcodes)
    
    # Calculate clonal reduction
    reduction.df <- filtered.df %>%
      dplyr::group_by(treatment_name, condition) %>%
      dplyr::summarise(barcodes_remaining = dplyr::n_distinct(real_bc44), .groups = "drop") %>%
      dplyr::mutate(
        representation = barcodes_remaining / n_pot * 100,
        reduction = 100 - representation
      )
    
    data.table::fwrite(reduction.df, file.path(opt$out_dir, "clonal_reduction.tsv"), sep = "\t")
    
    # Plot clonal reduction
    plot_reduction <- ggplot(reduction.df, aes(x = treatment_name, y = reduction, fill = condition)) +
      geom_col(colour = "black", alpha = 0.8) +
      geom_text(aes(label = paste0(round(reduction, 1), "%")), vjust = -0.3, size = 3) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      theme_bw() +
      labs(title = "Clonal Reduction Relative to POT Reference", x = "Sample", y = "Clonal Reduction (%)") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(file.path(opt$out_dir, "clonal_reduction.pdf"), plot_reduction, width = 7, height = 5)
    
    # Palette creation for POT clones
    set.seed(12)
    n_pot_clones <- length(POT.barcodes)
    if (polychrome_available && n_pot_clones > 0) {
      P_clones <- createPalette(min(1000, n_pot_clones), c("#ff0000", "#00ff00", "#0000ff"))
      P_clones <- as.vector(t(matrix(P_clones)))
    } else {
      P_clones <- sample(rainbow(max(1, min(1000, n_pot_clones)), s = 0.7, v = 0.8))
    }
    names(P_clones) <- head(POT.barcodes, length(P_clones))
    
    # Stacked bar plot of POT barcodes
    plot_stack <- filtered.df %>%
      ggplot(aes(x = treatment_name, y = barcode_percentage, fill = reorder(real_bc44, barcode_percentage))) +
      geom_bar(stat = "summary", fun = "sum", position = "stack") +
      scale_fill_manual(values = P_clones, na.value = "grey80") +
      theme_bw() +
      labs(title = "Barcode Representation (POT-filtered)", x = "", y = "Cellecta Barcode (%)") +
      theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
      
    ggsave(file.path(opt$out_dir, "barcode_representation.pdf"), plot_stack, width = 8, height = 6)
    
    # Top POT clones Bubble Plot
    POT_sorted <- filtered.df %>%
      dplyr::filter(is_pot) %>%
      dplyr::arrange(desc(barcode_percentage)) %>%
      dplyr::distinct(real_bc44) %>%
      dplyr::pull(real_bc44)
    
    top_pot_list <- head(POT_sorted, opt$top_n)
    
    plot_bubble <- filtered.df %>%
      dplyr::filter(real_bc44 %in% top_pot_list) %>%
      dplyr::mutate(real_bc44 = factor(real_bc44, levels = rev(POT_sorted))) %>%
      ggplot(aes(x = treatment_name, y = real_bc44, size = N, colour = real_bc44)) +
      geom_point(alpha = 0.7) +
      scale_colour_manual(values = P_clones, na.value = "grey50") +
      scale_size_continuous(range = c(1, 10), name = "Read Count") +
      guides(colour = "none") +
      theme_bw() +
      labs(title = paste("Top", opt$top_n, "POT Clones Tracked Across Samples"), x = "", y = "Cellecta Clone ID") +
      theme(
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom"
      )
      
    ggsave(file.path(opt$out_dir, "top_clones_bubble.pdf"), plot_bubble, width = 8, height = 7)
  }
}

# ------------------------------------------------------------------------------
# 5. Replicate-level Venn Diagrams
# ------------------------------------------------------------------------------
message("Generating replicate overlap diagrams...")
replicated_conds <- df %>%
  dplyr::group_by(condition) %>%
  dplyr::summarise(reps = dplyr::n_distinct(replicate)) %>%
  dplyr::filter(reps >= 2 & reps <= 4) %>% # VennDiagram supports 2-4 lists easily
  dplyr::pull(condition)

for (cond in replicated_conds) {
  replicate_list <- df %>%
    dplyr::filter(condition == cond & N >= opt$min_reads) %>%
    dplyr::group_by(replicate) %>%
    dplyr::summarise(bcs = list(unique(real_bc44)))
  
  venn_data <- setNames(replicate_list$bcs, replicate_list$replicate)
  
  tryCatch({
    plot_venn <- ggVennDiagram(venn_data, label_alpha = 0) +
      scale_fill_gradient(low = "white", high = "#3F51B5") +
      labs(title = paste("Common Barcodes: Replicates of", cond))
      
    ggsave(file.path(opt$out_dir, paste0("venn_", cond, "_replicates.pdf")), plot_venn, width = 6, height = 5)
  }, error = function(e) {
    warning("Could not generate Venn diagram for ", cond, ": ", e$message)
  })
}

# ------------------------------------------------------------------------------
# 6. Clone Categorization & Concordance (Anchor on POT and Recovery)
# ------------------------------------------------------------------------------
if (length(pot_samples) > 0) {
  message("Categorizing clones with replicate concordance...")
  
  # Function to get barcodes present in >= 2/3 replicates of a condition
  concordant_barcodes <- function(cond_label, min_frac = 0.6) {
    sub <- df %>% dplyr::filter(condition == cond_label, N >= opt$min_reads)
    if (nrow(sub) == 0) return(character(0))
    
    n_total_reps <- dplyr::n_distinct(df$replicate[df$condition == cond_label])
    min_reps <- max(1, ceiling(n_total_reps * min_frac))
    
    sub %>%
      dplyr::group_by(real_bc44) %>%
      dplyr::summarise(n_reps = dplyr::n_distinct(replicate), .groups = "drop") %>%
      dplyr::filter(n_reps >= min_reps) %>%
      dplyr::pull(real_bc44)
  }
  
  bc_pot_all <- unique(df$real_bc44[df$is_pot & df$N >= opt$min_reads])
  
  # Identify baseline/untreated control barcodes (excluding POT itself)
  ut_conditions <- unique(df$condition[!df$is_pot & !df$is_recovery & !grepl("treatment", tolower(df$condition))])
  bc_ut_all <- character(0)
  if (length(ut_conditions) > 0) {
    bc_ut_all <- unique(df$real_bc44[df$condition %in% ut_conditions & df$N >= opt$min_reads])
  }
  
  # Identify treatment/resistant/drug-tolerant conditions
  treat_conditions <- unique(df$condition[!df$is_pot & !df$is_recovery & !(df$condition %in% ut_conditions)])
  bc_treat_concordant <- character(0)
  if (length(treat_conditions) > 0) {
    bc_treat_concordant <- unique(unlist(lapply(treat_conditions, concordant_barcodes)))
  }
  
  # Identify recovery conditions
  rec_conditions <- unique(df$condition[df$is_recovery])
  bc_rec_concordant <- character(0)
  if (length(rec_conditions) > 0) {
    bc_rec_concordant <- unique(unlist(lapply(rec_conditions, concordant_barcodes)))
  }
  
  # Build clone classification table
  all_bcs_above_threshold <- unique(df$real_bc44[df$N >= opt$min_reads])
  
  categories <- tibble::tibble(real_bc44 = all_bcs_above_threshold) %>%
    dplyr::mutate(
      in_POT       = real_bc44 %in% bc_pot_all,
      in_UT        = real_bc44 %in% bc_ut_all,
      in_Treatment = real_bc44 %in% bc_treat_concordant,
      in_Recovery  = real_bc44 %in% bc_rec_concordant
    ) %>%
    dplyr::mutate(category = dplyr::case_when(
      in_POT & in_Treatment & in_Recovery ~ "persistent (POT -> Tx -> Recovery)",
      in_POT & in_UT & !in_Treatment & in_Recovery ~ "DTP-like (absent Tx, returns in Recovery)",
      in_POT & in_Treatment & !in_Recovery ~ "Tx-only survivor (lost during recovery)",
      in_POT & in_UT & !in_Treatment & !in_Recovery ~ "lost after UT (drift survivor only)",
      in_POT & !in_UT & !in_Treatment & !in_Recovery ~ "POT-only (lost to drift)",
      in_POT & !in_Treatment & in_Recovery ~ "emerges in Recovery (POT -> Recovery)",
      !in_POT & in_Recovery ~ "emerging in Recovery (not in POT)",
      !in_POT & in_Treatment ~ "emerging under Treatment (not in POT)",
      !in_POT & in_UT ~ "UT-only (not in POT)",
      TRUE ~ "other"
    ))
  
  data.table::fwrite(categories, file.path(opt$out_dir, "clone_categories.tsv"), sep = "\t")
  
  # Print Summary Table
  cat("\n--- Clone Category Summary ---\n")
  print(categories %>% dplyr::count(category) %>% dplyr::arrange(desc(n)))
}

# ------------------------------------------------------------------------------
# 7. Alluvial Diagram of Clonal Trajectories
# ------------------------------------------------------------------------------
if (ggalluvial_available && length(pot_samples) > 0) {
  message("Generating alluvial flow diagrams...")
  
  # Resolve stages dynamically
  stages <- c()
  if (any(df$is_pot)) stages <- c(stages, "POT")
  
  ut_conds <- unique(df$condition[!df$is_pot & !df$is_recovery & !grepl("treatment", tolower(df$condition))])
  if (length(ut_conds) > 0) stages <- c(stages, "UT")
  
  tx_conds <- unique(df$condition[!df$is_pot & !df$is_recovery & !(df$condition %in% ut_conds)])
  if (length(tx_conds) > 0) stages <- c(stages, "Treatment")
  
  rec_conds <- unique(df$condition[df$is_recovery])
  if (length(rec_conds) > 0) stages <- c(stages, "Recovery")
  
  # Build a summary frame of mean proportions per barcode across these stages
  stages_data <- list()
  if ("POT" %in% stages) {
    stages_data$POT <- df %>% dplyr::filter(is_pot) %>%
      dplyr::group_by(real_bc44) %>%
      dplyr::summarise(proportion = mean(proportion, na.rm = TRUE)) %>%
      dplyr::mutate(stage = "POT")
  }
  if ("UT" %in% stages) {
    stages_data$UT <- df %>% dplyr::filter(condition %in% ut_conds) %>%
      dplyr::group_by(real_bc44) %>%
      dplyr::summarise(proportion = mean(proportion, na.rm = TRUE)) %>%
      dplyr::mutate(stage = "UT")
  }
  if ("Treatment" %in% stages) {
    stages_data$Treatment <- df %>% dplyr::filter(condition %in% tx_conds) %>%
      dplyr::group_by(real_bc44) %>%
      dplyr::summarise(proportion = mean(proportion, na.rm = TRUE)) %>%
      dplyr::mutate(stage = "Treatment")
  }
  if ("Recovery" %in% stages) {
    stages_data$Recovery <- df %>% dplyr::filter(is_recovery) %>%
      dplyr::group_by(real_bc44) %>%
      dplyr::summarise(proportion = mean(proportion, na.rm = TRUE)) %>%
      dplyr::mutate(stage = "Recovery")
  }
  
  if (length(stages_data) >= 2) {
    alluvial_df <- dplyr::bind_rows(stages_data)
    alluvial_df$stage <- factor(alluvial_df$stage, levels = stages)
    
    # Filter for top 100 clones by max proportion to prevent plot cluttering
    top_alluvial_bcs <- alluvial_df %>%
      dplyr::group_by(real_bc44) %>%
      dplyr::summarise(m = max(proportion), .groups = "drop") %>%
      dplyr::slice_max(order_by = m, n = 100, with_ties = FALSE) %>%
      dplyr::pull(real_bc44)
    
    alluvial_df_plot <- alluvial_df %>% dplyr::filter(real_bc44 %in% top_alluvial_bcs)
    
    plot_alluvial <- ggplot(alluvial_df_plot, aes(
      x = stage, stratum = real_bc44, alluvium = real_bc44,
      y = proportion, fill = real_bc44
    )) +
      geom_flow(alpha = 0.5, aes(fill = real_bc44)) +
      geom_stratum(alpha = 0.8, colour = "grey80") +
      theme_bw() +
      labs(title = "Clonal Trajectories Across Stages (Top 100 Clones)", x = "Stage", y = "Mean Proportion") +
      theme(legend.position = "none", panel.grid = element_blank())
      
    ggsave(file.path(opt$out_dir, "clonal_alluvial_trajectories.pdf"), plot_alluvial, width = 8, height = 6)
  }
}

message("Clonal dynamics step completed successfully.")
