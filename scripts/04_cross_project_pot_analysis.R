#!/usr/bin/env Rscript

# ------------------------------------------------------------------------------
# 04_cross_project_pot_analysis.R
# ------------------------------------------------------------------------------
# Performs cross-project comparison of baseline reference (POT) populations.
# Computes overlaps, diversity, cumulative distributions, Jaccard indices,
# and generates summary plots (heatmaps, Venns, and drift metrics).
# ------------------------------------------------------------------------------

options(warn = -1)

# Check and load packages
required_packages <- c("optparse", "dplyr", "tidyr", "stringr", "data.table", 
                       "ggplot2", "patchwork", "scales", "purrr", "ggVennDiagram")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    options(repos = c(CRAN = "https://cloud.r-project.org/"))
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

options(warn = 0)

# Parse options
option_list <- list(
  make_option(c("-c", "--config"), type = "character", default = NULL,
              help = "Path to cross-project config CSV (columns: project,path,parser)", metavar = "file"),
  make_option(c("-o", "--out_dir"), type = "character", default = "cross_project_output",
              help = "Output directory for plots and tables [default: %default]"),
  make_option(c("-n", "--min_count"), type = "integer", default = 3,
              help = "Noise filter threshold: drop barcodes with count < min_count [default: %default]")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$config)) {
  # Let's see if we can find a default config or write a sample one
  print_help(opt_parser)
  stop("Cross-project config CSV path --config must be provided.", call. = FALSE)
}

dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Define Project Parsers
# ------------------------------------------------------------------------------

# N88 Parser (Neuroblastoma, Pool 2)
parse_N88 <- function(df) {
  ids <- unique(df$sample_id)
  tokens <- stringr::str_match(
    ids,
    "^N88_\\d+_\\d+_(Pot|UT|Cis1|Cis2|JQ1|Ezh2i|CHIR)(?:_([ABC]))?(?:_(OFF|Off))?_S\\d+\\.bam$"
  )
  data.table::data.table(
    sample_id = ids,
    cell_line = "NB_line",
    condition = ifelse(tokens[,2] == "Pot", "POT",
                       ifelse(tokens[,2] == "UT",  "UT",
                              paste0(tokens[,2], ifelse(is.na(tokens[,4]), "", "_OFF")))),
    replicate = ifelse(is.na(tokens[,3]), "A", tokens[,3])
  )
}

# P81 Parser (Hepatoblastoma, Pool 2)
parse_P81 <- function(df) {
  meta <- unique(df[, c("sample_id", "treatment_name")])
  dt_meta <- data.table::as.data.table(meta)
  dt_meta[, cell_line := "HB"]
  dt_meta[, condition := ifelse(treatment_name == "NaCl_Off", "POT", treatment_name)]
  dt_meta[, replicate := stringr::str_extract(treatment_name, "(?<=Cis)[ABCD]")]
  dt_meta[is.na(replicate), replicate := "A"]
  dt_meta[, .(sample_id, cell_line, condition, replicate)]
}

# R24 Parser (Hepatoblastoma, Pool 2 - HB303, HepG2, HuH6)
parse_R24 <- function(df) {
  meta <- unique(df[, c("sample_id", "treatment_name")])
  dt_meta <- data.table::as.data.table(meta)
  dt_meta[, cell_line := stringr::str_extract(treatment_name, "^[A-Za-z0-9]+")]
  dt_meta[, rest      := stringr::str_remove(treatment_name, "^[A-Za-z0-9]+_")]
  dt_meta[, condition := stringr::str_extract(rest, "^[A-Za-z0-9]+")]
  dt_meta[, replicate := stringr::str_extract(rest, "[ABC]$")]
  dt_meta[is.na(replicate), replicate := "A"]
  dt_meta[, .(sample_id, cell_line, condition, replicate)]
}

# T100 Parser (Hepatoblastoma, Pool 2, HB282)
parse_T100 <- function(df) {
  meta <- unique(df[, c("sample_id", "treatment_name")])
  dt_meta <- data.table::as.data.table(meta)
  dt_meta[, cell_line := "HB282"]
  dt_meta[, condition := stringr::str_extract(treatment_name, "(POT|UT|[A-Za-z0-9]+)")]
  dt_meta[, replicate := stringr::str_extract(treatment_name, "[ABC]$")]
  dt_meta[is.na(replicate), replicate := "A"]
  dt_meta[, .(sample_id, cell_line, condition, replicate)]
}

# Default generic parser fallback
parse_generic <- function(df) {
  ids <- unique(df$sample_id)
  # Check if custom columns already exist in df
  cols <- names(df)
  cell_line_val <- if ("cell_line" %in% cols) df$cell_line else "line"
  condition_val <- if ("condition" %in% cols) df$condition else ifelse(grepl("pot", tolower(ids)) | grepl("t0", tolower(ids)), "POT", "UT")
  replicate_val <- if ("replicate" %in% cols) df$replicate else "A"
  
  data.table::data.table(
    sample_id = ids,
    cell_line = cell_line_val,
    condition = condition_val,
    replicate = replicate_val
  )
}

# ------------------------------------------------------------------------------
# Load Configuration and Files
# ------------------------------------------------------------------------------
message("Reading configuration from: ", opt$config)
config_df <- read.csv(opt$config, stringsAsFactors = FALSE)

proj_list <- list()
for (i in 1:nrow(config_df)) {
  p_id <- config_df$project[i]
  p_path <- config_df$path[i]
  p_parser <- config_df$parser[i]
  
  if (!file.exists(p_path)) {
    warning("Counts file not found, skipping: ", p_path)
    next
  }
  
  message("Loading project ", p_id, " from: ", p_path)
  raw_df <- data.table::fread(p_path)
  
  # Resolve parser function
  parser_fn <- switch(p_parser,
                      "N88" = parse_N88,
                      "P81" = parse_P81,
                      "R24" = parse_R24,
                      "T100" = parse_T100,
                      parse_generic)
  
  meta_dt <- parser_fn(raw_df)
  
  # Merge metadata with counts
  merged <- merge(raw_df, meta_dt, by = "sample_id", all.x = TRUE)
  
  # Standardize column naming
  standard_cols <- c("real_bc44", "sample_id", "N", "cell_line", "condition", "replicate")
  missing_cols <- setdiff(standard_cols, names(merged))
  if (length(missing_cols) > 0) {
    stop("Parser for ", p_id, " did not produce required columns: ", paste(missing_cols, collapse = ", "))
  }
  
  proj_dt <- merged[, ..standard_cols]
  proj_dt[, project := p_id]
  
  proj_list[[p_id]] <- proj_dt
}

if (length(proj_list) == 0) {
  stop("No valid counts files loaded. Exiting.")
}

all_bc <- data.table::rbindlist(proj_list, use.names = TRUE, fill = TRUE)
all_bc[, sample_id := stringr::str_remove(sample_id, "\\.bam$")]

# Apply noise filter
rows_before <- nrow(all_bc)
all_bc <- all_bc[N >= opt$min_count]
rows_after <- nrow(all_bc)
dropped_pct <- 100 * (1 - rows_after / rows_before)
message(sprintf("Noise filter (N >= %d): kept %d of %d rows (%.1f%% dropped)",
                opt$min_count, rows_after, rows_before, dropped_pct))

# Recalculate proportions per sample within project
all_bc[, proportion := N / sum(N), by = .(project, sample_id)]

# Output Sample Inventory
inventory <- all_bc[, .(n_reads = sum(N), n_barcodes = .N),
                    by = .(project, cell_line, condition, replicate, sample_id)]
data.table::fwrite(inventory, file.path(opt$out_dir, "01_sample_inventory.csv"))

# ------------------------------------------------------------------------------
# Diversity and Bottleneck Analysis
# ------------------------------------------------------------------------------
gini_index <- function(x) {
  x <- as.numeric(sort(x))
  n <- length(x)
  if (n == 0 || sum(x) == 0) return(NA_real_)
  2 * sum(as.numeric(seq_len(n)) * x) / (n * sum(x)) - (n + 1) / n
}

diversity_sample <- function(dt) {
  p <- dt$proportion
  n <- length(p)
  ordered_p <- sort(p, decreasing = TRUE)
  cum <- cumsum(ordered_p)
  d50 <- which(cum >= 0.50)[1]
  k10 <- max(1, ceiling(0.10 * n))
  k20 <- max(1, ceiling(0.20 * n))
  data.table::data.table(
    richness      = n,
    shannon       = -sum(p * log(p + 1e-15)),
    simpson       = 1 - sum(p^2),
    gini          = gini_index(dt$N),
    d50           = d50,
    top_bc_share  = max(p, na.rm = TRUE),
    top10_share   = ifelse(length(cum) >= k10, cum[k10], 1.0),
    top20_share   = ifelse(length(cum) >= k20, cum[k20], 1.0)
  )
}

sample_div <- all_bc[, diversity_sample(.SD),
                     by = .(project, cell_line, condition, replicate, sample_id)]
data.table::fwrite(sample_div, file.path(opt$out_dir, "02_sample_diversity.csv"))

pot_div <- sample_div[condition == "POT"]
data.table::fwrite(pot_div, file.path(opt$out_dir, "03_POT_diversity.csv"))

# ------------------------------------------------------------------------------
# Plots: Clonal Dominance and Bottlenecks
# ------------------------------------------------------------------------------
lab_navy  <- "#1B2A4A"
lab_teal  <- "#2E6DA4"
lab_red   <- "#C0392B"
lab_gold  <- "#D4A017"
lab_grey  <- "#6B7280"

# Custom colors based on project names
unique_projs <- unique(config_df$project)
palette_values <- c(lab_teal, lab_gold, lab_navy, lab_red, lab_grey)
project_palette <- setNames(palette_values[1:length(unique_projs)], unique_projs)

# Cumulative Abundance Curve
cum_df <- all_bc[condition == "POT"] %>%
  dplyr::group_by(project, cell_line, sample_id) %>%
  dplyr::arrange(desc(proportion), .by_group = TRUE) %>%
  dplyr::mutate(rank = dplyr::row_number(),
                pct_rank = rank / n(),
                cum_share = cumsum(proportion),
                pot_label = paste(project, cell_line, sep = " / ")) %>%
  dplyr::ungroup()

p_cum <- ggplot(cum_df, aes(x = pct_rank, y = cum_share, colour = pot_label, group = sample_id)) +
  geom_line(size = 0.9) +
  geom_vline(xintercept = c(0.10, 0.20), linetype = "dashed", colour = lab_grey) +
  geom_abline(slope = 1, intercept = 0, colour = lab_grey, linetype = "dotted", size = 0.3) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1), breaks = c(0, 0.1, 0.2, 0.5, 1)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.2)) +
  labs(title = "POT Clonal Dominance", x = "Fraction of Ranked Barcodes", y = "Cumulative Read Share", colour = "POT Reference Group") +
  theme_bw()

ggsave(file.path(opt$out_dir, "fig_01_POT_cumulative_abundance.pdf"), p_cum, width = 8, height = 5)

# Bottleneck panel (Richness, D50, Gini, Top 1 barcode share)
pot_long_summary <- pot_div %>%
  dplyr::select(project, cell_line, sample_id, richness, d50, gini, top_bc_share) %>%
  tidyr::pivot_longer(c(richness, d50, gini, top_bc_share), names_to = "metric", values_to = "value") %>%
  dplyr::mutate(metric = factor(metric,
                         levels = c("richness", "d50", "gini", "top_bc_share"),
                         labels = c("Richness (Barcodes N >= 3)", "D50 (# Barcodes for 50% reads)",
                                    "Gini Index (0=Equal, 1=Bottleneck)", "Read Share of Top Barcode")))

p_bottleneck <- ggplot(pot_long_summary, aes(x = paste(project, cell_line, sep = "\n"), y = value, fill = project)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = project_palette) +
  facet_wrap(~ metric, scales = "free_y") +
  labs(title = "POT Reference Baseline Bottleneck Metrics", x = NULL, y = NULL) +
  theme_bw() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(opt$out_dir, "fig_02_POT_bottleneck_metrics.pdf"), p_bottleneck, width = 9, height = 6.5)

# ------------------------------------------------------------------------------
# Overlap Analysis (Top 20% Dominant Clones)
# ------------------------------------------------------------------------------
jaccard <- function(a, b) {
  if (length(a) == 0 && length(b) == 0) return(NA_real_)
  length(intersect(a, b)) / length(union(a, b))
}

top_tier_sets <- all_bc[condition == "POT"] %>%
  dplyr::group_by(project, cell_line, sample_id) %>%
  dplyr::arrange(desc(N), .by_group = TRUE) %>%
  dplyr::mutate(rank = dplyr::row_number(),
                pct_rank = rank / n()) %>%
  dplyr::ungroup()

top20_set <- top_tier_sets %>% dplyr::filter(pct_rank <= 0.20)
data.table::fwrite(top20_set, file.path(opt$out_dir, "04_POT_top20_barcodes.csv"))

# Build symmetric Jaccard matrix
keys <- sort(unique(paste(top20_set$project, top20_set$cell_line, sep = " / ")))
overlap_grid <- expand.grid(A = keys, B = keys, stringsAsFactors = FALSE)
overlap_grid$shared <- NA_integer_
overlap_grid$unionN <- NA_integer_
overlap_grid$jaccard <- NA_real_

for (i in 1:nrow(overlap_grid)) {
  a_set <- top20_set %>% dplyr::filter(paste(project, cell_line, sep = " / ") == overlap_grid$A[i]) %>% dplyr::pull(real_bc44) %>% unique()
  b_set <- top20_set %>% dplyr::filter(paste(project, cell_line, sep = " / ") == overlap_grid$B[i]) %>% dplyr::pull(real_bc44) %>% unique()
  
  overlap_grid$shared[i]  <- length(intersect(a_set, b_set))
  overlap_grid$unionN[i]  <- length(union(a_set, b_set))
  overlap_grid$jaccard[i] <- jaccard(a_set, b_set)
}

data.table::fwrite(overlap_grid, file.path(opt$out_dir, "05_POT_pairwise_overlap.csv"))

# Heatmap
plot_heat <- overlap_grid %>%
  dplyr::mutate(jaccard_plot = ifelse(A == B, NA_real_, jaccard),
                label = ifelse(A == B, "—", sprintf("%d/%d", shared, unionN)))

# Determine text contrast color dynamically
max_jac <- max(plot_heat$jaccard_plot, na.rm = TRUE)
plot_heat <- plot_heat %>%
  dplyr::mutate(text_col = ifelse(is.na(jaccard_plot), "grey30", 
                           ifelse(sqrt(jaccard_plot) > sqrt(max_jac) * 0.55, "white", "black")))

p_heat <- ggplot(plot_heat, aes(A, B, fill = jaccard_plot)) +
  geom_tile(colour = "grey50", size = 0.4) +
  geom_text(aes(label = label, colour = text_col), size = 3) +
  scale_colour_identity() +
  scale_fill_gradient(low = "white", high = lab_navy, na.value = "grey75", trans = "sqrt",
                      labels = scales::percent_format(accuracy = 0.1), name = "Jaccard") +
  coord_fixed() +
  labs(title = "POT Top 20% Barcode Overlap", subtitle = "Numbers = Shared / Union. Grey diagonal = self (masked).", x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())

ggsave(file.path(opt$out_dir, "fig_03_POT_overlap_heatmap.pdf"), p_heat, width = 7.5, height = 6.5)

# ------------------------------------------------------------------------------
# Venn Diagram
# ------------------------------------------------------------------------------
venn_sets <- top20_set %>%
  dplyr::mutate(label = paste(project, cell_line, sep = "/")) %>%
  split(~ label) %>%
  purrr::map(~ unique(.x$real_bc44))

venn_sets <- venn_sets[lengths(venn_sets) > 0]
if (length(venn_sets) >= 2 && length(venn_sets) <= 4) {
  tryCatch({
    p_venn <- ggVennDiagram(venn_sets, label_alpha = 0, label = "count") +
      scale_fill_gradient(low = "white", high = lab_teal) +
      labs(title = "POT Top 20% Barcode Overlap (Venn)") +
      theme(plot.title = element_text(face = "bold", colour = lab_navy))
      
    ggsave(file.path(opt$out_dir, "fig_04_POT_venn_top20.pdf"), p_venn, width = 7, height = 6)
  }, error = function(e) {
    warning("Venn plotting failed: ", e$message)
  })
}

# ------------------------------------------------------------------------------
# Shared Dominant Barcodes List
# ------------------------------------------------------------------------------
shared_bc <- top20_set %>%
  dplyr::mutate(group = paste(project, cell_line, sep = "/")) %>%
  dplyr::group_by(real_bc44) %>%
  dplyr::summarise(n_pots = n_distinct(sample_id),
            groups = paste(sort(unique(group)), collapse = "; "),
            mean_prop = mean(proportion),
            max_prop = max(proportion),
            .groups = "drop") %>%
  dplyr::filter(n_pots >= 2) %>%
  dplyr::arrange(desc(n_pots), desc(max_prop))

data.table::fwrite(shared_bc, file.path(opt$out_dir, "06_POT_shared_dominant_barcodes.csv"))

# ------------------------------------------------------------------------------
# POT vs UT Drift Comparison
# ------------------------------------------------------------------------------
pot_ut_pairs <- sample_div %>%
  dplyr::group_by(project, cell_line) %>%
  dplyr::summarise(has_POT = any(condition == "POT"),
            has_UT  = any(condition == "UT"),
            .groups = "drop") %>%
  dplyr::filter(has_POT & has_UT)

if (nrow(pot_ut_pairs) > 0) {
  ut_top20 <- all_bc[condition == "UT"] %>%
    dplyr::group_by(project, cell_line, sample_id, replicate) %>%
    dplyr::arrange(desc(N), .by_group = TRUE) %>%
    dplyr::mutate(pct_rank = dplyr::row_number() / n()) %>%
    dplyr::filter(pct_rank <= 0.20) %>%
    dplyr::ungroup()
  
  drift_results <- list()
  for (i in seq_len(nrow(pot_ut_pairs))) {
    p_id <- pot_ut_pairs$project[i]
    cl   <- pot_ut_pairs$cell_line[i]
    pot_set <- top20_set %>% dplyr::filter(project == p_id, cell_line == cl) %>% dplyr::pull(real_bc44) %>% unique()
    ut_rows <- ut_top20 %>% dplyr::filter(project == p_id, cell_line == cl) %>% dplyr::distinct(sample_id, replicate)
    
    for (r_i in seq_len(nrow(ut_rows))) {
      s <- ut_rows$sample_id[r_i]
      rep_lbl <- ut_rows$replicate[r_i]
      ut_set <- ut_top20 %>% dplyr::filter(sample_id == s) %>% dplyr::pull(real_bc44) %>% unique()
      drift_results[[length(drift_results) + 1]] <- data.table::data.table(
        project = p_id,
        cell_line = cl,
        ut_sample = s,
        ut_replicate = rep_lbl,
        n_POT_top20 = length(pot_set),
        n_UT_top20  = length(ut_set),
        shared      = length(intersect(pot_set, ut_set)),
        pct_of_POT_top20_recovered = length(intersect(pot_set, ut_set)) / max(1, length(pot_set)),
        jaccard     = jaccard(pot_set, ut_set)
      )
    }
  }
  
  if (length(drift_results) > 0) {
    drift_tbl <- data.table::rbindlist(drift_results)
    data.table::fwrite(drift_tbl, file.path(opt$out_dir, "07_POT_vs_UT_drift.csv"))
    
    # Plot POT vs UT drift
    drift_plot <- drift_tbl %>% dplyr::mutate(group = paste(project, cell_line, sep = " / "))
    
    p_drift <- ggplot(drift_plot, aes(x = group, y = pct_of_POT_top20_recovered, fill = project, group = ut_replicate)) +
      geom_col(position = position_dodge(width = 0.85), width = 0.75, colour = "black") +
      geom_text(aes(label = sprintf("%s", ut_replicate)), position = position_dodge(width = 0.85), vjust = -0.5, size = 3) +
      scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1.15)) +
      scale_fill_manual(values = project_palette) +
      labs(title = "POT Clonal Retention in UT Culture Endpoints", x = NULL, y = "Percentage of POT Barcodes Recovered") +
      theme_bw() +
      theme(legend.position = "none")
      
    ggsave(file.path(opt$out_dir, "fig_05_POT_vs_UT_drift.pdf"), p_drift, width = 8, height = 5)
  }
}

# ------------------------------------------------------------------------------
# Combined PI Summary Table
# ------------------------------------------------------------------------------
if (exists("drift_tbl") && nrow(drift_tbl) > 0) {
  pi_summary <- pot_div %>%
    dplyr::select(project, cell_line, sample_id, richness, d50, gini, top_bc_share, top20_share) %>%
    dplyr::left_join(
      drift_tbl %>%
        dplyr::group_by(project, cell_line) %>%
        dplyr::summarise(mean_UT_recovery = mean(pct_of_POT_top20_recovered, na.rm = TRUE),
                         n_UT_replicates  = n(),
                         .groups = "drop"),
      by = c("project", "cell_line")
    )
  data.table::fwrite(pi_summary, file.path(opt$out_dir, "08_PI_summary_table.csv"))
}

message("Cross-project comparison complete. Outputs saved in: ", opt$out_dir)
