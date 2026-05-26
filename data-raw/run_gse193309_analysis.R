# Full latentPathR example with GSE193309 atopic dermatitis data

pkg_src <- "C:/Users/tranh/OneDrive/Latent_pathR"
pkgload::load_all(pkg_src, export_all = FALSE, quiet = TRUE)

library(dplyr)
library(ggplot2)

out_dir <- file.path(pkg_src, "outputs")
dir.create(out_dir, showWarnings = FALSE)
data_dir <- file.path(pkg_src, "data-raw")

cat("latentPathR version:", as.character(packageVersion("latentPathR")), "\n\n")

# ---- 1. Load data ------------------------------------------------------
cat("=== 1. Loading data ===\n")
counts   <- readRDS(file.path(data_dir, "GSE193309_count_matrix.rds"))
meta_raw <- readRDS(file.path(data_dir, "GSE193309_metadata.rds"))
cat("Count matrix:", nrow(counts), "genes x", ncol(counts), "samples\n")

# ---- 2. Build metadata -------------------------------------------------
cat("\n=== 2. Building metadata table ===\n")
meta <- build_metadata_table(
  meta_raw,
  sample_col    = "geo_accession",
  subject_col   = "subject_id",
  skin_type_col = "skin_type",
  date_col      = "visit_date",
  easi_col      = "easi",
  scorad_col    = "scorad"
)
cat("Metadata rows:", nrow(meta), "\n")
cat("Groups:\n");    print(table(meta$group))
cat("Time bins:\n"); print(table(meta$time_bin, useNA = "ifany"))
cat("Subjects:", length(unique(meta$subject)), "\n")

# ---- 3. Align & normalize gene IDs ------------------------------------
cat("\n=== 3. Normalizing Entrez IDs to gene symbols ===\n")
common_samples <- intersect(colnames(counts), meta$sample)
counts <- counts[, common_samples]
meta   <- meta[meta$sample %in% common_samples, ]
cat("Aligned:", ncol(counts), "samples\n")

expr <- normalize_gene_ids(counts, from_type = "ENTREZID", to_type = "SYMBOL")
cat("Gene symbols (first 10):", paste(head(rownames(expr), 10), collapse = ", "), "\n")

# ---- 4. Load & filter gene sets ----------------------------------------
cat("\n=== 4. Loading gene sets ===\n")
all_sets  <- get_gene_sets("all62")
filt_sets <- filter_gene_sets(all_sets, expr, min_genes = 5, min_coverage = 0.3)
cat("Gene sets after filtering:", length(filt_sets), "\n")

# ---- 5. Score pathways --------------------------------------------------
cat("\n=== 5. Scoring pathways ===\n")
scores <- score_gene_sets(expr = expr, gene_sets = filt_sets,
                           is_counts = TRUE, min_genes = 5, verbose = FALSE)
cat("Scores:", nrow(scores), "rows,", ncol(scores), "cols\n")

# ---- 6. Merge metadata -------------------------------------------------
cat("\n=== 6. Merging scores with metadata ===\n")
scores_meta <- scores %>%
  left_join(meta, by = "sample") %>%
  filter(!is.na(group), !is.na(time_bin))
cat("Rows after merge:", nrow(scores_meta),
    "| Pathways:", length(unique(scores_meta$pathway)), "\n")

time_levels  <- c("BL", "Month 3", "Month 6", "Month 9", "Month 12")
group_levels <- c("CTL", "NL", "LS")

# ---- 7. Compute proportions --------------------------------------------
cat("\n=== 7. Computing pathway proportions ===\n")
props_raw <- compute_pathway_proportions(scores_meta, shift_quantile = 0.025)
# rejoin metadata (compute_pathway_proportions only keeps sample/pathway/score/proportion)
props <- props_raw %>%
  left_join(meta %>% select(sample, subject, group, time_bin, months_from_bl),
            by = "sample") %>%
  filter(!is.na(group), !is.na(time_bin))
cat("Proportion rows:", nrow(props), "\n")

# ---- 8. Plots: spaghetti (patchwork) -----------------------------------
cat("\n=== 8. Generating plots ===\n")

top_paths <- scores_meta %>%
  group_by(pathway) %>%
  summarise(v = var(score, na.rm = TRUE), .groups = "drop") %>%
  slice_max(v, n = 6) %>%
  pull(pathway)

if (requireNamespace("patchwork", quietly = TRUE)) {
  plots_list <- lapply(top_paths, \(pw) plot_gsva_spaghetti(scores_meta, pw))
  p1 <- patchwork::wrap_plots(plots_list, ncol = 3) +
    patchwork::plot_annotation(title = "Top 6 pathways by variance")
} else {
  p1 <- plot_gsva_spaghetti(scores_meta, top_paths[1])
}
ggsave(file.path(out_dir, "01_spaghetti_top6.png"), p1, width = 15, height = 8, dpi = 150)
cat("  Saved 01_spaghetti_top6.png\n")

p2 <- plot_proportion_bars(props, n_facets = 12)
ggsave(file.path(out_dir, "02_proportion_bars.png"), p2, width = 14, height = 7, dpi = 150)
cat("  Saved 02_proportion_bars.png\n")

# ---- 9. Latent state discovery -----------------------------------------
cat("\n=== 9. Discovering latent states ===\n")
score_wide <- scores_meta %>%
  select(sample, subject, group, time_bin, pathway, score) %>%
  tidyr::pivot_wider(names_from = pathway, values_from = score,
                     values_fn = mean)

k_result <- select_k(score_wide, k_range = 2:8, nstart = 25, seed = 193309)
best_k <- if (all(is.na(k_result$silhouette))) {
  3L
} else {
  max(k_result$k[which.max(k_result$silhouette)], 3L)
}
cat("Selected k:", best_k, "\n")

latent <- discover_latent_states(score_wide, k = best_k, nstart = 100,
                                  seed = 193309)
cat("State counts:\n"); print(table(latent$latent_assignments$latent_state))

# ---- 10. Markov transitions --------------------------------------------
cat("\n=== 10. Markov transition analysis ===\n")
dominant <- props %>%
  group_by(sample, subject, group, time_bin) %>%
  slice_max(order_by = proportion, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  rename(dominant_pathway = pathway)

markov <- build_markov_transitions(dominant,
                                    time_levels  = time_levels,
                                    group_levels = group_levels)
cat("Persistence by group:\n")
print(markov$summary_by_group[, c("group", "n_transitions", "persistence", "switching")])

p3 <- plot_transition_area(markov$summary_by_group_interval)
ggsave(file.path(out_dir, "03_transition_area.png"), p3, width = 10, height = 5, dpi = 150)
cat("  Saved 03_transition_area.png\n")

p_net <- plot_dominant_alluvial(dominant, time_levels = time_levels)
if (!is.null(p_net)) {
  ggsave(file.path(out_dir, "03b_dominant_alluvial.png"), p_net, width = 12, height = 6, dpi = 150)
  cat("  Saved 03b_dominant_alluvial.png\n")
}

perm_ls_nl  <- permutation_test_markov(markov$transition_df, "LS", "NL",  n_perm = 500)
perm_ls_ctl <- permutation_test_markov(markov$transition_df, "LS", "CTL", n_perm = 500)
cat("\nPermutation tests:\n")
print(rbind(perm_ls_nl, perm_ls_ctl))

# ---- 11. Ridge transition model ----------------------------------------
cat("\n=== 11. Ridge transition model ===\n")
pathway_cols <- setdiff(colnames(score_wide),
                        c("sample", "subject", "group", "time_bin"))
trans_pairs  <- make_transition_pairs(score_wide, pathway_levels = pathway_cols,
                                       time_levels = time_levels)
cat("Transition pairs:", nrow(trans_pairs), "\n")

ridge <- fit_ridge_transition(trans_pairs, pathway_levels = pathway_cols, lambda = 5)
cat("Overall R2:", round(ridge$overall_r2, 3), "\n")
cat("Top transitions:\n")
coef_sorted <- ridge$coef_long[order(abs(ridge$coef_long$coefficient), decreasing = TRUE), ]
print(head(coef_sorted, 10))

p4 <- plot_transition_network(ridge$coefficients, threshold = 0.05, n_edges = 40)
ggsave(file.path(out_dir, "04_ridge_network.png"), p4, width = 10, height = 10, dpi = 150)
cat("  Saved 04_ridge_network.png\n")

# ---- 12. Mixed-effects models ------------------------------------------
cat("\n=== 12. Mixed-effects longitudinal models ===\n")
scores_meta2 <- scores_meta %>%
  mutate(time_num = months_from_bl)

lme_res <- fit_pathway_lme(
  scores_meta2,
  formula = score ~ time_num * group + (1 | subject)
)
sig <- lme_res %>% filter(p_adj < 0.1) %>% arrange(p_adj)
cat("Significant pathways (FDR < 0.1):", nrow(sig), "\n")
if (nrow(sig)) print(head(sig[, c("pathway", "term", "estimate", "p_value", "p_adj")], 15))

# ---- 13. TV distribution shift ------------------------------------------
cat("\n=== 13. Total variation distribution shift ===\n")
tv_shifts <- compute_tv_distribution_shift(props,
                                            time_levels  = time_levels,
                                            group_levels = group_levels)
cat("TV shift results:\n"); print(tv_shifts)

p5 <- plot_ot_alluvial(tv_shifts)
if (!is.null(p5)) {
  ggsave(file.path(out_dir, "05_tv_shift.png"), p5, width = 10, height = 6, dpi = 150)
  cat("  Saved 05_tv_shift.png\n")
}

cat("\n=== DONE ===\n")
cat("Outputs saved to:", out_dir, "\n")
cat(paste(list.files(out_dir), collapse = "\n"), "\n")
