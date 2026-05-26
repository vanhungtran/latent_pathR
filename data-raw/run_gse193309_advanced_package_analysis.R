suppressPackageStartupMessages({
  library(pkgload)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

pkg_src <- "C:/Users/tranh/OneDrive/Latent_pathR"
pkgload::load_all(pkg_src, export_all = FALSE, quiet = TRUE)

out_dir <- file.path(pkg_src, "outputs", "advanced")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

time_levels <- c("BL", "Month 3", "Month 6", "Month 9", "Month 12")
group_levels <- c("CTL", "NL", "LS")
time_num_map <- stats::setNames(c(0, 3, 6, 9, 12), time_levels)

counts <- readRDS(file.path(pkg_src, "data-raw", "GSE193309_count_matrix.rds"))
meta_raw <- readRDS(file.path(pkg_src, "data-raw", "GSE193309_metadata.rds"))

meta <- build_metadata_table(meta_raw)
common_samples <- intersect(colnames(counts), meta$sample)
counts <- counts[, common_samples, drop = FALSE]
meta <- meta[match(common_samples, meta$sample), , drop = FALSE]

expr <- normalize_gene_ids(counts, from_type = "ENTREZID", to_type = "SYMBOL")
gene_sets <- filter_gene_sets(get_gene_sets("all62"), expr, min_genes = 5, min_coverage = 0.3)
scores <- score_gene_sets(expr, gene_sets, is_counts = TRUE, min_genes = 5, verbose = FALSE)

scores_meta <- scores %>%
  left_join(meta, by = "sample") %>%
  filter(!is.na(group), !is.na(time_bin))

props <- compute_pathway_proportions(
  scores_meta,
  preserve_cols = c("subject", "group", "time_bin")
) %>%
  left_join(meta %>% select(sample, months_from_bl), by = "sample") %>%
  filter(!is.na(group), !is.na(time_bin)) %>%
  mutate(time_num = unname(time_num_map[as.character(time_bin)]))

score_wide <- scores_meta %>%
  group_by(subject, group, time_bin, pathway) %>%
  summarise(score = mean(score, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    row_id = paste(subject, group, time_bin, sep = "||"),
    time_num = unname(time_num_map[as.character(time_bin)])
  ) %>%
  pivot_wider(names_from = pathway, values_from = score)

k_stats <- select_k(score_wide, k_range = 2:8, nstart = 25, seed = 193309)
best_k <- if (all(is.na(k_stats$silhouette))) 3L else max(k_stats$k[which.max(k_stats$silhouette)], 3L)
latent <- discover_latent_states(score_wide, k = best_k, nstart = 100, seed = 193309)

pathway_annotations <- get_pathway_categories(unique(scores_meta$pathway)) %>%
  left_join(
    assign_pathways_to_latent_states(latent$state_profiles) %>%
      transmute(pathway, latent_short = latent_state, state_z),
    by = "pathway"
  ) %>%
  mutate(
    latent_short = tidyr::replace_na(latent_short, "Unassigned"),
    state_z = tidyr::replace_na(state_z, 0)
  )

pathway_levels <- setdiff(colnames(score_wide),
                          c("row_id", "subject", "group", "time_bin", "time_num"))
transition_pairs <- make_transition_pairs(
  score_wide,
  pathway_levels = pathway_levels,
  time_levels = time_levels
)

sparse_fit <- fit_sparse_var(
  transition_pairs,
  pathway_levels = pathway_levels,
  alpha = 0.75,
  nlambda = 100,
  standardize = TRUE,
  lambda_rule = "lambda.1se"
)

stability <- bootstrap_edge_stability(
  transition_pairs,
  pathway_levels = pathway_levels,
  n_boot = 100,
  alpha = 0.75,
  stability_threshold = 0.5,
  base_fit = sparse_fit,
  standardize = TRUE,
  seed = 193309
)

traj <- compute_latent_trajectory(score_wide, n_components = 4)

cost_mat <- outer(pathway_levels, pathway_levels, Vectorize(function(a, b) {
  row_a <- pathway_annotations[pathway_annotations$pathway == a, , drop = FALSE]
  row_b <- pathway_annotations[pathway_annotations$pathway == b, , drop = FALSE]
  if (a == b) {
    return(0)
  }

  cost <- 1
  if (nrow(row_a) > 0 && nrow(row_b) > 0 && row_a$category == row_b$category) {
    cost <- min(cost, 0.25)
  }
  if (nrow(row_a) > 0 && nrow(row_b) > 0 && row_a$latent_short == row_b$latent_short) {
    cost <- min(cost, 0.35)
  }
  if (nrow(row_a) > 0 && nrow(row_b) > 0 && row_a$category != row_b$category) {
    cost <- min(cost, 0.75)
  }
  cost
}))
rownames(cost_mat) <- pathway_levels
colnames(cost_mat) <- pathway_levels

ot <- compute_longitudinal_ot_flows(
  props,
  time_levels = time_levels,
  group_levels = group_levels,
  cost_matrix = cost_mat,
  epsilon = 0.08,
  min_flow = 0
)
category_flow <- summarize_ot_category_flows(ot, pathway_annotations, min_flow = 0.005)

p_sparse_net <- plot_bootstrap_sparse_network(stability, pathway_annotations = pathway_annotations)
p_sparse_heat <- plot_bootstrap_stability_heatmap(stability, top_n = 25)
p_traj <- plot_centroid_trajectory_map(traj, pc_x = 1, pc_y = 2, show_subjects = TRUE)
p_load <- plot_loading_biplot(traj$pca, traj$pathway_cols, n_loadings = 25, pc_x = 1, pc_y = 2)
p_ot_cost <- plot_ot_cost_bars(ot, cost_col = "ot_cost")
p_ot_cat <- plot_ot_category_alluvial(category_flow)

ggsave(file.path(out_dir, "advanced_sparse_bootstrap_network.png"),
       p_sparse_net, width = 15, height = 11, dpi = 300)
ggsave(file.path(out_dir, "advanced_sparse_bootstrap_heatmap.png"),
       p_sparse_heat, width = 12, height = 10, dpi = 300)
ggsave(file.path(out_dir, "advanced_latent_centroid_trajectories.png"),
       p_traj, width = 10, height = 8, dpi = 300)
ggsave(file.path(out_dir, "advanced_latent_loading_biplot.png"),
       p_load, width = 9, height = 7, dpi = 300)
ggsave(file.path(out_dir, "advanced_ot_cost_bars.png"),
       p_ot_cost, width = 10, height = 5, dpi = 300)
if (!is.null(p_ot_cat)) {
  ggsave(file.path(out_dir, "advanced_ot_category_alluvial.png"),
         p_ot_cat, width = 18, height = 10, dpi = 300)
}

if (requireNamespace("patchwork", quietly = TRUE) && !is.null(p_ot_cat)) {
  dashboard <- (p_sparse_net | p_traj) / (p_ot_cost | p_ot_cat)
  ggsave(file.path(out_dir, "advanced_dynamic_dashboard.png"),
         dashboard, width = 20, height = 18, dpi = 300)
}

write.table(
  sparse_fit$lambda_summary,
  file.path(out_dir, "advanced_sparse_var_lambda_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  stability$all_edges,
  file.path(out_dir, "advanced_sparse_var_bootstrap_stability.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  traj$scores,
  file.path(out_dir, "advanced_latent_trajectory_scores.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  ot$summary,
  file.path(out_dir, "advanced_ot_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  category_flow,
  file.path(out_dir, "advanced_ot_category_flow.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

summary_tbl <- data.frame(
  selected_k = best_k,
  n_profiles = nrow(score_wide),
  n_transition_pairs = nrow(transition_pairs),
  n_sparse_edges = nrow(sparse_fit$edges),
  n_stable_edges = nrow(stability$stable_edges),
  pc1_variance = traj$var_explained[1],
  pc2_variance = traj$var_explained[2],
  max_ot_cost = max(ot$summary$ot_cost, na.rm = TRUE)
)
write.table(
  summary_tbl,
  file.path(out_dir, "advanced_dynamic_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

cat("\nSaved advanced outputs to:\n", out_dir, "\n", sep = "")
print(summary_tbl)
