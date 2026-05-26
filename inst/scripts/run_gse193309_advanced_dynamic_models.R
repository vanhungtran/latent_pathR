suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(glmnet)
  library(igraph)
  library(ggraph)
  library(ggrepel)
  library(ggforce)
  library(ggalluvial)
  library(here)
  library(scales)
  library(viridis)
  library(patchwork)
})

fig_dir <- here::here("data", "figures", "gse193309")
dyn_dir <- file.path(fig_dir, "dynamic_models_all62")
ann_dir <- file.path(dyn_dir, "annotations")
out_dir <- file.path(dyn_dir, "advanced_dynamics")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

score_file <- file.path(fig_dir, "GSE193309_gsva_scores_long.tsv")
prop_file <- file.path(fig_dir, "GSE193309_pathway_proportions_long.tsv")
category_file <- file.path(ann_dir, "GSE193309_pathway_category_map_all62.tsv")
latent_assign_file <- file.path(dyn_dir, "latent_ridge_network", "GSE193309_ridge_network_node_latent_assignments.tsv")

required <- c(score_file, prop_file, category_file)
missing <- required[!file.exists(required)]
if (length(missing) > 0) stop("Missing required files:\n", paste(missing, collapse = "\n"))

time_levels <- c("BL", "Month 3", "Month 6", "Month 9", "Month 12")
interval_levels <- paste(head(time_levels, -1), tail(time_levels, -1), sep = " -> ")
time_num_map <- setNames(c(0, 3, 6, 9, 12), time_levels)
group_levels <- c("CTL", "NL", "LS")

score_df <- read.delim(score_file, check.names = FALSE) %>%
  mutate(
    score = suppressWarnings(as.numeric(score)),
    time_bin = factor(time_bin, levels = time_levels),
    time_num = unname(time_num_map[as.character(time_bin)]),
    group = factor(group, levels = group_levels)
  ) %>%
  filter(!is.na(score), !is.na(time_bin), !is.na(group), !is.na(subject))

prop_df <- read.delim(prop_file, check.names = FALSE) %>%
  mutate(
    proportion = suppressWarnings(as.numeric(proportion)),
    time_bin = factor(time_bin, levels = time_levels),
    time_num = unname(time_num_map[as.character(time_bin)]),
    group = factor(group, levels = group_levels)
  ) %>%
  filter(!is.na(proportion), !is.na(time_bin), !is.na(group), !is.na(subject))

pathway_map <- read.delim(category_file, check.names = FALSE)
pathway_levels <- sort(unique(score_df$pathway))

if (file.exists(latent_assign_file)) {
  latent_assign <- read.delim(latent_assign_file, check.names = FALSE) %>%
    transmute(pathway = pathway, latent_short = latent_short)
} else {
  latent_assign <- data.frame(pathway = pathway_levels, latent_short = "Unassigned")
}

pathway_annot <- data.frame(pathway = pathway_levels) %>%
  left_join(pathway_map, by = "pathway") %>%
  left_join(latent_assign, by = "pathway") %>%
  mutate(
    category = replace_na(category, "Other"),
    latent_short = replace_na(latent_short, "Unassigned")
  )

score_subject <- score_df %>%
  group_by(subject, group, time_bin, time_num, pathway) %>%
  summarise(score = mean(score, na.rm = TRUE), .groups = "drop")

prop_subject <- prop_df %>%
  group_by(subject, group, time_bin, time_num, pathway) %>%
  summarise(proportion = mean(proportion, na.rm = TRUE), .groups = "drop")

score_wide <- score_subject %>%
  mutate(row_id = paste(subject, group, time_bin, sep = "||")) %>%
  select(row_id, subject, group, time_bin, time_num, pathway, score) %>%
  pivot_wider(names_from = pathway, values_from = score)

prop_wide <- prop_subject %>%
  mutate(row_id = paste(subject, group, time_bin, sep = "||")) %>%
  select(row_id, subject, group, time_bin, time_num, pathway, proportion) %>%
  pivot_wider(names_from = pathway, values_from = proportion)

make_pairs <- function(wide_df, value_cols) {
  bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
    from_tp <- time_levels[i]
    to_tp <- time_levels[i + 1]
    x <- wide_df %>%
      filter(time_bin == from_tp) %>%
      select(subject, group, all_of(value_cols)) %>%
      rename_with(~ paste0("from__", .x), all_of(value_cols))
    y <- wide_df %>%
      filter(time_bin == to_tp) %>%
      select(subject, group, all_of(value_cols)) %>%
      rename_with(~ paste0("to__", .x), all_of(value_cols))
    inner_join(x, y, by = c("subject", "group")) %>%
      mutate(interval = paste(from_tp, to_tp, sep = " -> "), .before = 1)
  }))
}

transition_pairs <- make_pairs(score_wide, pathway_levels) %>%
  mutate(group = factor(group, levels = group_levels),
         interval = factor(interval, levels = interval_levels))

from_cols <- paste0("from__", pathway_levels)
to_cols <- paste0("to__", pathway_levels)
X_raw <- as.matrix(transition_pairs[, from_cols])
Y_raw <- as.matrix(transition_pairs[, to_cols])
colnames(X_raw) <- pathway_levels
colnames(Y_raw) <- pathway_levels

scale_matrix <- function(mat) {
  center <- colMeans(mat, na.rm = TRUE)
  scale <- apply(mat, 2, sd, na.rm = TRUE)
  scale[is.na(scale) | scale == 0] <- 1
  list(x = sweep(sweep(mat, 2, center, "-"), 2, scale, "/"), center = center, scale = scale)
}
Xs <- scale_matrix(X_raw)
Ys <- scale_matrix(Y_raw)
X <- Xs$x
Y <- Ys$x

message("Model A: bootstrap-stable sparse VAR / dynamic Bayesian-style network")

set.seed(193309)
alpha <- 0.75
nfolds <- min(10, nrow(X))
target_models <- vector("list", length(pathway_levels))
names(target_models) <- pathway_levels
coef_mat <- matrix(0, nrow = length(pathway_levels), ncol = length(pathway_levels),
                   dimnames = list(pathway_levels, pathway_levels))
lambda_tbl <- data.frame()

for (target in pathway_levels) {
  y <- Y[, target]
  fit <- tryCatch(
    cv.glmnet(X, y, alpha = alpha, nfolds = nfolds, standardize = FALSE, intercept = TRUE),
    error = function(e) NULL
  )
  if (is.null(fit)) next
  target_models[[target]] <- fit
  lambda_use <- fit$lambda.1se
  co <- as.matrix(coef(fit, s = lambda_use))
  beta <- co[setdiff(rownames(co), "(Intercept)"), 1]
  coef_mat[names(beta), target] <- beta
  pred <- as.numeric(predict(fit, newx = X, s = lambda_use))
  r2 <- 1 - sum((y - pred)^2) / sum((y - mean(y))^2)
  lambda_tbl <- bind_rows(lambda_tbl, data.frame(
    target_pathway = target,
    lambda_min = fit$lambda.min,
    lambda_1se = fit$lambda.1se,
    nonzero_edges = sum(beta != 0),
    r2_training = r2
  ))
}

edge_lasso <- as.data.frame(coef_mat) %>%
  tibble::rownames_to_column("from_pathway") %>%
  pivot_longer(-from_pathway, names_to = "to_pathway", values_to = "coefficient") %>%
  filter(coefficient != 0) %>%
  mutate(abs_coefficient = abs(coefficient), sign = ifelse(coefficient > 0, "positive", "negative")) %>%
  arrange(desc(abs_coefficient))

write.table(lambda_tbl,
            file.path(out_dir, "GSE193309_advanced_sparse_var_target_model_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

boot_n <- 100L
selection_counts <- matrix(0L, nrow = length(pathway_levels), ncol = length(pathway_levels),
                           dimnames = list(pathway_levels, pathway_levels))

for (b in seq_len(boot_n)) {
  idx <- sample(seq_len(nrow(X)), replace = TRUE)
  Xb <- X[idx, , drop = FALSE]
  Yb <- Y[idx, , drop = FALSE]
  for (target in pathway_levels) {
    lambda_use <- lambda_tbl$lambda_1se[match(target, lambda_tbl$target_pathway)]
    if (length(lambda_use) == 0 || is.na(lambda_use)) next
    fit_b <- tryCatch(
      glmnet(Xb, Yb[, target], alpha = alpha, lambda = lambda_use, standardize = FALSE, intercept = TRUE),
      error = function(e) NULL
    )
    if (is.null(fit_b)) next
    co <- as.matrix(coef(fit_b))
    beta <- co[setdiff(rownames(co), "(Intercept)"), 1]
    selection_counts[names(beta)[beta != 0], target] <- selection_counts[names(beta)[beta != 0], target] + 1L
  }
}

stability_long <- as.data.frame(selection_counts / boot_n) %>%
  tibble::rownames_to_column("from_pathway") %>%
  pivot_longer(-from_pathway, names_to = "to_pathway", values_to = "selection_probability") %>%
  left_join(edge_lasso, by = c("from_pathway", "to_pathway")) %>%
  mutate(
    coefficient = replace_na(coefficient, 0),
    abs_coefficient = abs(coefficient),
    sign = ifelse(coefficient >= 0, "positive", "negative")
  ) %>%
  arrange(desc(selection_probability), desc(abs_coefficient))

write.table(stability_long,
            file.path(out_dir, "GSE193309_advanced_sparse_var_bootstrap_stability_all62.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

stable_edges <- stability_long %>%
  filter(selection_probability >= 0.5, coefficient != 0) %>%
  arrange(desc(selection_probability), desc(abs_coefficient))
if (nrow(stable_edges) < 20) {
  stable_edges <- stability_long %>%
    filter(coefficient != 0) %>%
    arrange(desc(selection_probability), desc(abs_coefficient)) %>%
    slice_head(n = min(60, n()))
}

edge_plot_n <- min(70L, nrow(stable_edges))
edge_plot <- stable_edges %>%
  slice_head(n = edge_plot_n) %>%
  transmute(
    from = from_pathway,
    to = to_pathway,
    coefficient,
    abs_coefficient,
    sign,
    selection_probability
  ) %>%
  left_join(pathway_annot %>% select(from = pathway, from_category = category, from_latent = latent_short), by = "from") %>%
  left_join(pathway_annot %>% select(to = pathway, to_category = category, to_latent = latent_short), by = "to") %>%
  mutate(edge_class = ifelse(from_latent == to_latent, "within latent class", "between latent classes"))

nodes <- tibble(name = sort(unique(c(edge_plot$from, edge_plot$to)))) %>%
  left_join(pathway_annot, by = c("name" = "pathway"))
graph <- graph_from_data_frame(edge_plot, vertices = nodes, directed = TRUE)
E(graph)$abs_coefficient <- edge_plot$abs_coefficient
E(graph)$sign <- edge_plot$sign
E(graph)$selection_probability <- edge_plot$selection_probability
E(graph)$edge_class <- edge_plot$edge_class
V(graph)$latent_short <- ifelse(is.na(V(graph)$latent_short), "Unassigned", V(graph)$latent_short)
V(graph)$category <- ifelse(is.na(V(graph)$category), "Other", V(graph)$category)
V(graph)$degree_total <- degree(graph, mode = "all")

set.seed(193309)
layout_obj <- create_layout(graph, layout = "stress")
layout_obj$latent_short <- factor(layout_obj$latent_short)
layout_tbl <- as_tibble(layout_obj)
centroids <- layout_tbl %>%
  group_by(latent_short) %>%
  summarise(x = mean(x), y = mean(y), .groups = "drop")

p_sparse_net <- ggraph(layout_obj) +
  geom_mark_hull(
    data = layout_tbl,
    aes(x = x, y = y, group = latent_short, fill = latent_short),
    alpha = 0.10,
    expand = unit(3, "mm"),
    show.legend = FALSE
  ) +
  geom_edge_link(
    aes(edge_width = selection_probability, edge_color = sign, edge_linetype = edge_class),
    arrow = arrow(length = unit(2.2, "mm")),
    start_cap = circle(1.5, "mm"),
    end_cap = circle(2.6, "mm"),
    alpha = 0.75
  ) +
  geom_node_point(aes(fill = latent_short, size = degree_total), shape = 21, color = "grey15", stroke = 0.35) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3, max.overlaps = Inf) +
  geom_label_repel(
    data = centroids,
    aes(x = x, y = y, label = latent_short, fill = latent_short),
    inherit.aes = FALSE,
    size = 3.3,
    fontface = "bold",
    alpha = 0.85,
    label.size = 0.2,
    show.legend = FALSE
  ) +
  scale_fill_viridis_d(option = "D", end = 0.9, name = "Latent class") +
  scale_edge_color_manual(values = c(positive = "#B2182B", negative = "#2166AC")) +
  scale_edge_linetype_manual(values = c(`within latent class` = "solid", `between latent classes` = "22")) +
  scale_edge_width(range = c(0.3, 2.2), name = "Bootstrap\nselection") +
  scale_size(range = c(3, 7), name = "Degree") +
  labs(
    title = "Bootstrap-stable sparse dynamic pathway network",
    subtitle = "Elastic-net VAR: pathway(t) -> pathway(t+1), nodes colored by latent class",
    edge_color = "Coefficient sign",
    edge_linetype = "Edge class"
  ) +
  theme_void(base_size = 11)

ggsave(file.path(out_dir, "GSE193309_advanced_sparse_var_bootstrap_network.png"),
       p_sparse_net, width = 15, height = 11, dpi = 300)

top_nodes <- sort(unique(c(edge_plot$from, edge_plot$to)))
p_sparse_heat <- stability_long %>%
  filter(from_pathway %in% top_nodes, to_pathway %in% top_nodes) %>%
  mutate(
    from_pathway = factor(from_pathway, levels = rev(top_nodes)),
    to_pathway = factor(to_pathway, levels = top_nodes)
  ) %>%
  ggplot(aes(x = to_pathway, y = from_pathway, fill = selection_probability)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_viridis_c(option = "C", limits = c(0, 1), labels = percent_format()) +
  labs(
    x = "Next pathway",
    y = "Current pathway",
    fill = "Bootstrap\nselection",
    title = "Sparse VAR edge stability heatmap",
    subtitle = "Pathways appearing in the bootstrap-stable network"
  ) +
  theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_advanced_sparse_var_bootstrap_heatmap.png"),
       p_sparse_heat, width = 12, height = 10, dpi = 300)

message("Model B: latent-space trajectory maps")

profile_mat <- as.matrix(score_wide[, pathway_levels])
rownames(profile_mat) <- score_wide$row_id
pca <- prcomp(profile_mat, center = TRUE, scale. = TRUE)
var_exp <- (pca$sdev^2) / sum(pca$sdev^2)

pca_df <- as.data.frame(pca$x[, 1:4, drop = FALSE]) %>%
  tibble::rownames_to_column("row_id") %>%
  left_join(score_wide %>% select(row_id, subject, group, time_bin, time_num), by = "row_id") %>%
  mutate(group = factor(group, levels = group_levels),
         time_bin = factor(time_bin, levels = time_levels))

write.table(pca_df,
            file.path(out_dir, "GSE193309_advanced_latent_space_pca_coordinates.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

loadings <- as.data.frame(pca$rotation[, 1:4, drop = FALSE]) %>%
  tibble::rownames_to_column("pathway") %>%
  left_join(pathway_annot, by = "pathway")
write.table(loadings,
            file.path(out_dir, "GSE193309_advanced_latent_space_pca_loadings.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

centroid_traj <- pca_df %>%
  group_by(group, time_bin, time_num) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2), PC3 = mean(PC3), .groups = "drop") %>%
  arrange(group, time_num) %>%
  group_by(group) %>%
  mutate(next_PC1 = lead(PC1), next_PC2 = lead(PC2)) %>%
  ungroup()

p_pca_subject <- ggplot(pca_df, aes(x = PC1, y = PC2)) +
  geom_path(aes(group = subject, color = group), alpha = 0.35, linewidth = 0.35) +
  geom_point(aes(fill = group, shape = time_bin), color = "grey20", size = 2.1, alpha = 0.8) +
  geom_segment(
    data = centroid_traj %>% filter(!is.na(next_PC1)),
    aes(x = PC1, y = PC2, xend = next_PC1, yend = next_PC2, color = group),
    arrow = arrow(length = unit(3, "mm")),
    linewidth = 1.2,
    inherit.aes = FALSE
  ) +
  geom_label_repel(
    data = centroid_traj,
    aes(x = PC1, y = PC2, label = time_bin, color = group),
    inherit.aes = FALSE,
    size = 3,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c(CTL = "grey35", NL = "#1b9e77", LS = "#d95f02")) +
  scale_fill_manual(values = c(CTL = "grey75", NL = "#66c2a5", LS = "#fc8d62")) +
  labs(
    x = sprintf("PC1 (%.1f%%)", 100 * var_exp[1]),
    y = sprintf("PC2 (%.1f%%)", 100 * var_exp[2]),
    title = "Latent-space pathway trajectories",
    subtitle = "Subject trajectories plus group centroid arrows across time"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank())

ggsave(file.path(out_dir, "GSE193309_advanced_latent_space_subject_trajectories.png"),
       p_pca_subject, width = 10, height = 8, dpi = 300)

p_pca_centroid <- ggplot(centroid_traj, aes(x = PC1, y = PC2, color = group)) +
  geom_path(aes(group = group), linewidth = 1.3, arrow = arrow(length = unit(3, "mm"))) +
  geom_point(aes(size = time_num), alpha = 0.9) +
  geom_label_repel(aes(label = time_bin), size = 3.2, show.legend = FALSE) +
  scale_color_manual(values = c(CTL = "grey35", NL = "#1b9e77", LS = "#d95f02")) +
  scale_size(range = c(2.5, 6), guide = "none") +
  labs(
    x = sprintf("PC1 (%.1f%%)", 100 * var_exp[1]),
    y = sprintf("PC2 (%.1f%%)", 100 * var_exp[2]),
    title = "Group-level dynamic trajectory map",
    subtitle = "Centroid movement through the 62-pathway latent space"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())

ggsave(file.path(out_dir, "GSE193309_advanced_latent_space_centroid_arrows.png"),
       p_pca_centroid, width = 8, height = 7, dpi = 300)

top_loading <- loadings %>%
  mutate(abs_PC1 = abs(PC1), abs_PC2 = abs(PC2), importance = abs_PC1 + abs_PC2) %>%
  arrange(desc(importance)) %>%
  slice_head(n = 25)

p_loading <- top_loading %>%
  ggplot(aes(x = PC1, y = PC2, color = category, label = pathway)) +
  geom_hline(yintercept = 0, color = "grey75") +
  geom_vline(xintercept = 0, color = "grey75") +
  geom_point(size = 2.8) +
  geom_text_repel(size = 3, max.overlaps = Inf) +
  scale_color_viridis_d(option = "D", end = 0.9) +
  labs(
    x = "PC1 loading",
    y = "PC2 loading",
    color = "Category",
    title = "Pathways shaping the latent trajectory space",
    subtitle = "Top PC1/PC2 loading contributors"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank())

ggsave(file.path(out_dir, "GSE193309_advanced_latent_space_loading_biplot.png"),
       p_loading, width = 9, height = 7, dpi = 300)

message("Model C: biology-aware optimal transport")

cost_category <- outer(pathway_levels, pathway_levels, Vectorize(function(a, b) {
  ca <- pathway_annot$category[match(a, pathway_annot$pathway)]
  cb <- pathway_annot$category[match(b, pathway_annot$pathway)]
  la <- pathway_annot$latent_short[match(a, pathway_annot$pathway)]
  lb <- pathway_annot$latent_short[match(b, pathway_annot$pathway)]
  if (a == b) return(0)
  cost <- 1
  if (!is.na(ca) && !is.na(cb) && ca == cb) cost <- min(cost, 0.25)
  if (!is.na(la) && !is.na(lb) && la == lb) cost <- min(cost, 0.35)
  if (!is.na(ca) && !is.na(cb) && ca != cb) cost <- min(cost, 0.75)
  cost
}))
rownames(cost_category) <- pathway_levels
colnames(cost_category) <- pathway_levels

sinkhorn_transport <- function(p, q, cost, epsilon = 0.08, max_iter = 2000, tol = 1e-9) {
  p <- p / sum(p)
  q <- q / sum(q)
  K <- exp(-cost / epsilon)
  K[K < .Machine$double.xmin] <- .Machine$double.xmin
  u <- rep(1, length(p))
  v <- rep(1, length(q))
  for (i in seq_len(max_iter)) {
    u_old <- u
    u <- p / as.numeric(K %*% v)
    v <- q / as.numeric(t(K) %*% u)
    if (max(abs(u - u_old), na.rm = TRUE) < tol) break
  }
  plan <- (u * K) * rep(v, each = length(u))
  dimnames(plan) <- dimnames(cost)
  plan
}

mean_prop <- prop_subject %>%
  group_by(group, time_bin, pathway) %>%
  summarise(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop") %>%
  complete(group, time_bin, pathway = pathway_levels, fill = list(mean_prop = 0)) %>%
  group_by(group, time_bin) %>%
  mutate(mean_prop = mean_prop / sum(mean_prop, na.rm = TRUE)) %>%
  ungroup()

flow_list <- list()
summary_list <- list()
for (g in group_levels) {
  for (i in seq_len(length(time_levels) - 1)) {
    from_tp <- time_levels[i]
    to_tp <- time_levels[i + 1]
    p <- mean_prop %>%
      filter(group == g, time_bin == from_tp) %>%
      arrange(match(pathway, pathway_levels)) %>%
      pull(mean_prop)
    q <- mean_prop %>%
      filter(group == g, time_bin == to_tp) %>%
      arrange(match(pathway, pathway_levels)) %>%
      pull(mean_prop)
    plan <- sinkhorn_transport(p + 1e-8, q + 1e-8, cost_category)
    flow <- as.data.frame(plan) %>%
      tibble::rownames_to_column("from_pathway") %>%
      pivot_longer(-from_pathway, names_to = "to_pathway", values_to = "flow") %>%
      mutate(group = g, interval = paste(from_tp, to_tp, sep = " -> "))
    flow_list[[paste(g, from_tp, to_tp)]] <- flow
    summary_list[[paste(g, from_tp, to_tp)]] <- data.frame(
      group = g,
      interval = paste(from_tp, to_tp, sep = " -> "),
      biology_aware_ot_cost = sum(plan * cost_category),
      entropy = -sum(plan[plan > 0] * log(plan[plan > 0]))
    )
  }
}

ot_flow <- bind_rows(flow_list) %>%
  mutate(group = factor(group, levels = group_levels),
         interval = factor(interval, levels = interval_levels)) %>%
  left_join(pathway_annot %>% select(from_pathway = pathway, from_category = category, from_latent = latent_short), by = "from_pathway") %>%
  left_join(pathway_annot %>% select(to_pathway = pathway, to_category = category, to_latent = latent_short), by = "to_pathway")
ot_summary <- bind_rows(summary_list) %>%
  mutate(group = factor(group, levels = group_levels),
         interval = factor(interval, levels = interval_levels))

write.table(ot_flow,
            file.path(out_dir, "GSE193309_advanced_biology_aware_ot_pathway_flows_all62.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(ot_summary,
            file.path(out_dir, "GSE193309_advanced_biology_aware_ot_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

p_ot_cost <- ot_summary %>%
  ggplot(aes(x = interval, y = biology_aware_ot_cost, fill = group)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", biology_aware_ot_cost)),
            position = position_dodge(width = 0.75), vjust = -0.25, size = 3) +
  scale_fill_manual(values = c(CTL = "grey45", NL = "#1b9e77", LS = "#d95f02")) +
  labs(
    x = "Interval",
    y = "Biology-aware OT cost",
    fill = "Group",
    title = "Biology-aware optimal transport distance",
    subtitle = "Pathway movement is cheaper within biological categories or latent classes"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 35, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_advanced_biology_aware_ot_cost_by_interval.png"),
       p_ot_cost, width = 10, height = 5, dpi = 300)

category_flow <- ot_flow %>%
  group_by(group, interval, from_category, to_category) %>%
  summarise(flow = sum(flow), .groups = "drop") %>%
  filter(flow > 0.005)

write.table(category_flow,
            file.path(out_dir, "GSE193309_advanced_biology_aware_ot_category_flows.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

p_cat_flow <- category_flow %>%
  ggplot(aes(axis1 = from_category, axis2 = to_category, y = flow)) +
  geom_alluvium(aes(fill = from_category), alpha = 0.75, width = 0.18) +
  geom_stratum(width = 0.18, color = "grey35") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.8) +
  facet_grid(group ~ interval) +
  scale_x_discrete(limits = c("Current", "Next"), expand = c(0.08, 0.08)) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_brewer(palette = "Set2", name = "Current category") +
  labs(
    x = NULL,
    y = "Transported pathway mass",
    title = "Biology-aware pathway flow between categories",
    subtitle = "Entropic OT flows from mean composition at time t to time t+1"
  ) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        strip.background = element_rect(fill = "white", color = "black"))

ggsave(file.path(out_dir, "GSE193309_advanced_biology_aware_ot_category_alluvial.png"),
       p_cat_flow, width = 18, height = 10, dpi = 300)

top_pathway_flow <- ot_flow %>%
  group_by(from_pathway, to_pathway) %>%
  summarise(total_flow = sum(flow), .groups = "drop") %>%
  arrange(desc(total_flow)) %>%
  slice_head(n = 60)

p_path_flow <- top_pathway_flow %>%
  left_join(pathway_annot %>% select(from_pathway = pathway, from_category = category), by = "from_pathway") %>%
  ggplot(aes(axis1 = from_pathway, axis2 = to_pathway, y = total_flow)) +
  geom_alluvium(aes(fill = from_category), alpha = 0.7, width = 0.16) +
  geom_stratum(width = 0.16, color = "grey35") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.4) +
  scale_x_discrete(limits = c("Current pathway", "Next pathway"), expand = c(0.08, 0.08)) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_viridis_d(option = "D", name = "Current category") +
  labs(
    x = NULL,
    y = "Total transported mass",
    title = "Top biology-aware pathway flows",
    subtitle = "Top 60 pathway-level OT flows pooled across groups and intervals"
  ) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

ggsave(file.path(out_dir, "GSE193309_advanced_biology_aware_ot_top_pathway_flows.png"),
       p_path_flow, width = 14, height = 12, dpi = 300)

dashboard <- p_sparse_net + p_pca_centroid + p_ot_cost + p_cat_flow +
  plot_layout(heights = c(1.4, 1), widths = c(1.2, 1))
ggsave(file.path(out_dir, "GSE193309_advanced_dynamic_models_dashboard.png"),
       dashboard, width = 20, height = 18, dpi = 300)

summary_tbl <- data.frame(
  n_subject_time_profiles = nrow(score_wide),
  n_transition_pairs = nrow(transition_pairs),
  n_pathways = length(pathway_levels),
  sparse_var_edges_nonzero = nrow(edge_lasso),
  sparse_var_edges_plotted = nrow(edge_plot),
  bootstrap_replicates = boot_n,
  pca_pc1_variance = var_exp[1],
  pca_pc2_variance = var_exp[2],
  max_biology_aware_ot_cost = max(ot_summary$biology_aware_ot_cost, na.rm = TRUE)
)
write.table(summary_tbl,
            file.path(out_dir, "GSE193309_advanced_dynamic_models_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

readme <- c(
  "# Advanced Dynamic Pathway Models",
  "",
  "Generated by `scr/code_RNAseq/run_gse193309_advanced_dynamic_models.R`.",
  "",
  "## Models",
  "1. Bootstrap-stable sparse VAR / dynamic Bayesian-style network",
  "   - Uses elastic-net regression for pathway(t) -> pathway(t+1).",
  "   - Bootstraps transition pairs to estimate edge selection stability.",
  "   - Main figures:",
  "     - `GSE193309_advanced_sparse_var_bootstrap_network.png`",
  "     - `GSE193309_advanced_sparse_var_bootstrap_heatmap.png`",
  "",
  "2. Latent-space trajectory maps",
  "   - PCA on all 62 pathway GSVA scores.",
  "   - Shows subject trajectories and group centroid arrows over time.",
  "   - Main figures:",
  "     - `GSE193309_advanced_latent_space_subject_trajectories.png`",
  "     - `GSE193309_advanced_latent_space_centroid_arrows.png`",
  "     - `GSE193309_advanced_latent_space_loading_biplot.png`",
  "",
  "3. Biology-aware optimal transport",
  "   - Entropic OT between mean pathway compositions over consecutive timepoints.",
  "   - Cost is lower within biological categories or latent classes.",
  "   - Main figures:",
  "     - `GSE193309_advanced_biology_aware_ot_cost_by_interval.png`",
  "     - `GSE193309_advanced_biology_aware_ot_category_alluvial.png`",
  "     - `GSE193309_advanced_biology_aware_ot_top_pathway_flows.png`",
  "",
  "Use `GSE193309_advanced_dynamic_models_dashboard.png` as the overview figure."
)
writeLines(readme, file.path(out_dir, "README_advanced_dynamic_models.md"))

cat("\nSaved advanced dynamic model outputs to:\n", out_dir, "\n", sep = "")
cat("\nSummary:\n")
print(summary_tbl)
