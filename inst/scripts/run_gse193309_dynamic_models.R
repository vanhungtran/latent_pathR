suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(here)
  library(scales)
  library(viridis)
  library(lme4)
  library(lmerTest)
  library(broom.mixed)
  library(igraph)
  library(ggraph)
  library(patchwork)
})

fig_dir <- here::here("data", "figures", "gse193309")
out_dir <- file.path(fig_dir, "dynamic_models_all62")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

score_file <- file.path(fig_dir, "GSE193309_gsva_scores_long.tsv")
prop_file <- file.path(fig_dir, "GSE193309_pathway_proportions_long.tsv")
if (!file.exists(score_file)) stop("Missing score file: ", score_file)
if (!file.exists(prop_file)) stop("Missing proportion file: ", prop_file)

time_levels <- c("BL", "Month 3", "Month 6", "Month 9", "Month 12")
time_num_map <- setNames(c(0, 3, 6, 9, 12), time_levels)
interval_levels <- paste(head(time_levels, -1), tail(time_levels, -1), sep = " -> ")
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

pathway_levels <- sort(unique(score_df$pathway))

# Subject-level profiles: duplicate biopsies are averaged within subject/group/time.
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

message("Model 1: mixed-effects pathway trajectories")

fit_one_pathway <- function(pw) {
  dat <- score_subject %>% filter(pathway == pw)
  fit <- tryCatch(
    lmer(score ~ time_num * group + (1 | subject), data = dat, REML = TRUE),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  broom.mixed::tidy(fit, effects = "fixed") %>%
    mutate(pathway = pw, .before = 1)
}

mixed_terms <- bind_rows(lapply(pathway_levels, fit_one_pathway)) %>%
  group_by(term) %>%
  mutate(p_adj = p.adjust(p.value, method = "BH")) %>%
  ungroup()

write.table(
  mixed_terms,
  file.path(out_dir, "GSE193309_dynamic_mixed_effects_terms_all62.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

get_est <- function(df, term) {
  x <- df$estimate[df$term == term]
  if (length(x) == 0) 0 else x[1]
}
get_p <- function(df, term) {
  x <- df$p.value[df$term == term]
  if (length(x) == 0) NA_real_ else x[1]
}

slope_by_group <- mixed_terms %>%
  group_by(pathway) %>%
  summarise(
    CTL_slope = get_est(cur_data(), "time_num"),
    NL_slope = get_est(cur_data(), "time_num") + get_est(cur_data(), "time_num:groupNL"),
    LS_slope = get_est(cur_data(), "time_num") + get_est(cur_data(), "time_num:groupLS"),
    CTL_p = get_p(cur_data(), "time_num"),
    NL_vs_CTL_interaction_p = get_p(cur_data(), "time_num:groupNL"),
    LS_vs_CTL_interaction_p = get_p(cur_data(), "time_num:groupLS"),
    .groups = "drop"
  ) %>%
  mutate(
    CTL_p_adj = p.adjust(CTL_p, method = "BH"),
    NL_vs_CTL_interaction_p_adj = p.adjust(NL_vs_CTL_interaction_p, method = "BH"),
    LS_vs_CTL_interaction_p_adj = p.adjust(LS_vs_CTL_interaction_p, method = "BH")
  )

write.table(
  slope_by_group,
  file.path(out_dir, "GSE193309_dynamic_mixed_effects_group_slopes_all62.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

slope_long <- slope_by_group %>%
  select(pathway, CTL_slope, NL_slope, LS_slope) %>%
  pivot_longer(-pathway, names_to = "group", values_to = "slope_per_month") %>%
  mutate(group = sub("_slope", "", group))

path_order <- slope_long %>%
  group_by(pathway) %>%
  summarise(max_abs = max(abs(slope_per_month), na.rm = TRUE), .groups = "drop") %>%
  arrange(max_abs) %>%
  pull(pathway)

p_slope_heat <- slope_long %>%
  mutate(pathway = factor(pathway, levels = path_order),
         group = factor(group, levels = group_levels)) %>%
  ggplot(aes(x = group, y = pathway, fill = slope_per_month)) +
  geom_tile(color = "white", linewidth = 0.15) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "GSVA slope\nper month") +
  labs(
    x = NULL, y = NULL,
    title = "Mixed-effects pathway trajectory slopes",
    subtitle = "lmer: GSVA score ~ month * group + (1 | subject), all 62 gene sets"
  ) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank())

ggsave(file.path(out_dir, "GSE193309_dynamic_mixed_effects_slope_heatmap.png"),
       p_slope_heat, width = 7, height = 13, dpi = 300)

interaction_plot <- slope_by_group %>%
  transmute(
    pathway,
    LS_vs_CTL_effect = LS_slope - CTL_slope,
    LS_vs_CTL_p_adj = LS_vs_CTL_interaction_p_adj,
    NL_vs_CTL_effect = NL_slope - CTL_slope,
    NL_vs_CTL_p_adj = NL_vs_CTL_interaction_p_adj
  ) %>%
  pivot_longer(-pathway, names_to = c("contrast", ".value"), names_pattern = "(.*)_(effect|p_adj)") %>%
  mutate(
    neg_log10_fdr = -log10(pmax(p_adj, .Machine$double.xmin)),
    significant = p_adj < 0.1
  )

p_interaction_volcano <- ggplot(interaction_plot, aes(x = effect, y = neg_log10_fdr, color = significant)) +
  geom_hline(yintercept = -log10(0.1), color = "grey60", linetype = "dashed") +
  geom_vline(xintercept = 0, color = "grey70") +
  geom_point(alpha = 0.85, size = 2) +
  facet_wrap(~contrast, scales = "free_x") +
  scale_color_manual(values = c(`FALSE` = "grey55", `TRUE` = "#B2182B")) +
  labs(
    x = "Difference in monthly slope vs CTL",
    y = "-log10(FDR)",
    color = "FDR < 0.1",
    title = "Group-specific dynamic slope differences",
    subtitle = "Interaction terms from mixed-effects trajectory models"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank())

ggsave(file.path(out_dir, "GSE193309_dynamic_mixed_effects_interaction_volcano.png"),
       p_interaction_volcano, width = 11, height = 5, dpi = 300)

message("Model 2: continuous-state ridge transition model")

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
X <- as.matrix(transition_pairs[, from_cols])
Y <- as.matrix(transition_pairs[, to_cols])
colnames(X) <- pathway_levels
colnames(Y) <- pathway_levels

scale_with <- function(mat) {
  center <- colMeans(mat, na.rm = TRUE)
  scale <- apply(mat, 2, sd, na.rm = TRUE)
  scale[scale == 0 | is.na(scale)] <- 1
  list(x = sweep(sweep(mat, 2, center, "-"), 2, scale, "/"), center = center, scale = scale)
}
Xs <- scale_with(X)
Ys <- scale_with(Y)
lambda <- 5
B <- solve(t(Xs$x) %*% Xs$x + diag(lambda, ncol(Xs$x)), t(Xs$x) %*% Ys$x)
rownames(B) <- pathway_levels
colnames(B) <- pathway_levels

Y_hat <- Xs$x %*% B
overall_r2 <- 1 - sum((Ys$x - Y_hat)^2, na.rm = TRUE) / sum((Ys$x - colMeans(Ys$x))^2, na.rm = TRUE)
pathway_r2 <- data.frame(
  pathway = pathway_levels,
  r2 = sapply(seq_along(pathway_levels), function(j) {
    obs <- Ys$x[, j]
    pred <- Y_hat[, j]
    1 - sum((obs - pred)^2, na.rm = TRUE) / sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE)
  })
)

coef_long <- as.data.frame(B) %>%
  tibble::rownames_to_column("from_pathway") %>%
  pivot_longer(-from_pathway, names_to = "to_pathway", values_to = "coefficient") %>%
  arrange(desc(abs(coefficient)))

write.table(coef_long,
            file.path(out_dir, "GSE193309_dynamic_ridge_transition_coefficients_all62.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(model = "ridge_state_transition", lambda = lambda, overall_r2 = overall_r2),
            file.path(out_dir, "GSE193309_dynamic_ridge_transition_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pathway_r2,
            file.path(out_dir, "GSE193309_dynamic_ridge_transition_pathway_r2.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top_coef <- coef_long %>% slice_head(n = 80)
ridge_nodes <- sort(unique(c(top_coef$from_pathway, top_coef$to_pathway)))
p_ridge_heat <- coef_long %>%
  filter(from_pathway %in% ridge_nodes, to_pathway %in% ridge_nodes) %>%
  mutate(from_pathway = factor(from_pathway, levels = ridge_nodes),
         to_pathway = factor(to_pathway, levels = ridge_nodes)) %>%
  ggplot(aes(x = to_pathway, y = from_pathway, fill = coefficient)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "Ridge\ncoefficient") +
  labs(
    x = "Predicted next pathway score",
    y = "Current pathway score",
    title = "Continuous-state ridge transition model",
    subtitle = sprintf("Top coefficient pathway set; overall standardized R2 = %.2f", overall_r2)
  ) +
  theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_dynamic_ridge_transition_coefficient_heatmap.png"),
       p_ridge_heat, width = 12, height = 10, dpi = 300)

edge_df <- top_coef %>%
  slice_head(n = 45) %>%
  transmute(from = from_pathway, to = to_pathway, coefficient, sign = ifelse(coefficient > 0, "positive", "negative"))
graph <- graph_from_data_frame(edge_df, directed = TRUE)
p_ridge_network <- ggraph(graph, layout = "fr") +
  geom_edge_link(aes(edge_width = abs(coefficient), edge_color = sign),
                 arrow = arrow(length = unit(2.2, "mm")), end_cap = circle(2.5, "mm"),
                 alpha = 0.75) +
  geom_node_point(size = 4, color = "grey15") +
  geom_node_text(aes(label = name), repel = TRUE, size = 3) +
  scale_edge_color_manual(values = c(positive = "#B2182B", negative = "#2166AC")) +
  scale_edge_width(range = c(0.3, 1.8), guide = "none") +
  labs(
    title = "Top continuous-state transition dependencies",
    subtitle = "Directed ridge coefficients: current pathway score -> next pathway score",
    edge_color = "Sign"
  ) +
  theme_void(base_size = 10)

ggsave(file.path(out_dir, "GSE193309_dynamic_ridge_transition_network.png"),
       p_ridge_network, width = 12, height = 9, dpi = 300)

message("Model 3: latent-state HMM-style transitions")

profile_mat <- as.matrix(score_wide[, pathway_levels])
rownames(profile_mat) <- score_wide$row_id
profile_scaled <- scale(profile_mat)
set.seed(193309)
k <- 5
km <- kmeans(profile_scaled, centers = k, nstart = 100, iter.max = 100)

state_profile <- as.data.frame(km$centers)
colnames(state_profile) <- pathway_levels
state_names <- apply(state_profile, 1, function(x) {
  paste(names(sort(x, decreasing = TRUE))[1:2], collapse = " + ")
})
latent_lookup <- data.frame(latent_state = paste0("State_", seq_len(k)), label = state_names)

latent_state_df <- score_wide %>%
  select(row_id, subject, group, time_bin, time_num) %>%
  mutate(latent_state = paste0("State_", km$cluster),
         latent_label = latent_lookup$label[match(latent_state, latent_lookup$latent_state)])

write.table(latent_state_df,
            file.path(out_dir, "GSE193309_dynamic_latent_states_k5.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cbind(latent_lookup, state_profile),
            file.path(out_dir, "GSE193309_dynamic_latent_state_profiles_k5.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

latent_wide <- latent_state_df %>%
  select(subject, group, time_bin, latent_state) %>%
  pivot_wider(names_from = time_bin, values_from = latent_state, values_fn = dplyr::first)

latent_transitions <- bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
  from_tp <- time_levels[i]
  to_tp <- time_levels[i + 1]
  latent_wide %>%
    filter(!is.na(.data[[from_tp]]), !is.na(.data[[to_tp]])) %>%
    transmute(subject, group, interval = paste(from_tp, to_tp, sep = " -> "),
              from = .data[[from_tp]], to = .data[[to_tp]])
})) %>%
  mutate(interval = factor(interval, levels = interval_levels),
         group = factor(group, levels = group_levels))

latent_probs <- latent_transitions %>%
  count(group, interval, from, to, name = "n", .drop = FALSE) %>%
  group_by(group, interval, from) %>%
  mutate(probability = n / sum(n)) %>%
  ungroup()

write.table(latent_transitions,
            file.path(out_dir, "GSE193309_dynamic_latent_state_transitions_k5.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(latent_probs,
            file.path(out_dir, "GSE193309_dynamic_latent_state_transition_probabilities_k5.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top_profile_paths <- state_profile %>%
  tibble::rownames_to_column("state_num") %>%
  pivot_longer(-state_num, names_to = "pathway", values_to = "z") %>%
  group_by(pathway) %>%
  summarise(range = max(z) - min(z), .groups = "drop") %>%
  arrange(desc(range)) %>%
  slice_head(n = 30) %>%
  pull(pathway)

p_latent_profile <- state_profile %>%
  mutate(latent_state = paste0("State_", row_number()),
         label = latent_lookup$label) %>%
  select(latent_state, label, all_of(top_profile_paths)) %>%
  pivot_longer(all_of(top_profile_paths), names_to = "pathway", values_to = "z") %>%
  mutate(latent_state = factor(paste(latent_state, label, sep = "\n"), levels = paste(latent_lookup$latent_state, latent_lookup$label, sep = "\n"))) %>%
  ggplot(aes(x = pathway, y = latent_state, fill = z)) +
  geom_tile(color = "white", linewidth = 0.15) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(x = NULL, y = NULL, fill = "State z-score",
       title = "Latent pathway states from k-means/HMM-style model",
       subtitle = "Top variable pathways define each latent state") +
  theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_dynamic_latent_state_profiles_heatmap_k5.png"),
       p_latent_profile, width = 13, height = 5, dpi = 300)

p_latent_trans <- latent_probs %>%
  filter(n > 0) %>%
  ggplot(aes(x = to, y = from, fill = probability)) +
  geom_tile(color = "white") +
  geom_text(aes(label = percent(probability, accuracy = 1)), size = 2.5) +
  facet_grid(group ~ interval) +
  scale_fill_viridis_c(labels = percent_format(), option = "C") +
  labs(x = "Next latent state", y = "Current latent state", fill = "P(next | current)",
       title = "Latent-state transition probabilities",
       subtitle = "HMM-style discrete states inferred from full 62-pathway profiles") +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_dynamic_latent_state_transition_heatmap_k5.png"),
       p_latent_trans, width = 14, height = 8, dpi = 300)

p_latent_comp <- latent_state_df %>%
  count(group, time_bin, latent_state, name = "n") %>%
  group_by(group, time_bin) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup() %>%
  ggplot(aes(x = time_bin, y = pct, fill = latent_state)) +
  geom_col(color = "white", linewidth = 0.2) +
  facet_wrap(~group, ncol = 3) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_viridis_d(option = "D") +
  labs(x = NULL, y = "Subject-timepoint share", fill = "Latent state",
       title = "Latent-state composition over time",
       subtitle = "Each bar summarizes subjects by group and timepoint") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 40, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_dynamic_latent_state_composition.png"),
       p_latent_comp, width = 11, height = 5, dpi = 300)

message("Model 4: lagged dependency network")

lag_cor <- cor(Xs$x, Ys$x, use = "pairwise.complete.obs")
rownames(lag_cor) <- pathway_levels
colnames(lag_cor) <- pathway_levels
lag_long <- as.data.frame(lag_cor) %>%
  tibble::rownames_to_column("from_pathway") %>%
  pivot_longer(-from_pathway, names_to = "to_pathway", values_to = "lag_correlation") %>%
  arrange(desc(abs(lag_correlation)))

write.table(lag_long,
            file.path(out_dir, "GSE193309_dynamic_lagged_pathway_correlations_all62.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top_lag <- lag_long %>% slice_head(n = 45)
lag_graph <- graph_from_data_frame(
  top_lag %>% transmute(from = from_pathway, to = to_pathway, lag_correlation,
                        sign = ifelse(lag_correlation > 0, "positive", "negative")),
  directed = TRUE
)

p_lag_network <- ggraph(lag_graph, layout = "fr") +
  geom_edge_link(aes(edge_width = abs(lag_correlation), edge_color = sign),
                 arrow = arrow(length = unit(2.2, "mm")), end_cap = circle(2.5, "mm"),
                 alpha = 0.75) +
  geom_node_point(size = 4, color = "grey15") +
  geom_node_text(aes(label = name), repel = TRUE, size = 3) +
  scale_edge_color_manual(values = c(positive = "#B2182B", negative = "#2166AC")) +
  scale_edge_width(range = c(0.3, 1.8), guide = "none") +
  labs(title = "Lagged pathway dependency network",
       subtitle = "Top cross-time correlations: current pathway -> next pathway",
       edge_color = "Sign") +
  theme_void(base_size = 10)

ggsave(file.path(out_dir, "GSE193309_dynamic_lagged_dependency_network.png"),
       p_lag_network, width = 12, height = 9, dpi = 300)

lag_nodes <- sort(unique(c(top_lag$from_pathway, top_lag$to_pathway)))
p_lag_heat <- lag_long %>%
  filter(from_pathway %in% lag_nodes, to_pathway %in% lag_nodes) %>%
  mutate(from_pathway = factor(from_pathway, levels = lag_nodes),
         to_pathway = factor(to_pathway, levels = lag_nodes)) %>%
  ggplot(aes(x = to_pathway, y = from_pathway, fill = lag_correlation)) +
  geom_tile(color = "white", linewidth = 0.1) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(x = "Next pathway", y = "Current pathway", fill = "Lagged r",
       title = "Lagged pathway correlation matrix",
       subtitle = "Top dependency pathways only, pooled across consecutive timepoints") +
  theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_dynamic_lagged_dependency_heatmap.png"),
       p_lag_heat, width = 12, height = 10, dpi = 300)

message("Model 5: optimal-transport-style pathway distribution shifts")

mean_prop <- prop_subject %>%
  group_by(group, time_bin, pathway) %>%
  summarise(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop") %>%
  group_by(group, time_bin) %>%
  mutate(mean_prop = mean_prop / sum(mean_prop, na.rm = TRUE)) %>%
  ungroup()

transport_rows <- bind_rows(lapply(group_levels, function(g) {
  bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
    from_tp <- time_levels[i]
    to_tp <- time_levels[i + 1]
    p <- mean_prop %>% filter(group == g, time_bin == from_tp) %>% select(pathway, from_prop = mean_prop)
    q <- mean_prop %>% filter(group == g, time_bin == to_tp) %>% select(pathway, to_prop = mean_prop)
    full_join(p, q, by = "pathway") %>%
      mutate(
        from_prop = replace_na(from_prop, 0),
        to_prop = replace_na(to_prop, 0),
        delta = to_prop - from_prop,
        abs_delta = abs(delta),
        group = g,
        interval = paste(from_tp, to_tp, sep = " -> "),
        total_variation_ot = 0.5 * sum(abs_delta)
      )
  }))
})) %>%
  mutate(group = factor(group, levels = group_levels),
         interval = factor(interval, levels = interval_levels))

transport_summary <- transport_rows %>%
  distinct(group, interval, total_variation_ot)

write.table(transport_rows,
            file.path(out_dir, "GSE193309_dynamic_optimal_transport_pathway_deltas_all62.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(transport_summary,
            file.path(out_dir, "GSE193309_dynamic_optimal_transport_distance_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

p_ot <- transport_summary %>%
  ggplot(aes(x = interval, y = total_variation_ot, fill = group)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = percent(total_variation_ot, accuracy = 1)),
            position = position_dodge(width = 0.75), vjust = -0.25, size = 3) +
  scale_y_continuous(labels = percent_format(), limits = c(0, max(transport_summary$total_variation_ot) * 1.18)) +
  scale_fill_manual(values = c(CTL = "grey45", NL = "#1b9e77", LS = "#d95f02")) +
  labs(x = "Interval", y = "Distribution shift",
       fill = "Group",
       title = "Optimal-transport-style pathway distribution shift",
       subtitle = "Total variation distance between mean 62-pathway compositions") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 35, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_dynamic_optimal_transport_shift_by_interval.png"),
       p_ot, width = 10, height = 5, dpi = 300)

top_delta_paths <- transport_rows %>%
  group_by(pathway) %>%
  summarise(max_abs_delta = max(abs_delta, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(max_abs_delta)) %>%
  slice_head(n = 35) %>%
  pull(pathway)

p_delta_heat <- transport_rows %>%
  filter(pathway %in% top_delta_paths) %>%
  mutate(pathway = factor(pathway, levels = rev(top_delta_paths))) %>%
  ggplot(aes(x = interval, y = pathway, fill = delta)) +
  geom_tile(color = "white", linewidth = 0.12) +
  facet_wrap(~group, ncol = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, labels = percent_format()) +
  labs(x = NULL, y = NULL, fill = "Change in\nmean share",
       title = "Pathways driving distribution shifts",
       subtitle = "Top 35 pathway composition changes across intervals") +
  theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_dynamic_optimal_transport_delta_heatmap.png"),
       p_delta_heat, width = 12, height = 10, dpi = 300)

dashboard <- p_slope_heat + p_ot + p_latent_comp + p_interaction_volcano +
  plot_layout(widths = c(1.1, 1), heights = c(1.4, 1))
ggsave(file.path(out_dir, "GSE193309_dynamic_models_overview_dashboard.png"),
       dashboard, width = 17, height = 16, dpi = 300)

summary <- list(
  n_subject_time_profiles = nrow(score_wide),
  n_pathways = length(pathway_levels),
  n_transition_pairs = nrow(transition_pairs),
  ridge_overall_r2 = overall_r2,
  latent_k = k,
  max_transport_shift = max(transport_summary$total_variation_ot, na.rm = TRUE)
)

write.table(as.data.frame(summary),
            file.path(out_dir, "GSE193309_dynamic_models_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nSaved dynamic model outputs to:\n", out_dir, "\n", sep = "")
cat("\nSummary:\n")
print(as.data.frame(summary))
