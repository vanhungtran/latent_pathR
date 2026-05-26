suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(igraph)
  library(ggraph)
  library(ggrepel)
  library(ggforce)
  library(here)
  library(scales)
  library(viridis)
  library(patchwork)
})

dyn_dir <- here::here("data", "figures", "gse193309", "dynamic_models_all62")
ann_dir <- file.path(dyn_dir, "annotations")
out_dir <- file.path(dyn_dir, "latent_ridge_network")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

coef_file <- file.path(dyn_dir, "GSE193309_dynamic_ridge_transition_coefficients_all62.tsv")
profile_file <- file.path(dyn_dir, "GSE193309_dynamic_latent_state_profiles_k5.tsv")
annotation_file <- file.path(ann_dir, "GSE193309_latent_state_annotation_table.tsv")

required <- c(coef_file, profile_file, annotation_file)
missing <- required[!file.exists(required)]
if (length(missing) > 0) stop("Missing required files:\n", paste(missing, collapse = "\n"))

coef_long <- read.delim(coef_file, check.names = FALSE) %>%
  mutate(coefficient = suppressWarnings(as.numeric(coefficient)))
profiles <- read.delim(profile_file, check.names = FALSE)
annotations <- read.delim(annotation_file, check.names = FALSE)

pathway_cols <- setdiff(colnames(profiles), c("latent_state", "label"))

node_latent <- profiles %>%
  pivot_longer(all_of(pathway_cols), names_to = "pathway", values_to = "state_z") %>%
  group_by(pathway) %>%
  slice_max(order_by = state_z, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  left_join(annotations %>% select(latent_state, proposed_label), by = "latent_state") %>%
  mutate(
    latent_short = str_replace(proposed_label, " state:.*$", ""),
    latent_short = factor(latent_short, levels = unique(latent_short[order(latent_state)]))
  )

write.table(node_latent,
            file.path(out_dir, "GSE193309_ridge_network_node_latent_assignments.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top_n_edges <- 70
edge_df <- coef_long %>%
  arrange(desc(abs(coefficient))) %>%
  slice_head(n = top_n_edges) %>%
  transmute(
    from = from_pathway,
    to = to_pathway,
    coefficient,
    abs_coefficient = abs(coefficient),
    sign = ifelse(coefficient > 0, "positive", "negative")
  ) %>%
  left_join(node_latent %>% select(from = pathway, from_state = latent_short), by = "from") %>%
  left_join(node_latent %>% select(to = pathway, to_state = latent_short), by = "to") %>%
  mutate(
    transition_class = ifelse(from_state == to_state, "within latent state", "between latent states")
  )

nodes <- tibble(name = sort(unique(c(edge_df$from, edge_df$to)))) %>%
  left_join(node_latent %>% select(pathway, latent_state, latent_short, state_z, proposed_label),
            by = c("name" = "pathway")) %>%
  mutate(
    latent_short = factor(ifelse(is.na(latent_short), "Unassigned", as.character(latent_short))),
    degree_total = degree(graph_from_data_frame(edge_df, directed = TRUE), v = name, mode = "all")
  )

write.table(edge_df,
            file.path(out_dir, "GSE193309_ridge_network_top_edges_latent_annotated.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

set.seed(193309)
graph <- graph_from_data_frame(edge_df, vertices = nodes, directed = TRUE)
E(graph)$abs_coefficient <- edge_df$abs_coefficient
E(graph)$sign <- edge_df$sign
E(graph)$transition_class <- edge_df$transition_class
layout_obj <- create_layout(graph, layout = "stress")
layout_obj$latent_short <- factor(ifelse(is.na(layout_obj$latent_short), "Unassigned", as.character(layout_obj$latent_short)))
layout_tbl <- as_tibble(layout_obj)

centroids <- layout_tbl %>%
  group_by(latent_short) %>%
  summarise(x = mean(x), y = mean(y), n = n(), .groups = "drop") %>%
  filter(!is.na(latent_short))

latent_palette <- setNames(
  viridis::viridis(length(levels(nodes$latent_short)), option = "D", end = 0.9),
  levels(nodes$latent_short)
)

p_network <- ggraph(layout_obj) +
  geom_mark_hull(
    data = layout_tbl %>% filter(!is.na(latent_short)),
    aes(x = x, y = y, group = latent_short, fill = latent_short),
    alpha = 0.11,
    concavity = 3,
    expand = unit(3, "mm"),
    show.legend = FALSE
  ) +
  geom_edge_link(
    aes(edge_width = abs_coefficient, edge_color = sign, edge_linetype = transition_class),
    arrow = arrow(length = unit(2.4, "mm")),
    end_cap = circle(2.8, "mm"),
    start_cap = circle(1.5, "mm"),
    alpha = 0.72
  ) +
  geom_node_point(aes(size = degree_total, fill = latent_short), shape = 21, color = "grey15", stroke = 0.35) +
  geom_node_text(aes(label = name), repel = TRUE, size = 3, max.overlaps = Inf) +
  geom_label_repel(
    data = centroids,
    aes(x = x, y = y, label = latent_short, fill = latent_short),
    inherit.aes = FALSE,
    color = "black",
    size = 3.4,
    fontface = "bold",
    alpha = 0.85,
    label.size = 0.2,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = latent_palette, name = "Latent state assignment") +
  scale_edge_color_manual(values = c(positive = "#B2182B", negative = "#2166AC"), name = "Coefficient sign") +
  scale_edge_linetype_manual(values = c(`within latent state` = "solid", `between latent states` = "22"), name = "Edge class") +
  scale_edge_width(range = c(0.25, 1.9), guide = "none") +
  scale_size(range = c(3, 7), name = "Node degree") +
  labs(
    title = "Latent-state annotated ridge transition network",
    subtitle = paste0("Top ", top_n_edges, " continuous-state coefficients; nodes assigned to their highest latent-state profile"),
    caption = "Edge direction: pathway activity at time t -> pathway activity at time t+1"
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 16),
    plot.subtitle = element_text(size = 10)
  )

ggsave(file.path(out_dir, "GSE193309_dynamic_ridge_transition_network_latent_annotated.png"),
       p_network, width = 15, height = 11, dpi = 300)

node_order <- node_latent %>%
  filter(pathway %in% unique(c(edge_df$from, edge_df$to))) %>%
  arrange(latent_state, desc(state_z), pathway) %>%
  pull(pathway)

p_block_heat <- coef_long %>%
  filter(from_pathway %in% node_order, to_pathway %in% node_order) %>%
  mutate(
    from_pathway = factor(from_pathway, levels = rev(node_order)),
    to_pathway = factor(to_pathway, levels = node_order)
  ) %>%
  ggplot(aes(x = to_pathway, y = from_pathway, fill = coefficient)) +
  geom_tile(color = "white", linewidth = 0.12) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(
    x = "Predicted next pathway score",
    y = "Current pathway score",
    fill = "Ridge coefficient",
    title = "Ridge transition coefficients ordered by latent state",
    subtitle = "Only pathways appearing in the top-edge network are shown"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 60, hjust = 1),
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(out_dir, "GSE193309_dynamic_ridge_transition_latent_block_heatmap.png"),
       p_block_heat, width = 13, height = 12, dpi = 300)

edge_summary <- edge_df %>%
  count(from_state, to_state, sign, name = "n_edges") %>%
  group_by(from_state, to_state) %>%
  mutate(total_edges = sum(n_edges)) %>%
  ungroup()

write.table(edge_summary,
            file.path(out_dir, "GSE193309_ridge_network_latent_edge_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

p_state_flow <- edge_df %>%
  count(from_state, to_state, sign, wt = abs_coefficient, name = "edge_weight") %>%
  ggplot(aes(x = from_state, y = to_state, fill = edge_weight)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.2f", edge_weight)), size = 3) +
  facet_wrap(~sign) +
  scale_fill_viridis_c(option = "C") +
  labs(
    x = "Current latent-state class",
    y = "Next latent-state class",
    fill = "Sum |coef|",
    title = "Latent-state flow summary of ridge network",
    subtitle = "Aggregated top-edge weights between latent-state classes"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(file.path(out_dir, "GSE193309_dynamic_ridge_transition_latent_state_flow.png"),
       p_state_flow, width = 11, height = 6, dpi = 300)

readme <- c(
  "# Latent-State Annotated Ridge Transition Network",
  "",
  "This folder improves the original ridge transition network by assigning each pathway node to the latent state where it has the strongest profile z-score.",
  "",
  "Main figures:",
  "- `GSE193309_dynamic_ridge_transition_network_latent_annotated.png`: top ridge transition edges with latent-state node colors, hulls, and labels.",
  "- `GSE193309_dynamic_ridge_transition_latent_block_heatmap.png`: coefficient heatmap ordered by latent-state assignment.",
  "- `GSE193309_dynamic_ridge_transition_latent_state_flow.png`: aggregate edge weights between latent-state classes.",
  "",
  "Tables:",
  "- `GSE193309_ridge_network_node_latent_assignments.tsv`",
  "- `GSE193309_ridge_network_top_edges_latent_annotated.tsv`",
  "- `GSE193309_ridge_network_latent_edge_summary.tsv`"
)
writeLines(readme, file.path(out_dir, "README_latent_ridge_network.md"))

cat("\nSaved latent-state ridge network outputs to:\n", out_dir, "\n", sep = "")
cat("\nTop latent-state edge summaries:\n")
print(edge_summary %>% arrange(desc(total_edges), from_state, to_state) %>% head(10))
