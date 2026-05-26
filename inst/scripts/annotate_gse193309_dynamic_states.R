suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(ggalluvial)
  library(forcats)
  library(ggrepel)
  library(here)
  library(scales)
  library(viridis)
  library(patchwork)
})

fig_dir <- here::here("data", "figures", "gse193309")
dyn_dir <- file.path(fig_dir, "dynamic_models_all62")
markov_dir <- file.path(fig_dir, "markov_all62")
out_dir <- file.path(dyn_dir, "annotations")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

time_levels <- c("BL", "Month 3", "Month 6", "Month 9", "Month 12")
group_levels <- c("CTL", "NL", "LS")

latent_profile_file <- file.path(dyn_dir, "GSE193309_dynamic_latent_state_profiles_k5.tsv")
latent_state_file <- file.path(dyn_dir, "GSE193309_dynamic_latent_states_k5.tsv")
prop_file <- file.path(fig_dir, "GSE193309_pathway_proportions_long.tsv")
dominant_file <- file.path(markov_dir, "GSE193309_markov_dominant_states_all62.tsv")

required <- c(latent_profile_file, latent_state_file, prop_file, dominant_file)
missing <- required[!file.exists(required)]
if (length(missing) > 0) stop("Missing required files:\n", paste(missing, collapse = "\n"))

profile_raw <- read.delim(latent_profile_file, check.names = FALSE)
latent_states <- read.delim(latent_state_file, check.names = FALSE) %>%
  mutate(
    time_bin = factor(time_bin, levels = time_levels),
    group = factor(group, levels = group_levels)
  )
prop_df <- read.delim(prop_file, check.names = FALSE) %>%
  mutate(
    proportion = suppressWarnings(as.numeric(proportion)),
    time_bin = factor(time_bin, levels = time_levels),
    group = factor(group, levels = group_levels)
  )
dominant_states <- read.delim(dominant_file, check.names = FALSE) %>%
  mutate(
    time_bin = factor(time_bin, levels = time_levels),
    group = factor(group, levels = group_levels)
  )

pathway_cols <- setdiff(colnames(profile_raw), c("latent_state", "label"))

pathway_category <- function(pathway) {
  case_when(
    str_detect(pathway, regex("Barrier|Cornified|Differentiation|Junction|Adhesion|Lipid|Envelope|FLG|Epidermal", ignore_case = TRUE)) ~ "Barrier / Differentiation",
    str_detect(pathway, regex("Th|TCell|Treg|Type2|IL4|IL13|IL31|JAK|STAT|IFN|Cytokine|Chemokine|Antigen|BCell|Complement", ignore_case = TRUE)) ~ "Adaptive / Cytokine",
    str_detect(pathway, regex("Inflammasome|TLR|PRR|NFkB|MAPK|AP1|Neutrophil|Macrophage|Mast|Eosinophil|Microbial|Staphylococcal|Antimicrobial", ignore_case = TRUE)) ~ "Innate / Antimicrobial",
    str_detect(pathway, regex("Wound|Migration|Matrix|Fibroblast|Angiogenesis|TGFB|Notch|WNT|Hedgehog", ignore_case = TRUE)) ~ "Remodeling / Development",
    str_detect(pathway, regex("Oxidative|ER_Stress|Apoptosis|Autophagy|Pruritus|Alarmin", ignore_case = TRUE)) ~ "Stress / Damage",
    TRUE ~ "Other"
  )
}

pathway_map <- data.frame(
  pathway = pathway_cols,
  category = pathway_category(pathway_cols)
)

profile_long <- profile_raw %>%
  pivot_longer(all_of(pathway_cols), names_to = "pathway", values_to = "state_z") %>%
  left_join(pathway_map, by = "pathway") %>%
  mutate(
    latent_state = factor(latent_state, levels = profile_raw$latent_state),
    signed_rank = rank(-abs(state_z), ties.method = "first")
  )

top_markers <- profile_long %>%
  group_by(latent_state) %>%
  arrange(desc(state_z), .by_group = TRUE) %>%
  mutate(pos_rank = row_number()) %>%
  filter(pos_rank <= 8) %>%
  ungroup()

state_annotation <- top_markers %>%
  group_by(latent_state) %>%
  summarise(
    original_label = first(profile_raw$label[match(as.character(latent_state), profile_raw$latent_state)]),
    top_positive_pathways = paste(pathway, collapse = "; "),
    dominant_categories = paste(names(sort(table(category), decreasing = TRUE))[1:min(3, n_distinct(category))], collapse = "; "),
    proposed_label = paste0(
      case_when(
        any(category == "Barrier / Differentiation") & any(str_detect(pathway, regex("Barrier|Cornified|Differentiation|Envelope", ignore_case = TRUE))) ~ "Barrier differentiation",
        any(category == "Adaptive / Cytokine") & any(str_detect(pathway, regex("Th2|Type2|JAK|STAT|IFN", ignore_case = TRUE))) ~ "Cytokine immune",
        any(category == "Innate / Antimicrobial") ~ "Innate antimicrobial",
        any(category == "Remodeling / Development") ~ "Remodeling developmental",
        any(category == "Stress / Damage") ~ "Stress damage",
        TRUE ~ "Mixed pathway"
      ),
      " state: ",
      paste(head(pathway, 2), collapse = " + ")
    ),
    .groups = "drop"
  )

write.table(state_annotation,
            file.path(out_dir, "GSE193309_latent_state_annotation_table.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(pathway_map,
            file.path(out_dir, "GSE193309_pathway_category_map_all62.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

category_scores <- profile_long %>%
  group_by(latent_state, category) %>%
  summarise(mean_z = mean(state_z), max_z = max(state_z), .groups = "drop")

write.table(category_scores,
            file.path(out_dir, "GSE193309_latent_state_category_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

p_category <- category_scores %>%
  mutate(
    latent_state = factor(latent_state, levels = profile_raw$latent_state),
    category = fct_reorder(category, mean_z, .fun = max)
  ) %>%
  ggplot(aes(x = category, y = latent_state, fill = mean_z)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", mean_z)), size = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(
    x = NULL, y = NULL, fill = "Mean state z",
    title = "Biological category annotation of latent states",
    subtitle = "Pathway categories summarize the 62 gene sets within each latent state"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 35, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_latent_state_category_annotation_heatmap.png"),
       p_category, width = 10, height = 5, dpi = 300)

p_markers <- top_markers %>%
  mutate(
    pathway = fct_reorder(pathway, state_z),
    latent_label = paste(latent_state, state_annotation$proposed_label[match(as.character(latent_state), as.character(state_annotation$latent_state))], sep = "\n")
  ) %>%
  ggplot(aes(x = state_z, y = pathway, color = category)) +
  geom_segment(aes(x = 0, xend = state_z, yend = pathway), linewidth = 0.45, color = "grey75") +
  geom_point(size = 2.6) +
  facet_wrap(~latent_label, scales = "free_y", ncol = 2) +
  geom_vline(xintercept = 0, color = "grey60") +
  scale_color_viridis_d(option = "D", end = 0.9) +
  labs(
    x = "Latent-state z-score",
    y = NULL,
    color = "Pathway category",
    title = "Top marker pathways annotating each latent state",
    subtitle = "Highest positive pathways define each inferred state"
  ) +
  theme_bw(base_size = 9) +
  theme(panel.grid.major.y = element_blank(),
        strip.background = element_rect(fill = "white", color = "black"))

ggsave(file.path(out_dir, "GSE193309_latent_state_top_marker_lollipop.png"),
       p_markers, width = 14, height = 10, dpi = 300)

state_labels <- setNames(
  paste0(state_annotation$latent_state, ": ", state_annotation$proposed_label),
  state_annotation$latent_state
)

latent_wide <- latent_states %>%
  select(subject, group, time_bin, latent_state) %>%
  pivot_wider(names_from = time_bin, values_from = latent_state, values_fn = dplyr::first) %>%
  filter(!is.na(BL), !is.na(`Month 3`))

if (nrow(latent_wide) > 0) {
  p_latent_alluvial <- latent_wide %>%
    mutate(across(all_of(time_levels), ~ factor(.x, levels = profile_raw$latent_state))) %>%
    ggplot(aes(axis1 = BL, axis2 = `Month 3`, axis3 = `Month 6`, axis4 = `Month 9`, axis5 = `Month 12`, y = 1)) +
    geom_alluvium(aes(fill = BL), alpha = 0.7, width = 0.18, na.rm = TRUE) +
    geom_stratum(aes(fill = after_stat(stratum)), width = 0.18, color = "grey35", na.rm = TRUE) +
    geom_text(
      stat = "stratum",
      aes(label = after_stat(stratum)),
      size = 2.6,
      min.y = 1,
      na.rm = TRUE
    ) +
    facet_wrap(~group, ncol = 1, strip.position = "left") +
    scale_x_discrete(limits = time_levels, expand = c(0.08, 0.08)) +
    scale_fill_viridis_d(option = "D", end = 0.9, labels = state_labels, name = "Latent state") +
    labs(
      x = "Timepoint", y = "Subjects",
      title = "Latent-state alluvial transitions",
      subtitle = "Full 62-pathway profiles compressed into annotated latent states"
    ) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      strip.placement = "outside",
      strip.background = element_rect(fill = "white", color = "black"),
      strip.text.y.left = element_text(angle = 0, face = "bold")
    )

  ggsave(file.path(out_dir, "GSE193309_latent_state_alluvial_annotated.png"),
         p_latent_alluvial, width = 12, height = 12, dpi = 300)
}

# Dominant pathway alluvial: keep the most frequent dominant pathways readable.
top_n_pathways <- 15
top_dominant <- dominant_states %>%
  count(dominant_pathway, sort = TRUE) %>%
  slice_head(n = top_n_pathways) %>%
  pull(dominant_pathway)

dominant_wide <- dominant_states %>%
  mutate(pathway_collapsed = ifelse(dominant_pathway %in% top_dominant, dominant_pathway, "Other dominant pathways")) %>%
  select(subject, group, time_bin, pathway_collapsed) %>%
  pivot_wider(names_from = time_bin, values_from = pathway_collapsed, values_fn = dplyr::first) %>%
  filter(!is.na(BL), !is.na(`Month 3`))

pathway_fill_levels <- c(top_dominant, "Other dominant pathways")

if (nrow(dominant_wide) > 0) {
  p_pathway_alluvial <- dominant_wide %>%
    mutate(across(any_of(time_levels), ~ factor(.x, levels = pathway_fill_levels))) %>%
    ggplot(aes(axis1 = BL, axis2 = `Month 3`, axis3 = `Month 6`, axis4 = `Month 9`, axis5 = `Month 12`, y = 1)) +
    geom_alluvium(aes(fill = BL), alpha = 0.65, width = 0.18, na.rm = TRUE) +
    geom_stratum(aes(fill = after_stat(stratum)), width = 0.18, color = "grey35", na.rm = TRUE) +
    geom_text(
      stat = "stratum",
      aes(label = after_stat(stratum)),
      size = 2.3,
      min.y = 1,
      na.rm = TRUE
    ) +
    facet_wrap(~group, ncol = 1, strip.position = "left") +
    scale_x_discrete(limits = time_levels, expand = c(0.08, 0.08)) +
    scale_fill_viridis_d(option = "turbo", end = 0.95, name = "Dominant pathway") +
    labs(
      x = "Timepoint", y = "Subjects",
      title = "Pathway alluvial transitions",
      subtitle = paste0("Top ", top_n_pathways, " dominant pathways shown; remaining states collapsed for readability")
    ) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      strip.placement = "outside",
      strip.background = element_rect(fill = "white", color = "black"),
      strip.text.y.left = element_text(angle = 0, face = "bold")
    )

  ggsave(file.path(out_dir, "GSE193309_pathway_alluvial_top15_dominant.png"),
         p_pathway_alluvial, width = 14, height = 13, dpi = 300)
}

# Category-level alluvial for the dominant pathway, often clearer than 62 labels.
dominant_category <- dominant_states %>%
  left_join(pathway_map, by = c("dominant_pathway" = "pathway")) %>%
  mutate(category = replace_na(category, "Other")) %>%
  select(subject, group, time_bin, category)

category_wide <- dominant_category %>%
  pivot_wider(names_from = time_bin, values_from = category, values_fn = dplyr::first) %>%
  filter(!is.na(BL), !is.na(`Month 3`))

if (nrow(category_wide) > 0) {
  p_category_alluvial <- category_wide %>%
    ggplot(aes(axis1 = BL, axis2 = `Month 3`, axis3 = `Month 6`, axis4 = `Month 9`, axis5 = `Month 12`, y = 1)) +
    geom_alluvium(aes(fill = BL), alpha = 0.72, width = 0.2, na.rm = TRUE) +
    geom_stratum(aes(fill = after_stat(stratum)), width = 0.2, color = "grey35", na.rm = TRUE) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3, min.y = 1, na.rm = TRUE) +
    facet_wrap(~group, ncol = 1, strip.position = "left") +
    scale_x_discrete(limits = time_levels, expand = c(0.08, 0.08)) +
    scale_fill_brewer(palette = "Set2", name = "Dominant category") +
    labs(
      x = "Timepoint", y = "Subjects",
      title = "Biological-category alluvial transitions",
      subtitle = "Dominant pathway states collapsed into interpretable biological classes"
    ) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      strip.placement = "outside",
      strip.background = element_rect(fill = "white", color = "black"),
      strip.text.y.left = element_text(angle = 0, face = "bold")
    )

  ggsave(file.path(out_dir, "GSE193309_pathway_category_alluvial.png"),
         p_category_alluvial, width = 12, height = 10, dpi = 300)
}

category_prop <- dominant_category %>%
  count(group, time_bin, category, name = "n") %>%
  group_by(group, time_bin) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup()

p_category_stream <- category_prop %>%
  ggplot(aes(x = time_bin, y = pct, fill = category, group = category)) +
  geom_area(position = "stack", color = "white", linewidth = 0.2, alpha = 0.9) +
  facet_wrap(~group, ncol = 1) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    x = NULL, y = "Dominant category share",
    fill = "Category",
    title = "Dominant biological category stream over time",
    subtitle = "A compact alternative to pathway-level alluvial plots"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 35, hjust = 1))

ggsave(file.path(out_dir, "GSE193309_pathway_category_stream.png"),
       p_category_stream, width = 10, height = 8, dpi = 300)

overview <- p_category + p_markers + p_category_stream +
  plot_layout(heights = c(0.8, 1.7, 1))
ggsave(file.path(out_dir, "GSE193309_latent_annotation_overview.png"),
       overview, width = 15, height = 18, dpi = 300)

readme <- c(
  "# Latent State Annotation and Clear Transition Plots",
  "",
  "This folder adds interpretability on top of `dynamic_models_all62`.",
  "",
  "## Annotation tables",
  "- `GSE193309_latent_state_annotation_table.tsv`: proposed biological labels and top marker pathways.",
  "- `GSE193309_latent_state_category_scores.tsv`: category-level mean z-scores per latent state.",
  "- `GSE193309_pathway_category_map_all62.tsv`: rule-based category assigned to each pathway.",
  "",
  "## Main figures",
  "- `GSE193309_latent_annotation_overview.png`: combined annotation overview.",
  "- `GSE193309_latent_state_category_annotation_heatmap.png`: state-by-category heatmap.",
  "- `GSE193309_latent_state_top_marker_lollipop.png`: marker pathways defining each state.",
  "- `GSE193309_latent_state_alluvial_annotated.png`: alluvial transitions between annotated latent states.",
  "- `GSE193309_pathway_alluvial_top15_dominant.png`: dominant pathway alluvial with top 15 pathways plus Other.",
  "- `GSE193309_pathway_category_alluvial.png`: clearer alluvial after collapsing pathways into biological categories.",
  "- `GSE193309_pathway_category_stream.png`: compact stream/area plot of category composition over time.",
  "",
  "Interpretation note: pathway-level alluvial plots can become crowded with 62 states. The category alluvial and latent-state alluvial are usually clearer for publication figures."
)
writeLines(readme, file.path(out_dir, "README_latent_annotation_plots.md"))

cat("\nSaved latent annotation and transition plots to:\n", out_dir, "\n", sep = "")
cat("\nProposed latent-state labels:\n")
print(state_annotation %>% select(latent_state, proposed_label, dominant_categories))
