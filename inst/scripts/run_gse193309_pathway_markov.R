suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(here)
  library(scales)
})

fig_dir <- here::here("data", "figures", "gse193309")
out_dir <- here::here("data", "figures", "gse193309", "markov_all62")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

prop_file <- file.path(fig_dir, "GSE193309_pathway_proportions_long.tsv")
if (!file.exists(prop_file)) {
  stop("Missing pathway proportion file: ", prop_file)
}

time_levels <- c("BL", "Month 3", "Month 6", "Month 9", "Month 12")
interval_levels <- paste(head(time_levels, -1), tail(time_levels, -1), sep = " -> ")
group_levels <- c("CTL", "NL", "LS")

prop_df <- read.delim(prop_file, check.names = FALSE) %>%
  mutate(
    time_bin = factor(time_bin, levels = time_levels),
    group = factor(group, levels = group_levels),
    proportion = suppressWarnings(as.numeric(proportion))
  ) %>%
  filter(!is.na(time_bin), !is.na(group), !is.na(proportion))

state_levels <- sort(unique(prop_df$pathway))

# Average duplicate biopsies within subject/group/time before assigning a state.
subject_pathway <- prop_df %>%
  group_by(subject, group, time_bin, pathway) %>%
  summarise(proportion = mean(proportion, na.rm = TRUE), .groups = "drop")

dominant_state <- subject_pathway %>%
  group_by(subject, group, time_bin) %>%
  slice_max(order_by = proportion, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(subject, group, time_bin, dominant_pathway = pathway, proportion)

write.table(
  dominant_state %>% arrange(group, subject, time_bin),
  file.path(out_dir, "GSE193309_markov_dominant_states_all62.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

wide_state <- dominant_state %>%
  select(subject, group, time_bin, dominant_pathway) %>%
  pivot_wider(
    names_from = time_bin,
    values_from = dominant_pathway,
    values_fn = dplyr::first
  )

make_interval_transitions <- function(dat, from_tp, to_tp) {
  dat %>%
    filter(!is.na(.data[[from_tp]]), !is.na(.data[[to_tp]])) %>%
    transmute(
      subject,
      group,
      interval = paste(from_tp, to_tp, sep = " -> "),
      from = .data[[from_tp]],
      to = .data[[to_tp]],
      changed = from != to
    )
}

transition_df <- bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
  make_interval_transitions(wide_state, time_levels[i], time_levels[i + 1])
})) %>%
  mutate(
    interval = factor(interval, levels = interval_levels),
    group = factor(group, levels = group_levels),
    from = factor(from, levels = state_levels),
    to = factor(to, levels = state_levels)
  )

write.table(
  transition_df %>% arrange(group, subject, interval),
  file.path(out_dir, "GSE193309_markov_subject_transitions_all62.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

count_full <- transition_df %>%
  count(group, interval, from, to, name = "n", .drop = FALSE) %>%
  group_by(group, interval, from) %>%
  mutate(
    row_total = sum(n),
    probability = ifelse(row_total > 0, n / row_total, NA_real_)
  ) %>%
  ungroup()

write.table(
  count_full %>% arrange(group, interval, from, to),
  file.path(out_dir, "GSE193309_markov_transition_counts_probabilities_all62.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

overall_full <- transition_df %>%
  count(group, from, to, name = "n", .drop = FALSE) %>%
  group_by(group, from) %>%
  mutate(
    row_total = sum(n),
    probability = ifelse(row_total > 0, n / row_total, NA_real_)
  ) %>%
  ungroup()

write.table(
  overall_full %>% arrange(group, from, to),
  file.path(out_dir, "GSE193309_markov_transition_counts_probabilities_overall_all62.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

summary_by_group_interval <- transition_df %>%
  group_by(group, interval) %>%
  summarise(
    n_transitions = n(),
    n_subjects = n_distinct(subject),
    persistence = mean(!changed),
    switching = mean(changed),
    .groups = "drop"
  )

summary_by_group <- transition_df %>%
  group_by(group) %>%
  summarise(
    n_transitions = n(),
    n_subjects = n_distinct(subject),
    persistence = mean(!changed),
    switching = mean(changed),
    .groups = "drop"
  )

write.table(
  summary_by_group_interval,
  file.path(out_dir, "GSE193309_markov_persistence_by_group_interval.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  summary_by_group,
  file.path(out_dir, "GSE193309_markov_persistence_by_group.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# Compare LS and NL transition structures by permutation over group labels.
transition_distance <- function(dat, group_a, group_b) {
  mat_for <- function(g) {
    x <- dat %>%
      filter(group == g) %>%
      count(from, to, name = "n", .drop = FALSE) %>%
      group_by(from) %>%
      mutate(p = ifelse(sum(n) > 0, n / sum(n), 0)) %>%
      ungroup()
    matrix(x$p, nrow = length(state_levels), byrow = FALSE,
           dimnames = list(state_levels, state_levels))
  }
  sqrt(sum((mat_for(group_a) - mat_for(group_b))^2, na.rm = TRUE))
}

set.seed(193309)
ls_nl_dat <- transition_df %>% filter(group %in% c("LS", "NL"))
observed_distance <- transition_distance(ls_nl_dat, "LS", "NL")
perm_n <- 1000L
perm_dist <- replicate(perm_n, {
  permuted <- ls_nl_dat %>%
    mutate(group = sample(group))
  transition_distance(permuted, "LS", "NL")
})
perm_p <- (sum(perm_dist >= observed_distance) + 1) / (perm_n + 1)

permutation_result <- data.frame(
  comparison = "LS_vs_NL",
  statistic = "Frobenius distance between overall transition probability matrices",
  observed_distance = observed_distance,
  permutations = perm_n,
  p_value = perm_p
)
write.table(
  permutation_result,
  file.path(out_dir, "GSE193309_markov_LS_vs_NL_permutation.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

observed_states <- sort(unique(c(as.character(transition_df$from), as.character(transition_df$to))))
plot_counts <- count_full %>%
  filter(from %in% observed_states, to %in% observed_states, row_total > 0, n > 0) %>%
  mutate(
    from = factor(as.character(from), levels = observed_states),
    to = factor(as.character(to), levels = observed_states)
  )

p_heat_interval <- ggplot(plot_counts, aes(x = to, y = from, fill = probability)) +
  geom_tile(color = "white", linewidth = 0.15) +
  geom_text(aes(label = percent(probability, accuracy = 1)), size = 2.1) +
  facet_grid(group ~ interval) +
  scale_fill_gradient(low = "white", high = "#2166AC", labels = percent_format()) +
  labs(
    x = "Next dominant pathway",
    y = "Current dominant pathway",
    fill = "P(next | current)",
    title = "Time-specific Markov transition probabilities",
    subtitle = "State space uses all 62 scored gene sets; heatmap displays observed dominant states"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
    strip.background = element_rect(fill = "white", color = "black")
  )

ggsave(
  file.path(out_dir, "GSE193309_markov_transition_heatmap_by_interval.png"),
  p_heat_interval, width = 22, height = 12, dpi = 300
)

overall_plot <- overall_full %>%
  filter(from %in% observed_states, to %in% observed_states, row_total > 0, n > 0) %>%
  mutate(
    from = factor(as.character(from), levels = observed_states),
    to = factor(as.character(to), levels = observed_states)
  )

p_heat_overall <- ggplot(overall_plot, aes(x = to, y = from, fill = probability)) +
  geom_tile(color = "white", linewidth = 0.15) +
  geom_text(aes(label = percent(probability, accuracy = 1)), size = 2.3) +
  facet_wrap(~group, ncol = 3) +
  scale_fill_gradient(low = "white", high = "#B2182B", labels = percent_format()) +
  labs(
    x = "Next dominant pathway",
    y = "Current dominant pathway",
    fill = "P(next | current)",
    title = "Overall Markov transition probabilities by group",
    subtitle = "Pooled across BL -> Month 3 -> Month 6 -> Month 9 -> Month 12"
  ) +
  theme_bw(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
    strip.background = element_rect(fill = "white", color = "black")
  )

ggsave(
  file.path(out_dir, "GSE193309_markov_transition_heatmap_overall.png"),
  p_heat_overall, width = 16, height = 10, dpi = 300
)

p_switch <- summary_by_group_interval %>%
  ggplot(aes(x = interval, y = switching, fill = group)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = percent(switching, accuracy = 1)),
            position = position_dodge(width = 0.75),
            vjust = -0.25, size = 3) +
  scale_y_continuous(labels = percent_format(), limits = c(0, 1)) +
  scale_fill_manual(values = c(CTL = "grey45", NL = "#1b9e77", LS = "#d95f02")) +
  labs(
    x = "Interval",
    y = "Switching probability",
    fill = "Group",
    title = "Dominant-pathway switching over time",
    subtitle = "Switching = dominant pathway changes between consecutive timepoints"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(
  file.path(out_dir, "GSE193309_markov_switching_probability_by_interval.png"),
  p_switch, width = 10, height = 5, dpi = 300
)

cat("\nSaved Markov outputs to:\n", out_dir, "\n", sep = "")
cat("\nSummary by group:\n")
print(summary_by_group)
cat("\nLS vs NL permutation test:\n")
print(permutation_result)
