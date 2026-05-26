#' Plot GSVA Spaghetti Plot
#'
#' @description
#' Creates a spaghetti plot showing longitudinal pathway score trajectories
#' for individual subjects, with group mean overlay. When \code{pathways} is
#' supplied (a vector of pathway names), the function facets by pathway.
#'
#' @param score_df Data frame with columns: subject, group, time_bin, pathway, score.
#' @param pathway Character. Single pathway to plot (ignored if \code{pathways}
#'   is supplied).
#' @param pathways Character vector. Multiple pathways to facet. When supplied,
#'   \code{pathway} is ignored.
#' @param group_colors Named vector of colors for groups (default: CTL=grey45,
#'   NL="#1b9e77", LS="#d95f02").
#' @param point_alpha Alpha for individual points (default: 0.4).
#' @param line_alpha Alpha for individual lines (default: 0.3).
#' @param ncol Integer. Number of facet columns when \code{pathways} is used
#'   (default: 1).
#'
#' @return ggplot object.
#'
#' @export
plot_gsva_spaghetti <- function(score_df, pathway = NULL, pathways = NULL,
                                group_colors = c(CTL = "grey45",
                                                 NL = "#1b9e77",
                                                 LS = "#d95f02"),
                                point_alpha = 0.4, line_alpha = 0.3,
                                ncol = 1) {
  # Determine which pathways to plot
  if (!is.null(pathways)) {
    pw_vec <- pathways
    do_facet <- TRUE
  } else if (!is.null(pathway)) {
    pw_vec <- pathway
    do_facet <- FALSE
  } else {
    stop("Must supply either 'pathway' (single) or 'pathways' (vector).")
  }

  dat <- score_df %>%
    dplyr::filter(.data$pathway %in% pw_vec) %>%
    dplyr::mutate(pathway = factor(.data$pathway, levels = pw_vec)) %>%
    # Rename 'group' column to avoid aesthetic conflict with aes(group = ...)
    dplyr::rename(cohort_group = dplyr::any_of("group"))

  if (nrow(dat) == 0) {
    message("No data matched the requested pathway(s).")
    return(NULL)
  }

  # Compute group means
  group_means <- dat %>%
    dplyr::group_by(pathway, cohort_group, time_bin) %>%
    dplyr::summarise(mean_score = mean(score, na.rm = TRUE), .groups = "drop")

  # Ensure subject names are unique per cohort for line tracing
  dat <- dat %>%
    dplyr::mutate(subject_line_id = paste(.data$cohort_group, .data$subject, sep = "_"))

  # Create plot - use subject_line_id for the group aesthetic so each
  # subject gets its own line, unaffected by the 'group' data column.
  p <- ggplot2::ggplot(
    dat,
    ggplot2::aes(x = time_bin, y = score, group = subject_line_id)
  ) +
    ggplot2::geom_line(alpha = line_alpha, color = "grey40") +
    ggplot2::geom_point(
      ggplot2::aes(color = cohort_group),
      alpha = point_alpha, size = 2.5
    ) +
    ggplot2::geom_line(
      data = group_means,
      ggplot2::aes(x = time_bin, y = mean_score,
                   group = cohort_group, color = cohort_group),
      linewidth = 1.2, inherit.aes = FALSE
    ) +
    ggplot2::geom_point(
      data = group_means,
      ggplot2::aes(x = time_bin, y = mean_score, color = cohort_group),
      size = 3.5, inherit.aes = FALSE
    ) +
    ggplot2::scale_color_manual(values = group_colors) +
    ggplot2::labs(
      x = NULL, y = "GSVA score",
      title = if (do_facet) "Longitudinal pathway trajectories" else
        paste("Longitudinal trajectory:", pw_vec[1]),
      subtitle = "Individual trajectories with group means"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)
    )

  if (do_facet) {
    p <- p + ggplot2::facet_wrap(~ pathway, ncol = ncol, scales = "free_y")
  }

  p
}

#' Plot Pathway Score Heatmap
#'
#' @description
#' Creates a heatmap of pathway scores across subjects and timepoints.
#'
#' @param score_wide Data frame with samples as rows and pathways as columns.
#'   Should include metadata columns (subject, group, time_bin).
#' @param annotate_by Character. Column to use for row annotation (default: "group").
#' @param n_pathways Integer. Max pathways to show (default: 30).
#' @param cluster_rows Logical. Whether to cluster rows (default: TRUE).
#' @param cluster_cols Logical. Whether to cluster columns (default: FALSE).
#'
#' @return ggplot object.
#'
#' @export
plot_pathway_heatmap <- function(score_wide, annotate_by = "group",
                               n_pathways = 30, cluster_rows = TRUE,
                               cluster_cols = FALSE) {
  # Identify pathway columns
  meta_cols <- c("subject", "group", "time_bin", "time_num", "sample", "row_id")
  pathway_cols <- setdiff(colnames(score_wide), meta_cols)

  # Select top variable pathways if too many
  if (length(pathway_cols) > n_pathways) {
    var_scores <- apply(score_wide[, pathway_cols], 2, stats::sd, na.rm = TRUE)
    pathway_cols <- names(sort(var_scores, decreasing = TRUE))[seq_len(n_pathways)]
  }

  # Prepare data
  plot_df <- score_wide %>%
    dplyr::mutate(
      row_label = paste(subject, group, time_bin, sep = " | ")
    ) %>%
    dplyr::select(row_label, dplyr::all_of(annotate_by), dplyr::all_of(pathway_cols)) %>%
    tidyr::pivot_longer(-c(row_label, dplyr::all_of(annotate_by)),
                        names_to = "pathway", values_to = "score")

  # Order rows if clustering
  if (cluster_rows) {
    mat <- as.matrix(score_wide[, pathway_cols])
    row_ord <- stats::hclust(stats::dist(mat))$order
    row_levels <- unique(plot_df$row_label)[row_ord]
    plot_df$row_label <- factor(plot_df$row_label, levels = row_levels)
  }

  # Order columns if clustering
  if (cluster_cols) {
    col_ord <- stats::hclust(stats::dist(t(score_wide[, pathway_cols])))$order
    plot_df$pathway <- factor(plot_df$pathway, levels = pathway_cols[col_ord])
  }

  # Create plot
  ggplot2::ggplot(plot_df, ggplot2::aes(x = pathway, y = row_label, fill = score)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.1) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0
    ) +
    ggplot2::labs(
      x = NULL, y = NULL, fill = "Score",
      title = "Pathway score heatmap"
    ) +
    ggplot2::theme_bw(base_size = 8) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 60, hjust = 1),
      axis.text.y = ggplot2::element_blank()
    )
}

#' Plot Proportion Bar Chart
#'
#' @description
#' Creates a bar chart showing pathway proportions by group and time.
#'
#' @param prop_df Data frame with columns: group, time_bin, pathway, proportion.
#' @param facet_by Character. Variable to facet by (default: "pathway").
#' @param n_facets Integer. Maximum facets to show (default: 12).
#' @param group_colors Named vector of colors for groups.
#' @param style Character. Use grouped or stacked bars (default: "grouped").
#' @param show_labels Logical. Show percent labels on stacked bars
#'   (default: FALSE).
#' @param min_pct Numeric. Minimum proportion required before drawing a label
#'   on stacked bars (default: 0.05).
#' @param pathways_subset Optional character vector of pathways to plot.
#'
#' @return ggplot object.
#'
#' @export
plot_proportion_bars <- function(prop_df, facet_by = "pathway",
                                 n_facets = 12,
                                 group_colors = c(CTL = "grey45",
                                                  NL = "#1b9e77",
                                                  LS = "#d95f02"),
                                 style = c("grouped", "stacked"),
                                 show_labels = FALSE,
                                 min_pct = 0.05,
                                 pathways_subset = NULL) {
  style <- match.arg(style)

  # Filter to specific pathways if requested
  if (!is.null(pathways_subset)) {
    prop_df <- prop_df %>%
      dplyr::filter(pathway %in% pathways_subset)
  }

  # Select top pathways if too many
  pathways <- unique(prop_df$pathway)
  if (length(pathways) > n_facets) {
    top_prop <- prop_df %>%
      dplyr::group_by(pathway) %>%
      dplyr::summarise(max_prop = max(proportion), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(max_prop)) %>%
      dplyr::slice_head(n = n_facets)

    prop_df <- prop_df %>%
      dplyr::filter(pathway %in% top_prop$pathway)
  }

  # Create plot
  p <- ggplot2::ggplot(prop_df,
                  ggplot2::aes(x = time_bin, y = proportion, fill = group))

  if (style == "stacked") {
    p <- p + ggplot2::geom_col(width = 0.82, color = "white", linewidth = 0.15)

    if (show_labels) {
      prop_df <- prop_df %>%
        dplyr::mutate(pct_lab = ifelse(proportion >= min_pct,
                                       sprintf("%.0f%%", proportion * 100), ""))
      p <- p + ggplot2::geom_text(
        data = prop_df,
        ggplot2::aes(x = time_bin, y = proportion, label = pct_lab, group = group),
        position = ggplot2::position_stack(vjust = 0.5),
        inherit.aes = FALSE,
        size = 2.6, color = "white", fontface = "bold"
      )
    }
  } else {
    p <- p + ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7)
  }

  p + ggplot2::scale_fill_manual(values = group_colors) +
    ggplot2::scale_y_continuous(labels = scales::percent,
                                expand = if (style == "stacked") c(0, 0) else ggplot2::waiver()) +
    ggplot2::facet_wrap(stats::as.formula(paste("~", facet_by)), ncol = 3, scales = "free_y") +
    ggplot2::labs(
      x = NULL, y = "Proportion",
      title = "Pathway proportions by group and time"
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 40, hjust = 1)
    )
}

#' Plot Transition Area Chart
#'
#' @description
#' Creates a stacked area chart showing transition dynamics between states.
#'
#' @param transition_summary Data frame from build_markov_transitions$summary_by_group_interval
#'   or similar with group, interval, persistence, switching.
#' @param group_colors Named vector of colors for groups.
#' @param group_labels Named vector of facet labels for groups.
#'
#' @return ggplot object.
#'
#' @export
plot_transition_area <- function(transition_summary,
                                 group_colors = c(CTL = "grey45",
                                                  NL = "#1b9e77",
                                                  LS = "#d95f02"),
                                 group_labels = c(CTL = "Control",
                                                  NL = "Non-Lesional",
                                                  LS = "Lesional")) {
  # Derive state count from persistence + switching rows
  n_states <- length(unique(transition_summary$from))
  
  plot_df <- transition_summary %>%
    tidyr::pivot_longer(c(persistence, switching),
                        names_to = "metric", values_to = "value") %>%
    dplyr::mutate(
      metric = factor(metric, levels = c("persistence", "switching"),
                      labels = c("Staying in same state", "Switching to new state")),
      group = factor(group, levels = names(group_labels), labels = group_labels)
    )

  ggplot2::ggplot(plot_df,
                  ggplot2::aes(x = interval, y = value, fill = metric, group = metric)) +
    ggplot2::geom_area(position = "stack", alpha = 0.85, color = "white", linewidth = 0.3) +
    ggplot2::facet_wrap(~ group, ncol = 1, strip.position = "left") +
    ggplot2::scale_fill_manual(
      values = c("Staying in same state" = "#2c7bb6", "Switching to new state" = "#d7191c"),
      name = NULL
    ) +
    ggplot2::scale_y_continuous(labels = scales::percent, expand = c(0, 0.01),
                                limits = c(0, 1)) +
    ggplot2::labs(
      x = NULL, y = "Proportion of transitions",
      title = "Pathway state transition dynamics",
      subtitle = paste("First-order Markov chain -", n_states, "dominant pathway states tracked over time"),
      caption = "Persistence = pathway remains dominant at next timepoint. Switching = pathway changes to a different dominant state."
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, size = 9),
      strip.background = ggplot2::element_rect(fill = "white", color = "grey60"),
      strip.text = ggplot2::element_text(face = "bold", size = 10),
      legend.position = "bottom",
      legend.key.size = ggplot2::unit(0.8, "cm"),
      plot.caption = ggplot2::element_text(size = 8, color = "grey50", face = "italic")
    )
}

#' Plot Dominant Pathway Alluvial
#'
#' @description
#' Creates an alluvial diagram showing transitions between dominant pathway
#' states across timepoints.
#'
#' @param dominant_states Data frame with columns: subject, group, time_bin,
#'   dominant_pathway (or dominant_state).
#' @param time_levels Character vector of ordered time levels.
#' @param top_n Integer. Number of top pathways to show (default: 15).
#'   Remaining pathways are collapsed to "Other".
#' @param group_colors Named vector of group colors (unused, kept for API
#'   compatibility).
#' @param palette Character. Viridis palette option for pathway fill
#'   (default: "D").
#'
#' @return ggplot object (if ggalluvial available) or message.
#'
#' @export
plot_dominant_alluvial <- function(dominant_states, time_levels,
                                   top_n = 12,
                                   group_colors = c(CTL = "grey45",
                                                    NL = "#1b9e77",
                                                    LS = "#d95f02"),
                                   palette = "D") {
  if (!requireNamespace("ggalluvial", quietly = TRUE)) {
    message("ggalluvial package required for alluvial plots.")
    return(NULL)
  }

  state_col <- if ("dominant_pathway" %in% colnames(dominant_states))
    "dominant_pathway" else "dominant_state"

  # Get top pathways by overall frequency, collapse remainder
  top_states <- dominant_states %>%
    dplyr::count(.data[[state_col]], sort = TRUE) %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::pull(.data[[state_col]])

  dominant_states <- dominant_states %>%
    dplyr::mutate(state_plot = ifelse(
      .data[[state_col]] %in% top_states,
      as.character(.data[[state_col]]),
      "Other"
    ))

  # Build wide format ensuring complete trajectories only
  plot_wide <- dominant_states %>%
    dplyr::select(subject, group, time_bin, state_plot) %>%
    dplyr::mutate(time_bin = factor(time_bin, levels = time_levels)) %>%
    tidyr::pivot_wider(
      names_from  = time_bin,
      values_from = state_plot,
      values_fn   = dplyr::first
    ) %>%
    dplyr::filter(dplyr::if_all(dplyr::all_of(time_levels), ~ !is.na(.x)))

  if (nrow(plot_wide) == 0) {
    message("No complete trajectories found across all timepoints.")
    return(NULL)
  }

  # Fixed state ordering: alphabetical except "Other" at end
  state_levels_all <- sort(unique(unlist(plot_wide[, time_levels])))
  if ("Other" %in% state_levels_all) {
    state_levels_all <- c(setdiff(state_levels_all, "Other"), "Other")
  }

  plot_wide <- plot_wide %>%
    dplyr::mutate(dplyr::across(
      dplyr::all_of(time_levels),
      ~ factor(.x, levels = state_levels_all)
    ))

  # Build axis mapping dynamically
  time_syms  <- lapply(time_levels, rlang::sym)
  axis_names <- paste0("axis", seq_along(time_levels))
  axis_args  <- rlang::set_names(time_syms, axis_names)

  # Compute flows data for annotation
  flows_df <- dplyr::bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
    t_from <- time_levels[i]
    t_to   <- time_levels[i + 1]
    plot_wide %>%
      dplyr::group_by(.data[[t_from]], .data[[t_to]]) %>%
      dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
      dplyr::filter(n >= 2) %>%
      dplyr::rename(from = 1, to = 2)
  }))

  rlang::inject(
    ggplot2::ggplot(plot_wide, ggplot2::aes(!!!axis_args)) +
      ggalluvial::geom_alluvium(
        ggplot2::aes(fill = .data[[time_levels[1]]]),
        alpha = 0.78, width = 0.2, na.rm = TRUE,
        color = "white", linewidth = 0.15
      ) +
      ggalluvial::geom_stratum(
        width = 0.2, color = "grey40", linewidth = 0.3,
        fill = "grey95", na.rm = TRUE
      ) +
      ggplot2::geom_text(
        stat = ggalluvial::StatStratum,
        ggplot2::aes(label = ggplot2::after_stat(stratum)),
        size = 2.8, min.y = 2, na.rm = TRUE
      ) +
      ggplot2::facet_wrap(~ group, ncol = 1, strip.position = "left",
                          labeller = ggplot2::labeller(
                            group = c(CTL = "Control", NL = "Non-Lesional", LS = "Lesional")
                          )) +
      ggplot2::scale_x_discrete(limits = time_levels, expand = c(0.06, 0.06)) +
      ggplot2::scale_fill_viridis_d(
        option = palette, end = 0.9, direction = 1,
        name = "Pathway at\nbaseline"
      ) +
      ggplot2::labs(
        x = "Timepoint", y = "Number of subjects",
        title = "Dominant pathway transitions across timepoints",
        subtitle = paste("Top", top_n, "pathways by overall frequency; remainder collapsed to 'Other'"),
        caption = "Each flow band traces a group of subjects sharing the same pathway at consecutive timepoints."
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank(),
        strip.background = ggplot2::element_rect(fill = "white", color = "grey50"),
        strip.text = ggplot2::element_text(face = "bold", size = 10),
        legend.position = "right",
        legend.key.size = ggplot2::unit(0.6, "cm"),
        plot.caption = ggplot2::element_text(size = 8, color = "grey50", face = "italic")
      )
  )
}

#' Plot Dominant Pathway Frequency Bar Chart
#'
#' @description
#' Stacked bar chart showing the proportion of subjects for whom each pathway
#' is dominant at each timepoint, faceted by group. Percent labels are shown
#' on segments with >= 5% share.
#'
#' @param dominant_df Data frame with columns: subject, group, time_bin,
#'   dominant_pathway.
#' @param time_levels Character vector of ordered time levels.
#' @param group_levels Character vector of ordered group levels
#'   (default: c("CTL", "NL", "LS")).
#' @param palette Character. Viridis palette option (default: "D").
#' @param min_pct Numeric. Minimum percentage to display label (default: 0.05).
#'
#' @return ggplot object.
#'
#' @export
plot_dominant_pathway_bar <- function(dominant_df, time_levels,
                                       group_levels = c("CTL", "NL", "LS"),
                                       palette = "D",
                                       min_pct = 0.05) {
  state_col <- if ("dominant_pathway" %in% colnames(dominant_df))
    "dominant_pathway" else "dominant_state"

  dom_freq <- dominant_df %>%
    dplyr::mutate(
      time_bin = factor(.data$time_bin, levels = time_levels),
      group    = factor(.data$group,    levels = group_levels)
    ) %>%
    dplyr::group_by(group, time_bin, .data[[state_col]]) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(group, time_bin) %>%
    dplyr::mutate(
      pct   = n / sum(n),
      label = ifelse(pct >= min_pct, sprintf("%.0f%%", pct * 100), "")
    ) %>%
    dplyr::ungroup()

  n_pathways <- dplyr::n_distinct(dom_freq[[state_col]])

  dom_freq %>%
    ggplot2::ggplot(ggplot2::aes(x = time_bin, y = pct,
                                  fill = .data[[state_col]])) +
    ggplot2::geom_col(width = 0.8, color = "white", linewidth = 0.15) +
    ggplot2::geom_text(
      ggplot2::aes(label = label),
      position = ggplot2::position_stack(vjust = 0.5),
      size = 2.8, color = "white", fontface = "bold"
    ) +
    ggplot2::facet_wrap(~ group, ncol = length(group_levels)) +
    ggplot2::scale_y_continuous(
      labels = scales::percent_format(),
      expand = c(0, 0), limits = c(0, 1.002)
    ) +
    ggplot2::scale_fill_viridis_d(option = palette, end = 0.9,
                                   name = "Dominant\npathway") +
    ggplot2::labs(
      x = "Timepoint", y = "% of subjects",
      title = "Dominant pathway frequency over time",
      subtitle = paste(n_pathways, "pathways tracked across",
                       length(time_levels), "timepoints"),
      caption = "Each column = % of subjects for whom this pathway had the highest relative activity."
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "white", color = "grey40"),
      strip.text       = ggplot2::element_text(face = "bold", size = 9),
      panel.grid       = ggplot2::element_blank(),
      axis.text.x      = ggplot2::element_text(angle = 35, hjust = 1, size = 8),
      legend.position  = "right",
      legend.key.size  = ggplot2::unit(0.5, "cm"),
      plot.caption     = ggplot2::element_text(size = 7.5, color = "grey50", face = "italic")
    )
}

#' Plot Transition Network
#'
#' @description
#' Creates a network visualization of transition dependencies between pathways.
#'
#' @param transition_matrix Matrix or data frame of transition coefficients
#'   or probabilities (pathway x pathway).
#' @param threshold Numeric. Minimum absolute value to include edge (default: 0.1).
#' @param n_edges Integer. Maximum edges to show (default: 50).
#' @param edge_colors Named vector of colors for positive/negative edges.
#'
#' @return ggplot object (if igraph and ggraph available) or message.
#'
#' @export
plot_transition_network <- function(transition_matrix, threshold = 0.1,
                                    n_edges = 50,
                                    edge_colors = c(positive = "#B2182B",
                                                    negative = "#2166AC")) {
  if (!requireNamespace("igraph", quietly = TRUE) ||
      !requireNamespace("ggraph", quietly = TRUE)) {
    message("igraph and ggraph required. Install with: install.packages(c('igraph', 'ggraph'))")
    return(NULL)
  }

  # Convert matrix to edge list
  if (is.matrix(transition_matrix)) {
    edge_df <- as.data.frame(transition_matrix) %>%
      tibble::rownames_to_column("from") %>%
      tidyr::pivot_longer(-from, names_to = "to", values_to = "coefficient") %>%
      dplyr::filter(abs(coefficient) >= threshold, from != to) %>%
      dplyr::arrange(dplyr::desc(abs(coefficient))) %>%
      dplyr::slice_head(n = n_edges) %>%
      dplyr::mutate(
        sign = ifelse(coefficient > 0, "positive", "negative"),
        weight = pmax(abs(coefficient), .Machine$double.eps)
      )
  } else {
    edge_df <- transition_matrix %>%
      dplyr::mutate(coefficient = .data$weight) %>%
      dplyr::filter(abs(coefficient) >= threshold) %>%
      dplyr::arrange(dplyr::desc(abs(coefficient))) %>%
      dplyr::slice_head(n = n_edges) %>%
      dplyr::mutate(
        sign = ifelse(coefficient > 0, "positive", "negative"),
        weight = pmax(abs(coefficient), .Machine$double.eps)
      )
  }

  if (nrow(edge_df) == 0) {
    message("No edges meet threshold criteria")
    return(NULL)
  }

  # Build graph
  graph <- igraph::graph_from_data_frame(edge_df, directed = TRUE)

  # Create plot
  ggraph::ggraph(graph, layout = "fr") +
    ggraph::geom_edge_link(
      ggplot2::aes(edge_width = abs(coefficient), edge_color = sign),
      arrow = ggplot2::arrow(length = ggplot2::unit(2.2, "mm")),
      end_cap = ggraph::circle(2.5, "mm"),
      alpha = 0.75
    ) +
    ggraph::geom_node_point(size = 4, color = "grey15") +
    ggraph::geom_node_text(ggplot2::aes(label = name),
                           repel = TRUE, size = 3) +
    ggraph::scale_edge_color_manual(values = edge_colors) +
    ggraph::scale_edge_width(range = c(0.3, 1.8), guide = "none") +
    ggplot2::labs(
      title = "Pathway transition network",
      subtitle = paste("Top", nrow(edge_df), "transition dependencies"),
      edge_color = "Sign"
    ) +
    ggraph::theme_graph(base_size = 10)
}

#' Plot Sparse Network
#'
#' @description
#' Visualizes edges from sparse VAR or other sparse network models.
#'
#' @param edge_df Data frame with columns: from, to, weight (or coefficient).
#' @param threshold Numeric. Minimum absolute weight for inclusion (default: 0).
#' @param n_edges Integer. Maximum edges to show (default: 45).
#' @param layout Character. Graph layout algorithm (default: "fr").
#'
#' @return ggplot object or NULL.
#'
#' @export
plot_sparse_network <- function(edge_df, threshold = 0, n_edges = 45,
                              layout = "fr") {
  if (!requireNamespace("igraph", quietly = TRUE) ||
      !requireNamespace("ggraph", quietly = TRUE)) {
    message("igraph and ggraph required")
    return(NULL)
  }

  # Filter and prepare edges
  plot_edges <- edge_df %>%
    dplyr::mutate(
      coefficient = .data$weight,
      weight = pmax(abs(.data$weight), .Machine$double.eps)
    ) %>%
    dplyr::filter(abs(coefficient) > threshold) %>%
    dplyr::arrange(dplyr::desc(abs(coefficient))) %>%
    dplyr::slice_head(n = n_edges) %>%
    dplyr::mutate(sign = ifelse(coefficient > 0, "positive", "negative"))

  if (nrow(plot_edges) == 0) {
    message("No edges to plot after filtering")
    return(NULL)
  }

  # Build and plot
  graph <- igraph::graph_from_data_frame(plot_edges, directed = TRUE)

  ggraph::ggraph(graph, layout = layout) +
    ggraph::geom_edge_link(
      ggplot2::aes(edge_width = abs(coefficient), edge_color = sign),
      arrow = ggplot2::arrow(length = ggplot2::unit(2.2, "mm")),
      end_cap = ggraph::circle(2.5, "mm"),
      alpha = 0.75
    ) +
    ggraph::geom_node_point(size = 4, color = "grey15") +
    ggraph::geom_node_text(ggplot2::aes(label = name), repel = TRUE, size = 3) +
    ggraph::scale_edge_color_manual(
      values = c(positive = "#B2182B", negative = "#2166AC")
    ) +
    ggraph::scale_edge_width(range = c(0.3, 1.8), guide = "none") +
    ggplot2::labs(
      title = "Sparse pathway network",
      edge_color = "Sign"
    ) +
    ggraph::theme_graph(base_size = 10)
}

#' Plot PCA Trajectory Map
#'
#' @description
#' Visualizes subject trajectories in PCA latent space.
#'
#' @param pca_result List from prcomp with x (scores), rotation (loadings).
#' @param metadata Data frame with subject, group, time_bin for coloring.
#'   The column named \code{group} is renamed internally to avoid aesthetic
#'   conflicts.
#' @param pc_x Integer. PC for x-axis (default: 1).
#' @param pc_y Integer. PC for y-axis (default: 2).
#' @param show_centroids Logical. Show group-time centroids (default: TRUE).
#' @param group_colors Named vector of group colors.
#'
#' @return ggplot object.
#'
#' @export
plot_trajectory_map <- function(pca_result, metadata, pc_x = 1, pc_y = 2,
                              show_centroids = TRUE,
                              group_colors = c(CTL = "grey45",
                                               NL = "#1b9e77",
                                               LS = "#d95f02")) {
  # Build plotting data
  scores <- as.data.frame(pca_result$x[, c(pc_x, pc_y)])
  colnames(scores) <- c("PC1", "PC2")

  plot_df <- cbind(scores, metadata) %>%
    # Avoid aes(group = ...) conflict with data column named 'group'
    dplyr::rename(cohort_group = dplyr::any_of("group")) %>%
    dplyr::mutate(subject_line_id = paste(.data$cohort_group, .data$subject, sep = "_"))

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = PC1, y = PC2, color = cohort_group,
                 group = subject_line_id)
  ) +
    ggplot2::geom_point(ggplot2::aes(shape = time_bin), alpha = 0.6, size = 2.5) +
    ggplot2::geom_line(alpha = 0.3) +
    ggplot2::scale_color_manual(values = group_colors) +
    ggplot2::labs(
      x = paste0("PC", pc_x, " (",
                 round(pca_result$sdev[pc_x]^2 / sum(pca_result$sdev^2) * 100, 1), "%)"),
      y = paste0("PC", pc_y, " (",
                 round(pca_result$sdev[pc_y]^2 / sum(pca_result$sdev^2) * 100, 1), "%)"),
      color = "Group",
      title = "PCA trajectory map",
      subtitle = "Subject pathways in latent space"
    ) +
    ggplot2::theme_bw(base_size = 10)

  if (show_centroids) {
    centroids <- plot_df %>%
      dplyr::group_by(cohort_group, time_bin) %>%
      dplyr::summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")

    p <- p + ggplot2::geom_point(
      data = centroids,
      ggplot2::aes(x = PC1, y = PC2),
      size = 5, shape = 18, inherit.aes = FALSE
    )
  }

  p
}


#' Animate PCA Trajectory over Timepoints
#'
#' @description
#' Creates a gganimate animation of subject trajectories in PCA latent space,
#' revealing transitions one timepoint at a time. The animation traces each
#' subject's movement and builds the full trajectory progressively.
#'
#' @param pca_result List from \code{\link[stats]{prcomp}}.
#' @param metadata Data frame with subject, group, time_bin columns.
#'   The \code{group} column is renamed internally.
#' @param pc_x Integer. PC for x-axis (default: 1).
#' @param pc_y Integer. PC for y-axis (default: 2).
#' @param group_colors Named vector of group colors.
#' @param nframes Integer. Number of animation frames (default: 120).
#' @param fps Integer. Frames per second (default: 10).
#' @param show_trails Logical. If TRUE, draw fading trails behind each
#'   subject (default: TRUE).
#'
#' @return A gganimate object (gif_image or similar). Save with
#'   \code{gganimate::anim_save("file.gif", obj)}.
#'
#' @details
#' Requires the \strong{gganimate} and \strong{gifski} packages.
#' The animation uses \code{transition_reveal(time_idx)} to sequentially
#' reveal points along each subject's trajectory, creating a smooth sense
#' of progression across timepoints.
#'
#' @export
plot_trajectory_animation <- function(
    pca_result, metadata, pc_x = 1, pc_y = 2,
    group_colors = c(CTL = "#2E86AB", NL = "#A23B72", LS = "#F18F01"),
    nframes = 120, fps = 10, show_trails = TRUE) {

  if (!requireNamespace("gganimate", quietly = TRUE)) {
    stop("gganimate package required. Install with: install.packages('gganimate')")
  }

  # Build scores
  scores <- as.data.frame(pca_result$x[, c(pc_x, pc_y)])
  colnames(scores) <- c("PC1", "PC2")

  df <- cbind(scores, metadata) %>%
    dplyr::rename(cohort_group = dplyr::any_of("group"))

  # Assign a numeric time index for transition_reveal
  time_levels <- c("BL", "Month 3", "Month 6")
  if ("time_bin" %in% names(df)) {
    df$time_idx <- match(df$time_bin, time_levels)
  } else if ("time_num" %in% names(df)) {
    df$time_idx <- as.numeric(factor(df$time_num))
  } else {
    stop("metadata must contain 'time_bin' or 'time_num' column")
  }

  # Order rows: subjects appear in a consistent order across frames
  df <- df %>%
    dplyr::arrange(.data$subject, .data$time_idx) %>%
    dplyr::mutate(subject_line_id = paste(.data$cohort_group,
                                          .data$subject, sep = "_"))

  var_pcx <- round(pca_result$sdev[pc_x]^2 /
                     sum(pca_result$sdev^2) * 100, 1)
  var_pcy <- round(pca_result$sdev[pc_y]^2 /
                     sum(pca_result$sdev^2) * 100, 1)

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = PC1, y = PC2, color = cohort_group,
                 group = subject_line_id)
  ) +
    ggplot2::geom_point(alpha = 0.55, size = 3) +
    ggplot2::scale_color_manual(values = group_colors) +
    ggplot2::labs(
      x = paste0("PC", pc_x, " (", var_pcx, "%)"),
      y = paste0("PC", pc_y, " (", var_pcy, "%)"),
      color = "Group",
      title = "PCA trajectory animation",
      subtitle = "Time: {df$time_bin[which.min(abs(df$time_idx - frame_along))]}"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank()
    )

  if (show_trails) {
    p <- p + gganimate::shadow_wake(
      wake_length = 0.25,
      alpha = 0.4,
      wrap = FALSE
    )
  }

  anim <- p + gganimate::transition_reveal(.data$time_idx)

  gganimate::animate(
    anim,
    nframes  = nframes,
    fps      = fps,
    width    = 800,
    height   = 700,
    renderer = gganimate::gifski_renderer()
  )
}


#' Plot PCA Loading Biplot
#'
#' @description
#' Creates a biplot showing both samples and pathway loadings in PCA space.
#'
#' @param pca_result List from prcomp.
#' @param pathways Character vector of pathway names (corresponding to loadings).
#' @param n_loadings Integer. Number of top loadings to label (default: 15).
#' @param pc_x Integer. PC for x-axis (default: 1).
#' @param pc_y Integer. PC for y-axis (default: 2).
#'
#' @return ggplot object.
#'
#' @export
plot_loading_biplot <- function(pca_result, pathways, n_loadings = 15,
                             pc_x = 1, pc_y = 2) {
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    message("ggrepel recommended for biplot labels")
  }

  # Sample scores
  scores <- as.data.frame(pca_result$x[, c(pc_x, pc_y)])
  colnames(scores) <- c("Dim1", "Dim2")

  # Loadings
  load_mat <- as.data.frame(pca_result$rotation[, c(pc_x, pc_y)])
  colnames(load_mat) <- c("Dim1", "Dim2")
  load_mat$pathway <- pathways

  # Scale loadings for visibility
  load_scale <- max(abs(scores)) / max(abs(load_mat[, 1:2])) * 0.7
  load_mat$Dim1 <- load_mat$Dim1 * load_scale
  load_mat$Dim2 <- load_mat$Dim2 * load_scale

  # Select top loadings
  load_mat$loading_magnitude <- sqrt(load_mat$Dim1^2 + load_mat$Dim2^2)
  top_load <- load_mat %>%
    dplyr::arrange(dplyr::desc(loading_magnitude)) %>%
    dplyr::slice_head(n = n_loadings)

  # Create plot
  ggplot2::ggplot() +
    ggplot2::geom_point(data = scores, ggplot2::aes(x = Dim1, y = Dim2),
                       alpha = 0.4, color = "grey40") +
    ggplot2::geom_segment(data = top_load,
                        ggplot2::aes(x = 0, y = 0, xend = Dim1, yend = Dim2),
                        arrow = ggplot2::arrow(length = ggplot2::unit(3, "mm")),
                        color = "#B2182B", alpha = 0.7) +
    ggrepel::geom_text_repel(data = top_load,
                             ggplot2::aes(x = Dim1, y = Dim2, label = pathway),
                             size = 3, color = "#B2182B") +
    ggplot2::labs(
      x = paste0("PC", pc_x), y = paste0("PC", pc_y),
      title = "PCA biplot: samples and pathway loadings"
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::coord_fixed()
}

#' Plot Optimal Transport Distribution Shift
#'
#' @description
#' Visualizes optimal transport / total-variation distribution shift between
#' pathway states. Auto-detects input type:
#' \itemize{
#'   \item TV-distance data (from \code{\link{compute_tv_distribution_shift}}):
#'         bar chart of total variation by group x interval.
#'   \item OT flow data (from \code{\link{compute_longitudinal_ot_flows}}):
#'         heatmap of pathway-to-pathway transported mass.
#' }
#'
#' @param transport_df Data frame: either TV summary (columns: group, interval,
#'   total_variation) or OT flows (columns: group, interval, from_pathway,
#'   to_pathway, flow_mass).
#' @param flow_threshold Numeric. Minimum flow to display for OT data
#'   (default: 0.01).
#' @param n_flows Integer. Top pathways to show in OT heatmap (default: 30).
#' @param group_colors Named vector of fill colors for TV bar chart
#'   (default: CTL=grey45, NL="#1b9e77", LS="#d95f02").
#'
#' @return ggplot object.
#'
#' @export
plot_ot_alluvial <- function(transport_df, flow_threshold = 0.01,
                             n_flows = 30,
                             group_colors = c(CTL = "grey45",
                                              NL = "#1b9e77",
                                              LS = "#d95f02")) {
  # --- TV-distance mode ---
  if ("total_variation" %in% colnames(transport_df)) {
    ggplot2::ggplot(transport_df,
                    ggplot2::aes(x = interval, y = total_variation, fill = group)) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75),
                        width = 0.7, alpha = 0.85) +
      ggplot2::geom_text(
        ggplot2::aes(label = sprintf("%.3f", total_variation)),
        position = ggplot2::position_dodge(width = 0.75),
        vjust = -0.3, size = 3.1
      ) +
      ggplot2::scale_fill_manual(values = group_colors) +
      ggplot2::labs(
        x = "Interval", y = "Total variation distance",
        fill = "Group",
        title = "Optimal transport / total-variation distribution shift"
      ) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)
      )
  } else if (all(c("from_pathway", "to_pathway", "flow_mass") %in%
                 colnames(transport_df))) {
    # --- OT flow heatmap mode ---
    flow_df <- transport_df %>%
      dplyr::filter(flow_mass >= flow_threshold, from_pathway != to_pathway)

    if (nrow(flow_df) == 0) {
      message("No flows above threshold.")
      return(NULL)
    }

    # Select top pathways by total flow
    top_nodes <- flow_df %>%
      tidyr::pivot_longer(c(from_pathway, to_pathway),
                          names_to = "direction", values_to = "pathway") %>%
      dplyr::group_by(pathway) %>%
      dplyr::summarise(total_flow = sum(flow_mass), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(total_flow)) %>%
      dplyr::slice_head(n = min(n_flows, dplyr::n())) %>%
      dplyr::pull(pathway)

    flow_df <- flow_df %>%
      dplyr::filter(from_pathway %in% top_nodes, to_pathway %in% top_nodes) %>%
      dplyr::mutate(
        from_pathway = factor(from_pathway, levels = rev(top_nodes)),
        to_pathway   = factor(to_pathway,   levels = top_nodes)
      )

    ggplot2::ggplot(flow_df,
                    ggplot2::aes(x = to_pathway, y = from_pathway,
                                 fill = flow_mass)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.1) +
      ggplot2::facet_grid(group ~ interval) +
      ggplot2::scale_fill_viridis_c(option = "C", name = "Transported\nmass") +
      ggplot2::labs(
        x = "To pathway", y = "From pathway",
        title = "Optimal transport flow heatmap",
        subtitle = paste("Top", length(top_nodes), "pathways by transport mass")
      ) +
      ggplot2::theme_bw(base_size = 8) +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(angle = 60, hjust = 1)
      )
  } else {
    # --- Fallback: simple bar ---
    ggplot2::ggplot(transport_df) +
      ggplot2::geom_bar(ggplot2::aes(x = interval, y = 1, fill = group),
                        position = "dodge", stat = "identity") +
      ggplot2::labs(title = "OT distribution shift (unrecognised format)") +
      ggplot2::theme_bw()
  }
}

#' Plot Latent Trajectory Classes
#'
#' @description
#' Visualizes patient trajectories grouped by latent classes discovered
#' via \code{\link{fit_trajectory_classes}}.
#'
#' @param lcmm_result List returned by \code{\link{fit_trajectory_classes}}.
#' @param score_df Data frame containing the original longitudinal scores.
#'   Must contain columns: subject, time_num, pathway, score.
#' @param class_colors Optional named vector of colors for the classes.
#'
#' @return ggplot object.
#'
#' @export
plot_trajectory_classes <- function(lcmm_result, score_df, class_colors = NULL) {
  pw <- lcmm_result$pathway
  classes <- lcmm_result$class_assignments

  dat <- score_df %>%
    dplyr::filter(.data$pathway == pw) %>%
    dplyr::inner_join(classes, by = "subject")

  if (is.null(class_colors)) {
    class_colors <- scales::hue_pal()(lcmm_result$k)
    names(class_colors) <- levels(dat$class)
  }

  class_means <- dat %>%
    dplyr::group_by(class, time_num) %>%
    dplyr::summarise(mean_score = mean(score, na.rm = TRUE), .groups = "drop")

  ggplot2::ggplot(dat, ggplot2::aes(x = time_num, y = score, group = subject)) +
    ggplot2::geom_line(alpha = 0.3, color = "grey60") +
    ggplot2::geom_line(data = class_means,
                       ggplot2::aes(x = time_num, y = mean_score, color = class),
                       inherit.aes = FALSE, linewidth = 1.5) +
    ggplot2::geom_point(data = class_means,
                        ggplot2::aes(x = time_num, y = mean_score, color = class),
                        inherit.aes = FALSE, size = 3) +
    ggplot2::facet_wrap(~ class, labeller = ggplot2::label_both) +
    ggplot2::scale_color_manual(values = class_colors, guide = "none") +
    ggplot2::labs(
      x = "Time", y = "Pathway Score",
      title = paste("Latent Trajectory Classes:", pw),
      subtitle = "Individual trajectories and class averages"
    ) +
    ggplot2::theme_bw(base_size = 11)
}

#' Plot Continuous HMM States
#'
#' @description
#' Visualizes the Viterbi hidden state assignments over time from a
#' continuous-observation HMM.
#'
#' @param hmm_result List returned by \code{\link{fit_depmix_hmm}}.
#'
#' @return ggplot object.
#'
#' @export
plot_hmm_states <- function(hmm_result) {
  post <- hmm_result$posterior_states

  prop_df <- post %>%
    dplyr::count(time_num, state) %>%
    dplyr::group_by(time_num) %>%
    dplyr::mutate(proportion = n / sum(n), state = factor(state)) %>%
    dplyr::ungroup()

  ggplot2::ggplot(prop_df, ggplot2::aes(x = factor(time_num), y = proportion, fill = state)) +
    ggplot2::geom_col(position = "stack", width = 0.7) +
    ggplot2::scale_y_continuous(labels = scales::percent) +
    ggplot2::labs(
      x = "Time", y = "Proportion of Subjects", fill = "Hidden State",
      title = "Continuous HMM State Transitions Over Time"
    ) +
    ggplot2::theme_bw(base_size = 11)
}
