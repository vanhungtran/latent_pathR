#' Plot Bootstrap-Stable Sparse Network
#'
#' @description
#' Visualizes the top bootstrap-stable edges from
#' \code{\link{bootstrap_edge_stability}}. Optional pathway annotations can be
#' used to color nodes and separate within-class from between-class edges.
#'
#' @param stability_result Result from \code{\link{bootstrap_edge_stability}}.
#' @param pathway_annotations Optional data frame with a \code{pathway} column
#'   and optional annotation columns such as \code{category} or
#'   \code{latent_short}.
#' @param top_n Integer. Maximum number of edges to display (default: 70).
#' @param min_stability Numeric. Minimum bootstrap selection probability to
#'   prefer (default: \code{stability_result$stability_threshold}).
#' @param min_edges Integer. If too few edges pass \code{min_stability},
#'   back-fill from the ranked edge table up to this many edges (default: 20).
#' @param node_group_col Character. Annotation column used for node fill/hulls
#'   (default: \code{"latent_short"}).
#' @param edge_colors Named vector for positive/negative edges.
#'
#' @return ggplot object or NULL if required packages are unavailable.
#'
#' @export
plot_bootstrap_sparse_network <- function(
    stability_result,
    pathway_annotations = NULL,
    top_n = 70,
    min_stability = NULL,
    min_edges = 20,
    node_group_col = "latent_short",
    edge_colors = c(positive = "#B2182B", negative = "#2166AC")) {
  if (!requireNamespace("igraph", quietly = TRUE) ||
      !requireNamespace("ggraph", quietly = TRUE)) {
    message("igraph and ggraph required for network plotting.")
    return(NULL)
  }

  if (is.null(min_stability)) {
    min_stability <- stability_result$stability_threshold
  }

  edge_df <- stability_result$stable_edges %>%
    dplyr::filter(stability >= min_stability, weight != 0) %>%
    dplyr::arrange(dplyr::desc(stability), dplyr::desc(abs_weight))

  if (nrow(edge_df) < min_edges) {
    edge_df <- stability_result$all_edges %>%
      dplyr::filter(weight != 0) %>%
      dplyr::arrange(dplyr::desc(stability), dplyr::desc(abs_weight)) %>%
      dplyr::slice_head(n = max(min_edges, top_n))
  }

  edge_df <- edge_df %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::select(from, to, weight, abs_weight, sign, stability) %>%
    dplyr::mutate(layout_weight = pmax(abs_weight, .Machine$double.eps))

  if (nrow(edge_df) == 0) {
    message("No sparse edges available for plotting.")
    return(NULL)
  }

  if (is.null(pathway_annotations)) {
    pathway_annotations <- data.frame(pathway = sort(unique(c(edge_df$from, edge_df$to))))
  }

  pathway_annotations <- pathway_annotations %>%
    dplyr::rename(name = pathway)

  if (!node_group_col %in% names(pathway_annotations)) {
    pathway_annotations[[node_group_col]] <- "Unassigned"
  }
  if (!"category" %in% names(pathway_annotations)) {
    pathway_annotations$category <- "Other"
  }

  edge_plot <- edge_df %>%
    dplyr::left_join(
      pathway_annotations %>%
        dplyr::select(from = name, from_group = dplyr::all_of(node_group_col)),
      by = "from"
    ) %>%
    dplyr::left_join(
      pathway_annotations %>%
        dplyr::select(to = name, to_group = dplyr::all_of(node_group_col)),
      by = "to"
    ) %>%
    dplyr::mutate(
      from_group = tidyr::replace_na(from_group, "Unassigned"),
      to_group = tidyr::replace_na(to_group, "Unassigned"),
      edge_class = ifelse(from_group == to_group, "within group", "between groups")
    )

  node_df <- dplyr::bind_rows(
    edge_plot %>% dplyr::transmute(name = from),
    edge_plot %>% dplyr::transmute(name = to)
  ) %>%
    dplyr::distinct() %>%
    dplyr::left_join(pathway_annotations, by = "name")

  graph <- igraph::graph_from_data_frame(edge_plot, vertices = node_df, directed = TRUE)
  igraph::E(graph)$weight <- edge_plot$layout_weight
  igraph::V(graph)$degree_total <- igraph::degree(graph, mode = "all")
  layout_obj <- ggraph::create_layout(graph, layout = "stress")
  layout_tbl <- tibble::as_tibble(layout_obj)
  layout_tbl[[node_group_col]] <- factor(layout_tbl[[node_group_col]])

  p <- ggraph::ggraph(layout_obj)

  if (requireNamespace("ggforce", quietly = TRUE) &&
      length(unique(stats::na.omit(layout_tbl[[node_group_col]]))) > 1) {
    p <- p + ggforce::geom_mark_hull(
      data = layout_tbl,
      ggplot2::aes(x = x, y = y, group = .data[[node_group_col]],
                   fill = .data[[node_group_col]]),
      alpha = 0.10,
      expand = grid::unit(3, "mm"),
      show.legend = FALSE
    )
  }

  centroids <- layout_tbl %>%
    dplyr::group_by(.data[[node_group_col]]) %>%
    dplyr::summarise(x = mean(x), y = mean(y), .groups = "drop")
  names(centroids)[1] <- "node_group"

  p +
    ggraph::geom_edge_link(
      ggplot2::aes(edge_width = stability, edge_color = sign, edge_linetype = edge_class),
      arrow = ggplot2::arrow(length = grid::unit(2.2, "mm")),
      start_cap = ggraph::circle(1.5, "mm"),
      end_cap = ggraph::circle(2.6, "mm"),
      alpha = 0.75
    ) +
    ggraph::geom_node_point(
      ggplot2::aes(fill = .data[[node_group_col]], size = degree_total),
      shape = 21,
      color = "grey15",
      stroke = 0.35
    ) +
    ggraph::geom_node_text(ggplot2::aes(label = name), repel = TRUE, size = 3, max.overlaps = Inf) +
    ggplot2::geom_label(
      data = centroids,
      ggplot2::aes(x = x, y = y, label = node_group, fill = node_group),
      inherit.aes = FALSE,
      size = 3.1,
      fontface = "bold",
      alpha = 0.85,
      linewidth = 0.2,
      show.legend = FALSE
    ) +
    ggraph::scale_edge_color_manual(values = edge_colors) +
    ggraph::scale_edge_linetype_manual(
      values = c(`within group` = "solid", `between groups` = "22")
    ) +
    ggraph::scale_edge_width(range = c(0.3, 2.2), name = "Bootstrap\nselection") +
    ggplot2::scale_size(range = c(3, 7), name = "Degree") +
    ggplot2::labs(
      title = "Bootstrap-stable sparse pathway network",
      subtitle = "Elastic-net pathway(t) -> pathway(t+1) edges ranked by bootstrap selection",
      edge_color = "Coefficient sign",
      edge_linetype = "Edge class",
      fill = node_group_col
    ) +
    ggraph::theme_graph(base_size = 10)
}

#' Plot Bootstrap Stability Heatmap
#'
#' @description
#' Plots bootstrap edge selection probabilities for the most stable sparse VAR
#' pathways.
#'
#' @param stability_result Result from \code{\link{bootstrap_edge_stability}}.
#' @param top_n Integer. Number of pathways to display on each axis (default: 25).
#'
#' @return ggplot object.
#'
#' @export
plot_bootstrap_stability_heatmap <- function(stability_result, top_n = 25) {
  ranked_edges <- stability_result$all_edges %>%
    dplyr::filter(weight != 0) %>%
    dplyr::arrange(dplyr::desc(stability), dplyr::desc(abs_weight))

  top_nodes <- unique(c(head(ranked_edges$from, top_n), head(ranked_edges$to, top_n)))
  top_nodes <- head(top_nodes, top_n)

  stability_result$all_edges %>%
    dplyr::filter(from %in% top_nodes, to %in% top_nodes) %>%
    dplyr::mutate(
      from = factor(from, levels = rev(top_nodes)),
      to = factor(to, levels = top_nodes)
    ) %>%
    ggplot2::ggplot(ggplot2::aes(x = to, y = from, fill = stability)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.1) +
    ggplot2::scale_fill_viridis_c(option = "C", limits = c(0, 1),
                                  labels = scales::percent_format()) +
    ggplot2::labs(
      x = "Next pathway",
      y = "Current pathway",
      fill = "Bootstrap\nselection",
      title = "Sparse VAR edge stability heatmap"
    ) +
    ggplot2::theme_bw(base_size = 8) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 60, hjust = 1)
    )
}

#' Plot Centroid Trajectory Map
#'
#' @description
#' Visualizes pathway trajectories in PCA latent space using group centroids and
#' optional subject-level paths.
#'
#' @param trajectory_result Result from \code{\link{compute_latent_trajectory}}.
#' @param pc_x Integer. PC for the x-axis (default: 1).
#' @param pc_y Integer. PC for the y-axis (default: 2).
#' @param show_subjects Logical. Overlay subject trajectories (default: TRUE).
#' @param group_colors Named vector of colors for groups.
#'
#' @return ggplot object.
#'
#' @export
plot_centroid_trajectory_map <- function(
    trajectory_result,
    pc_x = 1,
    pc_y = 2,
    show_subjects = TRUE,
    group_colors = c(CTL = "grey35", NL = "#1b9e77", LS = "#d95f02")) {
  scores_df <- trajectory_result$scores
  centroids <- trajectory_result$centroids
  var_exp <- trajectory_result$var_explained

  pcx <- paste0("PC", pc_x)
  pcy <- paste0("PC", pc_y)
  if (!all(c(pcx, pcy) %in% names(scores_df))) {
    stop("Requested PCs are not present in the trajectory result.")
  }

  centroid_plot <- centroids %>%
    dplyr::rename(x = .data[[pcx]], y = .data[[pcy]]) %>%
    dplyr::mutate(order_time = if ("time_num" %in% names(.)) time_num else seq_len(dplyr::n())) %>%
    dplyr::arrange(group, order_time) %>%
    dplyr::group_by(group) %>%
    dplyr::mutate(next_x = dplyr::lead(x), next_y = dplyr::lead(y)) %>%
    dplyr::ungroup()

  p <- ggplot2::ggplot(scores_df, ggplot2::aes(x = .data[[pcx]], y = .data[[pcy]]))
  if (show_subjects) {
    p <- p +
      ggplot2::geom_path(
        ggplot2::aes(group = subject, color = group),
        alpha = 0.35,
        linewidth = 0.35
      ) +
      ggplot2::geom_point(
        ggplot2::aes(fill = group, shape = time_bin),
        color = "grey20",
        size = 2.1,
        alpha = 0.8
      )
  }

  label_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_label_repel(
      data = centroid_plot,
      ggplot2::aes(x = x, y = y, label = time_bin, color = group),
      inherit.aes = FALSE,
      size = 3,
      show.legend = FALSE
    )
  } else {
    ggplot2::geom_label(
      data = centroid_plot,
      ggplot2::aes(x = x, y = y, label = time_bin, color = group),
      inherit.aes = FALSE,
      size = 3,
      show.legend = FALSE
    )
  }

  p +
    ggplot2::geom_segment(
      data = centroid_plot %>% dplyr::filter(!is.na(next_x)),
      ggplot2::aes(x = x, y = y, xend = next_x, yend = next_y, color = group),
      arrow = ggplot2::arrow(length = grid::unit(3, "mm")),
      linewidth = 1.2,
      inherit.aes = FALSE
    ) +
    label_layer +
    ggplot2::scale_color_manual(values = group_colors) +
    ggplot2::scale_fill_manual(values = c(CTL = "grey75", NL = "#66c2a5", LS = "#fc8d62")) +
    ggplot2::labs(
      x = sprintf("%s (%.1f%%)", pcx, 100 * var_exp[pc_x]),
      y = sprintf("%s (%.1f%%)", pcy, 100 * var_exp[pc_y]),
      title = "Group-level dynamic trajectory map",
      subtitle = "Centroid movement through latent pathway space"
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}

#' Plot OT Cost Bars
#'
#' @description
#' Plots interval-level optimal transport costs by group.
#'
#' @param ot_summary Either the \code{summary} component returned by
#'   \code{\link{compute_longitudinal_ot_flows}} or the full list object.
#' @param cost_col Character. Summary column to visualize (default: \code{"ot_cost"}).
#' @param group_colors Named vector of group colors.
#'
#' @return ggplot object.
#'
#' @export
plot_ot_cost_bars <- function(ot_summary, cost_col = "ot_cost",
                              group_colors = c(CTL = "grey45", NL = "#1b9e77", LS = "#d95f02")) {
  if (is.list(ot_summary) && "summary" %in% names(ot_summary)) {
    ot_summary <- ot_summary$summary
  }

  ggplot2::ggplot(ot_summary, ggplot2::aes(x = interval, y = .data[[cost_col]], fill = group)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75), width = 0.7) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.3f", .data[[cost_col]])),
      position = ggplot2::position_dodge(width = 0.75),
      vjust = -0.25,
      size = 3
    ) +
    ggplot2::scale_fill_manual(values = group_colors) +
    ggplot2::labs(
      x = "Interval",
      y = cost_col,
      fill = "Group",
      title = "Optimal transport distance by interval"
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)
    )
}

#' Summarize OT Flows by Category
#'
#' @description
#' Aggregates pathway-to-pathway transport flows into biological categories.
#'
#' @param ot_flows Either the \code{flows} component returned by
#'   \code{\link{compute_longitudinal_ot_flows}} or the full list object.
#' @param pathway_annotations Data frame with columns \code{pathway} and
#'   \code{category}.
#' @param min_flow Numeric. Minimum aggregated category flow to keep
#'   (default: 0.005).
#'
#' @return Data frame with category-to-category transport mass by group and interval.
#'
#' @export
summarize_ot_category_flows <- function(ot_flows, pathway_annotations, min_flow = 0.005) {
  if (is.list(ot_flows) && "flows" %in% names(ot_flows)) {
    ot_flows <- ot_flows$flows
  }

  ot_flows %>%
    dplyr::left_join(
      pathway_annotations %>%
        dplyr::select(from_pathway = pathway, from_category = category),
      by = "from_pathway"
    ) %>%
    dplyr::left_join(
      pathway_annotations %>%
        dplyr::select(to_pathway = pathway, to_category = category),
      by = "to_pathway"
    ) %>%
    dplyr::group_by(group, interval, from_category, to_category) %>%
    dplyr::summarise(flow = sum(flow_mass), .groups = "drop") %>%
    dplyr::filter(flow > min_flow)
}

#' Plot OT Category Alluvial
#'
#' @description
#' Creates an alluvial plot of optimal transport mass aggregated by biological
#' category. Flows are drawn as proportional ribbons from current (left) to next
#' (right) category, faceted by group × interval. Strata heights reflect total
#' mass arriving at or departing from each category.
#'
#' @param category_flow Data frame from \code{\link{summarize_ot_category_flows}}.
#' @param min_flow Numeric. Minimum flow mass to display as an alluvium ribbon
#'   (default: 0.005). Smaller flows are dropped to reduce visual clutter.
#' @param label_flow_threshold Numeric. Minimum flow mass for which a numeric
#'   label is drawn along the ribbon (default: 0.02).
#'
#' @return ggplot object or NULL if ggalluvial is unavailable.
#'
#' @export
plot_ot_category_alluvial <- function(category_flow,
                                      min_flow = 0.005,
                                      label_flow_threshold = 0.02) {
  if (!requireNamespace("ggalluvial", quietly = TRUE)) {
    message("ggalluvial required for OT alluvial plots.")
    return(NULL)
  }

  # -- Filter tiny flows to reduce clutter -----------------------------------
  cf <- category_flow %>%
    dplyr::filter(.data$flow >= min_flow)

  if (nrow(cf) == 0) {
    message("No category flows above min_flow threshold.")
    return(NULL)
  }

  # -- Ensure consistent factor ordering across facets -----------------------
  all_cats <- sort(unique(c(cf$from_category, cf$to_category)))
  n_cats   <- length(all_cats)

  cf <- cf %>%
    dplyr::mutate(
      from_category = factor(.data$from_category, levels = all_cats),
      to_category   = factor(.data$to_category,   levels = all_cats)
    )

  # -- Build plot ------------------------------------------------------------
  p <- ggplot2::ggplot(
    cf,
    ggplot2::aes(
      axis1  = from_category,
      axis2  = to_category,
      y      = flow
    )
  ) +
    # Flow ribbons
    ggalluvial::geom_alluvium(
      ggplot2::aes(fill = from_category),
      alpha       = 0.72,
      width       = 0.22,
      knot.pos    = 0.4,
      color       = "white",
      linewidth   = 0.2
    ) +
    # Strata boxes
    ggalluvial::geom_stratum(
      width       = 0.22,
      fill        = "grey92",
      color       = "grey45",
      linewidth   = 0.3
    ) +
    # Stratum category labels
    ggalluvial::stat_stratum(
      geom = "text",
      ggplot2::aes(label = ggplot2::after_stat(stratum)),
      size = 2.5,
      color = "grey25"
    ) +
    # Facet by group × interval
    ggplot2::facet_grid(group ~ interval, scales = "free_y", drop = TRUE) +
    ggplot2::scale_x_discrete(
      limits  = c("Current", "Next"),
      expand  = c(0.06, 0.06)
    ) +
    ggplot2::scale_y_continuous(
      labels = scales::percent_format(),
      expand = ggplot2::expansion(mult = c(0, 0.08))
    ) +
    ggplot2::scale_fill_brewer(
      palette = "Set2",
      name    = "Current category",
      drop    = FALSE
    ) +
    ggplot2::labs(
      x     = NULL,
      y     = "Transported pathway mass",
      title = "Optimal transport flow between categories"
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(
      panel.grid        = ggplot2::element_blank(),
      axis.ticks.y      = ggplot2::element_blank(),
      axis.text.y       = ggplot2::element_blank(),
      strip.background  = ggplot2::element_rect(fill = "white", color = "grey60"),
      strip.text        = ggplot2::element_text(size = 8, face = "bold"),
      panel.spacing     = ggplot2::unit(0.8, "lines"),
      legend.position   = if (n_cats <= 8) "bottom" else "right",
      legend.key.size   = ggplot2::unit(0.45, "cm")
    )

  p
}
