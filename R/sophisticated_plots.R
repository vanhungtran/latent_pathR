# ============================================================================
# Sophisticated Plots - Latent Factor Heatmap, River, Crosstalk, UMAP,
#   Waterfall, Bubble, Chord, 3D Latent Space
# ============================================================================

#' Plot Latent Factor Heatmap
#'
#' @description
#' Creates a heatmap showing samples x latent factors colored by factor activity.
#'
#' @param factor_result Result from any latent factor extraction (must contain
#'   \code{factor_data} or \code{H_long}).
#' @param metadata Optional sample metadata with \code{sample} column.
#' @param annotate_by Character. Column for row annotation color (default: "group").
#' @param max_factors Integer. Maximum factors to display (default: 10).
#' @param scale_rows Logical. Z-score rows before plotting (default: TRUE).
#'
#' @return ggplot object.
#' @export
plot_latent_factor_heatmap <- function(factor_result, metadata = NULL,
                                        annotate_by = "group", max_factors = 10,
                                        scale_rows = TRUE) {
  if ("factor_data" %in% names(factor_result)) {
    dat <- factor_result$factor_data
    names(dat)[names(dat) == "score"] <- "activity"
  } else if ("H_long" %in% names(factor_result)) {
    dat <- factor_result$H_long
  } else if ("scores" %in% names(factor_result) && is.data.frame(factor_result$scores)) {
    dat <- factor_result$scores
    if ("sample" %in% names(dat)) {
      dat <- tidyr::pivot_longer(dat, -sample, names_to = "factor", values_to = "activity")
    }
  } else {
    stop("factor_result must contain 'factor_data', 'H_long', or 'scores' component.")
  }
  if (!all(c("factor", "sample") %in% names(dat))) {
    stop("Data must have 'sample' and 'factor' columns.")
  }
  if (!"activity" %in% names(dat)) {
    val_col <- setdiff(names(dat), c("sample", "factor"))[1]
    names(dat)[names(dat) == val_col] <- "activity"
  }

  top_factors <- head(unique(dat$factor), max_factors)
  dat <- dat %>% dplyr::filter(factor %in% top_factors)

  if (!is.null(metadata) && "sample" %in% names(metadata)) {
    dat <- dat %>%
      dplyr::left_join(
        metadata %>% dplyr::select(dplyr::any_of(c("sample", annotate_by))),
        by = "sample")
  }

  if (scale_rows) {
    dat <- dat %>%
      dplyr::group_by(factor) %>%
      dplyr::mutate(activity = as.numeric(scale(activity))) %>%
      dplyr::ungroup()
  }

  ggplot2::ggplot(dat, ggplot2::aes(x = sample, y = factor, fill = activity)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.1) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                   midpoint = 0, name = "Factor\nscore") +
    ggplot2::labs(x = "Sample", y = "Latent Factor",
                  title = "Latent factor activity heatmap") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 7))
}

#' Plot Pathway River / Alluvial
#'
#' @description
#' Sankey-style river plot: Gene -> Pathway -> Biological Process hierarchy.
#'
#' @param gene_pathway_map Data frame with \code{gene}, \code{pathway}, optionally
#'   \code{category} and \code{weight} columns.
#' @param hierarchy Character vector of column names defining hierarchy levels
#'   (default: c("gene", "pathway", "category")).
#' @param weight_col Character. Column for flow weights (default: NULL = equal weight).
#' @param top_genes Integer. Max genes at source level (default: 100).
#'
#' @return ggplot or NULL if ggalluvial unavailable.
#' @export
plot_pathway_river <- function(gene_pathway_map,
                                hierarchy = c("gene", "pathway", "category"),
                                weight_col = NULL, top_genes = 100) {
  if (!requireNamespace("ggalluvial", quietly = TRUE)) {
    message("ggalluvial package required for river plots.")
    return(NULL)
  }
  cols_present <- intersect(hierarchy, names(gene_pathway_map))
  if (length(cols_present) < 2) stop("Need at least 2 hierarchy columns in data.")

  df <- gene_pathway_map[, cols_present, drop = FALSE]
  df$flow_weight <- if (!is.null(weight_col) && weight_col %in% names(gene_pathway_map))
    gene_pathway_map[[weight_col]] else 1

  if ("gene" %in% cols_present) {
    top_g <- df %>% dplyr::group_by(gene) %>%
      dplyr::summarise(total = sum(flow_weight), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(total)) %>% dplyr::slice_head(n = top_genes) %>%
      dplyr::pull(gene)
    df <- df %>% dplyr::filter(gene %in% top_g)
  }

  axis_syms <- lapply(cols_present, rlang::sym)
  axis_names <- paste0("axis", seq_along(cols_present))
  axis_aes <- rlang::set_names(axis_syms, axis_names)

  rlang::inject(
    ggplot2::ggplot(df, ggplot2::aes(!!!axis_aes, y = flow_weight)) +
      ggalluvial::geom_alluvium(
        ggplot2::aes(fill = .data[[cols_present[1]]]),
        alpha = 0.72, width = 0.22, knot.pos = 0.4,
        color = "white", linewidth = 0.2) +
      ggalluvial::geom_stratum(width = 0.22, fill = "grey92",
                                color = "grey45", linewidth = 0.3) +
      ggalluvial::stat_stratum(geom = "text",
        ggplot2::aes(label = ggplot2::after_stat(stratum)),
        size = 2.5, color = "grey25") +
      ggplot2::scale_x_discrete(limits = cols_present, expand = c(0.06, 0.06)) +
      ggplot2::scale_fill_viridis_d(option = "D", end = 0.9, guide = "none") +
      ggplot2::labs(x = NULL, y = "Flow weight",
            title = "Gene -> Pathway -> Biological Process hierarchy") +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank(),
                     axis.text.y = ggplot2::element_blank())
  )
}

#' Plot Crosstalk Network (ggraph)
#'
#' @description
#' Force-directed network of pathway-pathway edges from build_crosstalk_network.
#'
#' @param crosstalk_result List from \code{\link{build_crosstalk_network}}.
#' @param min_edge_weight Numeric. Minimum edge weight (default: 0.1).
#' @param pathway_categories Optional data frame with \code{pathway} and
#'   \code{category} columns.
#' @param layout Character. ggraph layout (default: "fr").
#'
#' @return ggplot or NULL.
#' @export
plot_crosstalk_network <- function(crosstalk_result, min_edge_weight = 0.1,
                                    pathway_categories = NULL, layout = "fr") {
  if (!requireNamespace("igraph", quietly = TRUE) ||
      !requireNamespace("ggraph", quietly = TRUE)) {
    message("igraph and ggraph required.")
    return(NULL)
  }
  edge_df <- crosstalk_result$edge_df %>%
    dplyr::filter(weight >= min_edge_weight)
  if (nrow(edge_df) == 0) { message("No edges above threshold."); return(NULL) }

  node_df <- crosstalk_result$node_df
  if (!is.null(pathway_categories)) {
    node_df <- node_df %>% dplyr::left_join(pathway_categories, by = "pathway")
  }
  if (!"category" %in% names(node_df)) node_df$category <- "Other"

  graph <- igraph::graph_from_data_frame(edge_df, directed = FALSE, vertices = node_df)

  ggraph::ggraph(graph, layout = layout) +
    ggraph::geom_edge_link(ggplot2::aes(edge_width = weight),
                            color = "grey50", alpha = 0.5) +
    ggraph::geom_node_point(ggplot2::aes(fill = category, size = degree),
                             shape = 21, color = "grey20", stroke = 0.3) +
    ggraph::geom_node_text(ggplot2::aes(label = name), repel = TRUE, size = 3) +
    ggraph::scale_edge_width(range = c(0.2, 2), name = "Weight") +
    ggplot2::scale_size(range = c(3, 8), name = "Degree") +
    ggplot2::scale_fill_brewer(palette = "Set2") +
    ggplot2::labs(title = "Pathway crosstalk network",
                  subtitle = "Edges: gene overlap + co-expression",
                  fill = "Category") +
    ggraph::theme_graph(base_size = 10)
}

#' Plot Activity Landscape (UMAP)
#'
#' @description
#' UMAP of samples colored by continuous pathway score.
#'
#' @param score_mat Matrix of pathway scores (samples x pathways).
#' @param pathway Character. Single pathway to color by.
#' @param umap_config List passed to uwot::umap() (default: list(n_neighbors = 15,
#'   min_dist = 0.1)).
#'
#' @return ggplot or NULL if uwot unavailable.
#' @export
plot_activity_landscape <- function(score_mat, pathway,
                                     umap_config = list(n_neighbors = 15,
                                                        min_dist = 0.1)) {
  if (!requireNamespace("uwot", quietly = TRUE)) {
    message("uwot package required. install.packages('uwot')")
    return(NULL)
  }
  if (!pathway %in% colnames(score_mat))
    stop("pathway '", pathway, "' not found in score_mat.")

  umap_args <- modifyList(list(n_neighbors = 15, min_dist = 0.1, n_components = 2,
                                metric = "euclidean", seed = 193309), umap_config)
  coords <- do.call(uwot::umap, c(list(X = score_mat), umap_args))
  colnames(coords) <- c("UMAP1", "UMAP2")

  df <- data.frame(UMAP1 = coords[,1], UMAP2 = coords[,2],
                   score = score_mat[, pathway], sample = rownames(score_mat))

  ggplot2::ggplot(df, ggplot2::aes(x = UMAP1, y = UMAP2, color = score)) +
    ggplot2::geom_point(alpha = 0.7, size = 2.5) +
    ggplot2::scale_color_viridis_c(option = "C", name = pathway) +
    ggplot2::labs(x = "UMAP 1", y = "UMAP 2",
                  title = paste("Activity landscape:", pathway)) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}

#' Plot Waterfall Enrichment
#'
#' @description
#' GSEA-style running sum curves stacked for multiple pathways.
#'
#' @param pathway_scores Data frame: sample, pathway, score.
#' @param design Data frame with sample-level metadata and \code{sample} column.
#' @param contrast_col Character. Group column (default: "group").
#' @param reference Character. Reference group.
#' @param target Character. Target group.
#' @param pathways Character vector. Pathways to plot. NULL = top 12.
#'
#' @return ggplot.
#' @export
plot_waterfall_enrichment <- function(pathway_scores, design, contrast_col = "group",
                                       reference = NULL, target = NULL,
                                       pathways = NULL) {
  groups <- unique(design[[contrast_col]])
  if (is.null(reference)) reference <- groups[1]
  if (is.null(target)) target <- groups[2]

  sample_scores <- pathway_scores %>%
    dplyr::left_join(design %>% dplyr::select(sample, dplyr::all_of(contrast_col)),
                     by = "sample") %>%
    dplyr::group_by(sample, .data[[contrast_col]], pathway) %>%
    dplyr::summarise(score = mean(score, na.rm = TRUE), .groups = "drop")

  if (is.null(pathways)) {
    pathways <- sample_scores %>%
      dplyr::group_by(pathway) %>%
      dplyr::summarise(delta = mean(score[.data[[contrast_col]] == target]) -
                                 mean(score[.data[[contrast_col]] == reference]),
                       .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(abs(delta))) %>%
      dplyr::slice_head(n = 12) %>% dplyr::pull(pathway)
  }

  plot_list <- lapply(pathways, function(pw) {
    pw_scores <- sample_scores %>%
      dplyr::filter(pathway == pw) %>% dplyr::arrange(dplyr::desc(score))
    ref_idx <- pw_scores[[contrast_col]] == reference
    tgt_idx <- pw_scores[[contrast_col]] == target
    n_ref <- sum(ref_idx); n_tgt <- sum(tgt_idx)
    if (n_ref == 0 || n_tgt == 0) return(NULL)
    hit <- ifelse(ref_idx, -1/n_ref, ifelse(tgt_idx, 1/n_tgt, 0))
    data.frame(pathway = pw, rank = seq_along(hit),
               running_score = cumsum(hit), max_es = max(cumsum(hit)))
  })
  plot_data <- do.call(rbind, plot_list[!vapply(plot_list, is.null, logical(1))])
  if (is.null(plot_data) || nrow(plot_data) == 0) return(NULL)

  plot_data$pathway <- factor(plot_data$pathway, levels = pathways)

  ggplot2::ggplot(plot_data, ggplot2::aes(x = rank, y = running_score, color = max_es)) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    ggplot2::facet_wrap(~ pathway, scales = "free_y", ncol = 3) +
    ggplot2::scale_color_gradient2(low = "#2166AC", mid = "grey80",
                                    high = "#B2182B", midpoint = 0) +
    ggplot2::labs(x = "Rank", y = "Running enrichment score",
                  title = paste("Waterfall:", target, "vs", reference)) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 7),
                   legend.position = "none")
}

#' Plot Bubble Matrix
#'
#' @description
#' Bubble plot: pathways x conditions with size = effect, color = significance.
#'
#' @param comparison_results Data frame with pathway, condition, estimate/effect,
#'   p_adj columns.
#' @param x_col Character. X-axis column (default: "condition").
#' @param y_col Character. Y-axis column (default: "pathway").
#' @param size_col Character. Size column (default: "estimate").
#' @param color_col Character. Color column (default: "p_adj").
#'
#' @return ggplot.
#' @export
plot_bubble_matrix <- function(comparison_results, x_col = "condition",
                                y_col = "pathway", size_col = "estimate",
                                color_col = "p_adj") {
  ggplot2::ggplot(comparison_results,
                  ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]])) +
    ggplot2::geom_point(ggplot2::aes(size = abs(.data[[size_col]]),
                                      color = .data[[color_col]]), alpha = 0.8) +
    ggplot2::scale_size_continuous(range = c(1, 8), name = paste("|", size_col, "|")) +
    ggplot2::scale_color_gradient(low = "#B2182B", high = "#E0E0E0",
                                   trans = "log10", name = color_col) +
    ggplot2::labs(x = NULL, y = NULL, title = "Pathway enrichment bubble matrix") +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
}

#' Plot Chord Diagram of Gene Set Overlap
#'
#' @description
#' Circlize chord diagram showing gene sharing between pathways.
#'
#' @param gene_sets Named list of gene sets.
#' @param min_overlap Integer. Minimum shared genes for a chord (default: 3).
#' @param top_n Integer. Max pathways to display (default: 50).
#'
#' @return Executes circlize chordDiagram (no return value).
#' @export
plot_chord_overlap <- function(gene_sets, min_overlap = 3, top_n = 50) {
  if (!requireNamespace("circlize", quietly = TRUE)) {
    message("circlize package required. install.packages('circlize')")
    return(invisible(NULL))
  }
  # Limit to top pathways
  if (length(gene_sets) > top_n) {
    sizes <- vapply(gene_sets, length, integer(1))
    gene_sets <- gene_sets[order(sizes, decreasing = TRUE)][seq_len(top_n)]
  }

  pathways <- names(gene_sets)
  n <- length(pathways)
  overlap_mat <- matrix(0, n, n, dimnames = list(pathways, pathways))

  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (i >= j) next
      n_shared <- length(intersect(gene_sets[[i]], gene_sets[[j]]))
      if (n_shared >= min_overlap) {
        overlap_mat[i, j] <- n_shared
        overlap_mat[j, i] <- n_shared
      }
    }
  }

  if (sum(overlap_mat) == 0) {
    message("No gene set pairs meet the min_overlap threshold.")
    return(invisible(NULL))
  }

  circlize::chordDiagram(overlap_mat, annotationTrack = c("name", "grid"),
                          transparency = 0.3)
}

#' Plot 3D Latent Space (plotly)
#'
#' @description
#' Interactive 3D scatter of samples in latent factor space using plotly.
#'
#' @param factor_scores Data frame with sample scores on latent dimensions
#'   (at least 3 numeric columns).
#' @param metadata Optional data frame with sample-level info and \code{sample} column.
#' @param color_col Character. Column for point colors (default: "group").
#' @param dims Integer vector of length 3. Which dimension columns to use
#'   (default: c(1, 2, 3)).
#'
#' @return plotly object or NULL.
#' @export
plot_latent_3d <- function(factor_scores, metadata = NULL, color_col = "group",
                            dims = c(1, 2, 3)) {
  if (!requireNamespace("plotly", quietly = TRUE)) {
    message("plotly package required. install.packages('plotly')")
    return(NULL)
  }

  # Extract numeric columns as dimensions
  num_cols <- names(factor_scores)[vapply(factor_scores, is.numeric, logical(1))]
  if (length(num_cols) < 3) stop("Need at least 3 numeric columns for 3D plot.")

  dim_cols <- if (max(dims) <= length(num_cols)) num_cols[dims] else num_cols[seq_len(3)]

  df <- factor_scores
  if (!"sample" %in% names(df)) df$sample <- rownames(factor_scores)
  if (!is.null(metadata) && "sample" %in% names(metadata)) {
    df <- df %>% dplyr::left_join(
      metadata %>% dplyr::select(dplyr::any_of(c("sample", color_col))),
      by = "sample")
  }

  color_vals <- if (color_col %in% names(df)) df[[color_col]] else "Sample"

  plotly::plot_ly(df, x = ~.data[[dim_cols[1]]], y = ~.data[[dim_cols[2]]],
                  z = ~.data[[dim_cols[3]]], color = color_vals,
                  type = "scatter3d", mode = "markers",
                  marker = list(size = 4, opacity = 0.8),
                  text = ~paste("Sample:", sample)) %>%
    plotly::layout(title = "3D latent factor space",
                   scene = list(xaxis = list(title = dim_cols[1]),
                                yaxis = list(title = dim_cols[2]),
                                zaxis = list(title = dim_cols[3])))
}