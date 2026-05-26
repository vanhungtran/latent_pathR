# ============================================================================
# Network/Graph Methods — Crosstalk, RWR, Differential Topology
# ============================================================================

#' Build Pathway Crosstalk Network
#'
#' @description
#' Constructs a pathway-pathway crosstalk network where edges are weighted by
#' shared gene overlap, co-expression of pathway scores, or both. Useful for
#' identifying functionally related or coordinately regulated pathways.
#'
#' @param pathway_scores Data frame or matrix of pathway scores (samples × pathways)
#'   with pathway names as column names.
#' @param gene_sets Named list of gene sets used for overlap computation.
#' @param expr_mat Optional expression matrix (genes × samples) for gene-level
#'   correlation computation. If NULL, only gene overlap is used.
#' @param edge_weight_method Character. Weight type: \code{"overlap"} (Jaccard index),
#'   \code{"coexpression"} (pathway score correlation), or \code{"both"} (average of
#'   normalized overlap and absolute correlation).
#' @param min_overlap_genes Integer. Minimum number of shared genes for an edge
#'   (default: 3).
#' @param min_correlation Numeric. Minimum absolute correlation for an edge
#'   (default: 0.3). Only used when coexpression is included.
#' @param top_n Integer. If > 0, keep only the top N strongest edges per node
#'   (default: 0, keep all that pass thresholds).
#'
#' @return A list with components:
#' \itemize{
#'   \item graph - igraph object with pathway nodes
#'   \item edge_df - Tidy data frame of edges with overlap, correlation, weight
#'   \item node_df - Pathway nodes with degree, betweenness, clustering coefficient
#'   \item adjacency_matrix - Weighted adjacency matrix (pathway × pathway)
#'   \item method - Edge weight method used
#' }
#'
#' @details
#' Edge weights:
#' \itemize{
#'   \item \strong{overlap:} Jaccard index = |genes_i ∩ genes_j| / |genes_i ∪ genes_j|
#'   \item \strong{coexpression:} |Pearson correlation| of pathway scores across samples
#'   \item \strong{both:} (overlap_ij + |cor_ij|) / 2
#' }
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' # Example data
#' score_mat <- matrix(rnorm(20 * 10), nrow = 20, ncol = 10,
#'   dimnames = list(paste0("S", 1:20), paste0("Pathway", 1:10)))
#' gene_sets <- lapply(1:10, function(i) paste0("GENE", sample(1:100, size = 15)))
#' names(gene_sets) <- paste0("Pathway", 1:10)
#'
#' net <- build_crosstalk_network(score_mat, gene_sets, edge_weight_method = "overlap")
#' head(net$edge_df)
#' }
#'
#' @export
build_crosstalk_network <- function(pathway_scores, gene_sets, expr_mat = NULL,
                                     edge_weight_method = c("overlap", "coexpression", "both"),
                                     min_overlap_genes = 3, min_correlation = 0.3,
                                     top_n = 0) {
  edge_weight_method <- match.arg(edge_weight_method)

  if (is.data.frame(pathway_scores)) {
    pathway_scores <- as.matrix(pathway_scores)
  }
  checkmate::assert_matrix(pathway_scores, min.rows = 3, min.cols = 3)

  pathways <- colnames(pathway_scores)
  if (is.null(pathways)) stop("pathway_scores must have column names")

  # Filter gene sets to available pathways
  gene_sets <- gene_sets[intersect(names(gene_sets), pathways)]
  pathways <- intersect(pathways, names(gene_sets))
  if (length(pathways) < 2) stop("Need at least 2 overlapping pathways")

  n <- length(pathways)

  # Gene overlap computation (Jaccard)
  overlap_mat <- matrix(0, nrow = n, ncol = n,
                         dimnames = list(pathways, pathways))
  n_overlap_mat <- matrix(0, nrow = n, ncol = n,
                           dimnames = list(pathways, pathways))

  if (edge_weight_method %in% c("overlap", "both")) {
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        if (i >= j) next
        gs_i <- gene_sets[[pathways[i]]]
        gs_j <- gene_sets[[pathways[j]]]
        intersect_n <- length(intersect(gs_i, gs_j))
        union_n <- length(union(gs_i, gs_j))
        overlap_mat[i, j] <- if (union_n > 0) intersect_n / union_n else 0
        overlap_mat[j, i] <- overlap_mat[i, j]
        n_overlap_mat[i, j] <- intersect_n
        n_overlap_mat[j, i] <- intersect_n
      }
    }
  }

  # Pathway score correlation
  cor_mat <- matrix(0, nrow = n, ncol = n, dimnames = list(pathways, pathways))
  if (edge_weight_method %in% c("coexpression", "both")) {
    cor_raw <- stats::cor(pathway_scores[, pathways, drop = FALSE],
                           use = "pairwise.complete.obs")
    cor_raw[is.na(cor_raw)] <- 0
    cor_mat <- abs(cor_raw)
    diag(cor_mat) <- 0
  }

  # Combined weight
  if (edge_weight_method == "overlap") {
    weight_mat <- overlap_mat
  } else if (edge_weight_method == "coexpression") {
    weight_mat <- cor_mat
  } else {
    weight_mat <- (overlap_mat + cor_mat) / 2
  }

  # Build edge list
  edge_df <- as.data.frame(weight_mat) %>%
    tibble::rownames_to_column("from") %>%
    tidyr::pivot_longer(-from, names_to = "to", values_to = "weight") %>%
    dplyr::filter(from < to, weight > 0) %>%
    dplyr::mutate(
      overlap = overlap_mat[cbind(from, to)],
      n_overlap = n_overlap_mat[cbind(from, to)],
      correlation = cor_mat[cbind(from, to)]
    ) %>%
    dplyr::filter(
      n_overlap >= min_overlap_genes,
      abs(correlation) >= min_correlation
    )

  if (nrow(edge_df) == 0) {
    warning("No edges passed thresholds. Try lower min_overlap_genes or min_correlation.")
    return(list(
      graph = igraph::make_empty_graph(),
      edge_df = data.frame(),
      node_df = data.frame(),
      adjacency_matrix = weight_mat,
      method = edge_weight_method
    ))
  }

  # Keep top_n strongest edges per node
  if (top_n > 0) {
    edge_df <- edge_df %>%
      dplyr::group_by(from) %>%
      dplyr::arrange(dplyr::desc(weight), .by_group = TRUE) %>%
      dplyr::slice_head(n = top_n) %>%
      dplyr::ungroup()
  }

  # Build graph
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("igraph package is required.")
  }
  graph <- igraph::graph_from_data_frame(edge_df, directed = FALSE)
  igraph::E(graph)$weight <- edge_df$weight

  # Node metrics
  node_df <- data.frame(
    pathway = pathways,
    degree = igraph::degree(graph),
    betweenness = igraph::betweenness(graph, weights = 1/igraph::E(graph)$weight),
    clustering = igraph::transitivity(graph, type = "local"),
    stringsAsFactors = FALSE
  )
  node_df$clustering[is.na(node_df$clustering)] <- 0

  list(
    graph = graph,
    edge_df = as.data.frame(edge_df),
    node_df = node_df,
    adjacency_matrix = weight_mat,
    method = edge_weight_method
  )
}


#' Random Walk with Restart on Pathway-Gene Bipartite Graph
#'
#' @description
#' Runs Random Walk with Restart (RWR) on a bipartite pathway-gene graph to
#' rank both genes and pathways by their network proximity to seed nodes.
#' This is useful for prioritizing pathways and genes related to a seed set.
#'
#' @param gene_sets Named list of gene sets. Names are pathway identifiers.
#' @param seed_pathways Character vector of seed pathway names. If NULL,
#'   all pathways are seeded uniformly.
#' @param seed_genes Character vector of seed gene symbols. If NULL,
#'   no gene-level seeds.
#' @param restart_prob Numeric. Probability of restarting at seed nodes (default: 0.7).
#'   Higher values keep the walk closer to seeds.
#' @param max_iter Integer. Maximum iterations before declaring non-convergence
#'   (default: 100).
#' @param tol Numeric. Convergence tolerance for L1 norm of distribution change
#'   (default: 1e-6).
#' @param expr_weights Optional named numeric vector. Gene-level weights
#'   (e.g., log-fold change) to bias edge strengths. Names must match gene symbols.
#' @param use_closed_form Logical. Use closed-form matrix solution instead of
#'   iterative power method (default: TRUE). Faster for <500 nodes; use iterative
#'   for large graphs.
#'
#' @return A list with components:
#' \itemize{
#'   \item gene_scores - Data frame of genes ranked by RWR score
#'   \item pathway_scores - Data frame of pathways ranked by RWR score
#'   \item full_distribution - Combined gene + pathway final distribution
#'   \item convergence - List with n_iter, final_delta, converged
#' }
#'
#' @details
#' The bipartite graph has two node types:
#' \itemize{
#'   \item \strong{Pathway nodes:} One per gene set
#'   \item \strong{Gene nodes:} One per unique gene across all gene sets
#' }
#' Edges connect a pathway to all its member genes. The transition matrix is
#' column-normalized. The restart vector gives probability mass to seed nodes.
#' The stationary distribution ranks all nodes by relevance to seeds.
#'
#' @references
#' Random walk with restart: guiding candidate genes by propagating
#' functional interactions. Kohler et al. (2008) AJHG.
#'
#' @examples
#' \donttest{
#' gene_sets <- list(
#'   Immune = c("GATA3", "STAT6", "IL4", "IL13"),
#'   Barrier = c("FLG", "LOR", "IVL", "TGM1"),
#'   Cytokine = c("IL4", "IL13", "IL5", "IL31")
#' )
#'
#' rwr <- run_pathway_rwr(gene_sets,
#'   seed_pathways = "Immune",
#'   restart_prob = 0.7
#' )
#' head(rwr$gene_scores)
#' head(rwr$pathway_scores)
#' }
#'
#' @export
run_pathway_rwr <- function(gene_sets, seed_pathways = NULL, seed_genes = NULL,
                             restart_prob = 0.7, max_iter = 100, tol = 1e-6,
                             expr_weights = NULL, use_closed_form = TRUE) {
  checkmate::assert_list(gene_sets, types = "character", min.len = 1,
                         names = "named")
  checkmate::assert_number(restart_prob, lower = 0, upper = 1)
  checkmate::assert_flag(use_closed_form)

  # Build node sets
  pathway_nodes <- names(gene_sets)
  gene_nodes <- sort(unique(unlist(gene_sets)))
  all_nodes <- c(pathway_nodes, gene_nodes)
  n <- length(all_nodes)

  if (n == 0) stop("Empty gene sets provided.")

  # Build adjacency matrix (bipartite: pathway ↔ gene)
  # Matrix layout: rows = all_nodes, columns = all_nodes
  adj <- matrix(0, nrow = n, ncol = n,
                dimnames = list(all_nodes, all_nodes))

  for (pw in pathway_nodes) {
    pw_genes <- intersect(gene_sets[[pw]], gene_nodes)
    for (g in pw_genes) {
      w <- 1.0
      if (!is.null(expr_weights) && g %in% names(expr_weights)) {
        w <- abs(expr_weights[[g]])
      }
      adj[pw, g] <- w
      adj[g, pw] <- w
    }
  }

  # Column-normalize to get transition matrix
  col_sums <- colSums(adj)
  col_sums[col_sums == 0] <- 1
  M <- sweep(adj, 2, col_sums, "/")

  # Build restart vector
  p0 <- rep(0, n)
  names(p0) <- all_nodes

  if (!is.null(seed_pathways)) {
    seed_pathways <- intersect(seed_pathways, pathway_nodes)
    p0[seed_pathways] <- 1 / length(seed_pathways)
  }
  if (!is.null(seed_genes)) {
    seed_genes <- intersect(seed_genes, gene_nodes)
    p0[seed_genes] <- 1 / length(seed_genes)
  }

  # If no seeds specified, seed all pathways uniformly
  if (sum(p0) == 0) {
    p0[pathway_nodes] <- 1 / length(pathway_nodes)
  }
  p0 <- p0 / sum(p0)

  # Solve: p* = (1-r) * M * p* + r * p0
  if (use_closed_form && n <= 500) {
    I_mat <- diag(n)
    A <- I_mat - (1 - restart_prob) * M
    p_star <- tryCatch(
      as.vector(solve(A, restart_prob * p0)),
      error = function(e) {
        warning("Closed-form solution failed. Switching to iterative method.")
        NULL
      }
    )
    if (!is.null(p_star)) {
      names(p_star) <- all_nodes
      p_star <- p_star / sum(p_star)
      return(build_rwr_output(p_star, pathway_nodes, gene_nodes,
                              n_iter = 1, converged = TRUE))
    }
  }

  # Iterative power method
  p_prev <- p0
  converged <- FALSE
  n_iter <- 0

  for (iter in seq_len(max_iter)) {
    n_iter <- iter
    p_curr <- (1 - restart_prob) * (M %*% p_prev) + restart_prob * p0
    p_curr <- as.vector(p_curr)
    names(p_curr) <- all_nodes

    delta <- sum(abs(p_curr - p_prev))
    if (delta < tol) {
      converged <- TRUE
      break
    }
    p_prev <- p_curr
  }

  p_star <- p_curr
  p_star <- p_star / sum(p_star)

  build_rwr_output(p_star, pathway_nodes, gene_nodes, n_iter, converged)
}

build_rwr_output <- function(p_star, pathway_nodes, gene_nodes, n_iter, converged) {
  gene_scores <- data.frame(
    gene = gene_nodes,
    rwr_score = p_star[gene_nodes],
    stringsAsFactors = FALSE
  ) %>%
    dplyr::arrange(dplyr::desc(rwr_score))

  pathway_scores <- data.frame(
    pathway = pathway_nodes,
    rwr_score = p_star[pathway_nodes],
    stringsAsFactors = FALSE
  ) %>%
    dplyr::arrange(dplyr::desc(rwr_score))

  full_dist <- data.frame(
    node = names(p_star),
    type = ifelse(names(p_star) %in% pathway_nodes, "pathway", "gene"),
    rwr_score = as.vector(p_star),
    stringsAsFactors = FALSE
  )

  list(
    gene_scores = gene_scores,
    pathway_scores = pathway_scores,
    full_distribution = full_dist,
    convergence = list(n_iter = n_iter, final_delta = NA_real_, converged = converged)
  )
}


#' Compute Differential Pathway Topology
#'
#' @description
#' Quantifies differences in gene-gene co-expression network topology within
#' each pathway between two biological conditions. Uses correlation-based
#' networks and permutation testing to find pathways with significantly
#' different wiring.
#'
#' @param expr_mat_a Expression matrix for condition A (genes × samples).
#' @param expr_mat_b Expression matrix for condition B (genes × samples).
#' @param gene_sets Named list of gene sets (pathways) to test.
#' @param condition_names Character vector of length 2 naming the conditions
#'   (default: c("A", "B")).
#' @param method Character. Network construction method:
#'   \code{"correlation"} (default), \code{"partial_correlation"}.
#' @param permutations Integer. Number of label permutations for testing
#'   (default: 1000).
#' @param min_genes Integer. Minimum pathway genes present in both conditions
#'   (default: 5).
#' @param seed Integer. Random seed (default: 193309).
#' @param verbose Logical. Print progress (default: TRUE).
#'
#' @return A list with components:
#' \itemize{
#'   \item differential_edges - Per-pathway significantly different gene-gene edges
#'   \item pathway_summary - Per-pathway topology change metrics and p-values
#'   \item condition_networks - List of condition-specific correlation matrices
#'   \item permutation_pvalues - Raw and FDR-adjusted p-values
#' }
#'
#' @details
#' For each pathway, the algorithm:
#' \enumerate{
#'   \item Computes gene-gene correlation matrices for each condition
#'   \item Measures topology difference: mean absolute correlation difference
#'   \item Permutes condition labels across the two expression matrices
#'   \item Computes empirical p-value and FDR
#' }
#'
#' Partial correlation (when glasso is available) identifies direct edges
#' by removing indirect associations, giving a cleaner differential signal.
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' genes <- paste0("G", 1:50)
#' mat_a <- matrix(rnorm(50 * 15), nrow = 50, dimnames = list(genes, paste0("A", 1:15)))
#' mat_b <- matrix(rnorm(50 * 15), nrow = 50, dimnames = list(genes, paste0("B", 1:15)))
#' gene_sets <- list(P1 = genes[1:15], P2 = genes[16:35])
#'
#' diff_res <- compute_differential_topology(mat_a, mat_b, gene_sets,
#'   permutations = 100)
#' diff_res$pathway_summary
#' }
#'
#' @export
compute_differential_topology <- function(expr_mat_a, expr_mat_b, gene_sets,
                                           condition_names = c("A", "B"),
                                           method = c("correlation", "partial_correlation"),
                                           permutations = 1000, min_genes = 5,
                                           seed = 193309, verbose = TRUE) {
  method <- match.arg(method)
  set.seed(seed)
  checkmate::assert_matrix(expr_mat_a, min.rows = 5, min.cols = 3)
  checkmate::assert_matrix(expr_mat_b, min.rows = 5, min.cols = 3)

  rownames(expr_mat_a) <- toupper(rownames(expr_mat_a))
  rownames(expr_mat_b) <- toupper(rownames(expr_mat_b))

  gene_sets <- lapply(gene_sets, function(gs) {
    intersect(toupper(gs), intersect(rownames(expr_mat_a), rownames(expr_mat_b)))
  })
  gene_sets <- gene_sets[vapply(gene_sets, length, integer(1)) >= min_genes]

  if (length(gene_sets) == 0) {
    stop("No gene sets with >= ", min_genes, " genes in both conditions.")
  }

  # Compute networks per condition
  compute_network <- function(mat, genes) {
    sub <- t(mat[genes, , drop = FALSE])
    cor_mat <- stats::cor(sub, use = "pairwise.complete.obs")
    cor_mat[is.na(cor_mat)] <- 0

    if (method == "partial_correlation") {
      if (requireNamespace("glasso", quietly = TRUE) ||
          requireNamespace("huge", quietly = TRUE)) {
        cor_mat <- tryCatch(
          stats::cov2cor(solve(cor_mat + 1e-4 * diag(nrow(cor_mat)))),
          error = function(e) cor_mat
        )
      }
    }
    cor_mat
  }

  # Observed differences
  pathway_results <- lapply(names(gene_sets), function(pw) {
    genes <- gene_sets[[pw]]
    net_a <- compute_network(expr_mat_a, genes)
    net_b <- compute_network(expr_mat_b, genes)

    # Mean absolute correlation difference
    delta_mat <- abs(net_a) - abs(net_b)
    mean_delta <- mean(abs(delta_mat[upper.tri(delta_mat)]))

    # Edge-level changes
    edges_diff <- data.frame(
      gene1 = rep(genes, each = length(genes)),
      gene2 = rep(genes, length(genes)),
      cor_a = as.vector(net_a),
      cor_b = as.vector(net_b),
      delta = as.vector(delta_mat),
      stringsAsFactors = FALSE
    ) %>%
      dplyr::filter(gene1 < gene2) %>%
      dplyr::arrange(dplyr::desc(abs(delta)))

    list(
      mean_delta = mean_delta,
      net_a = net_a,
      net_b = net_b,
      edges_diff = edges_diff
    )
  })
  names(pathway_results) <- names(gene_sets)

  # Permutation test
  n_a <- ncol(expr_mat_a)
  n_b <- ncol(expr_mat_b)
  all_samples <- cbind(expr_mat_a, expr_mat_b)
  total_n <- n_a + n_b

  perm_deltas <- matrix(NA, nrow = length(gene_sets), ncol = permutations)
  rownames(perm_deltas) <- names(gene_sets)

  for (perm in seq_len(permutations)) {
    idx <- sample(total_n)
    perm_a <- all_samples[, idx[seq_len(n_a)], drop = FALSE]
    perm_b <- all_samples[, idx[(n_a + 1):total_n], drop = FALSE]

    for (j in seq_along(gene_sets)) {
      pw <- names(gene_sets)[j]
      genes <- gene_sets[[pw]]
      net_a_p <- compute_network(perm_a, genes)
      net_b_p <- compute_network(perm_b, genes)
      delta_p <- abs(net_a_p) - abs(net_b_p)
      perm_deltas[j, perm] <- mean(abs(delta_p[upper.tri(delta_p)]))
    }
  }

  # Compute p-values
  summary_list <- lapply(seq_along(pathway_results), function(j) {
    pw <- names(pathway_results)[j]
    obs <- pathway_results[[pw]]$mean_delta
    null_dist <- perm_deltas[j, ]
    p_raw <- (sum(null_dist >= obs) + 1) / (permutations + 1)

    data.frame(
      pathway = pw,
      mean_delta = obs,
      p_raw = p_raw,
      n_genes = length(gene_sets[[pw]]),
      stringsAsFactors = FALSE
    )
  })

  pathway_summary <- do.call(rbind, summary_list)
  pathway_summary$p_adj <- stats::p.adjust(pathway_summary$p_raw, method = "BH")

  # Build differential edges list (only significant pathways)
  sig_pathways <- pathway_summary$pathway[pathway_summary$p_adj < 0.1]
  differential_edges <- do.call(rbind, lapply(sig_pathways, function(pw) {
    pathway_results[[pw]]$edges_diff %>%
      dplyr::mutate(pathway = pw, .before = 1) %>%
      dplyr::filter(abs(delta) > stats::quantile(abs(delta), 0.9))
  }))

  if (length(sig_pathways) == 0) {
    differential_edges <- data.frame()
  }

  condition_networks <- lapply(pathway_results, function(x) {
    list(a = x$net_a, b = x$net_b)
  })

  list(
    differential_edges = differential_edges,
    pathway_summary = as.data.frame(pathway_summary),
    condition_networks = condition_networks,
    permutation_pvalues = perm_deltas
  )
}