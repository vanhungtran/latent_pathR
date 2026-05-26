#' Build Biology-Aware Cost Matrix
#'
#' @description
#' Constructs a cost matrix for optimal transport that incorporates biological
#' pathway similarity. Pathways in similar categories have lower transport cost.
#'
#' @param pathway_levels Character vector of pathway names.
#' @param pathway_categories Data frame with pathway and category columns.
#'   If NULL, uses get_pathway_categories() (default: NULL).
#' @param within_category_cost Numeric. Cost for transport within same category
#'   (default: 0.5).
#' @param between_category_cost Numeric. Cost for transport between categories
#'   (default: 2.0).
#' @param diagonal_cost Numeric. Cost for staying in same pathway
#'   (default: 0.1).
#'
#' @return Cost matrix (pathway x pathway) for use in OT.
#'
#' @details
#' The cost matrix encourages transport between:
#' \itemize{
#'   \item Same pathway (lowest cost, diagonal)
#'   \item Same category (low cost)
#'   \item Different categories (high cost)
#' }
#'
#' @examples
#' \donttest{
#' pathways <- names(get_gene_sets("all62"))
#' cost_mat <- build_biology_cost_matrix(pathways)
#' dim(cost_mat)
#' }
#'
#' @export
build_biology_cost_matrix <- function(pathway_levels,
                                     pathway_categories = NULL,
                                     within_category_cost = 0.5,
                                     between_category_cost = 2.0,
                                     diagonal_cost = 0.1) {
  n <- length(pathway_levels)

  # Get categories
  if (is.null(pathway_categories)) {
    pathway_categories <- get_pathway_categories(pathway_levels)
  }

  # Map pathways to categories
  cat_map <- setNames(pathway_categories$category, pathway_categories$pathway)
  pathway_cats <- cat_map[pathway_levels]

  # Build cost matrix vectorized via outer comparison
  cost_mat <- outer(pathway_cats, pathway_cats,
                    FUN = function(a, b) ifelse(a == b, within_category_cost,
                                                between_category_cost))
  diag(cost_mat) <- diagonal_cost
  rownames(cost_mat) <- pathway_levels
  colnames(cost_mat) <- pathway_levels

  cost_mat
}

#' Compute Sinkhorn Optimal Transport
#'
#' @description
#' Computes entropically-regularized optimal transport (Sinkhorn algorithm)
#' between pathway distributions at consecutive timepoints.
#'
#' @param p Numeric vector. Source distribution (sums to 1).
#' @param q Numeric vector. Target distribution (sums to 1).
#' @param cost_matrix Square matrix. Transport cost between pathways.
#' @param epsilon Numeric. Entropic regularization parameter (default: 0.01).
#' @param max_iter Integer. Maximum iterations (default: 1000).
#' @param tol Numeric. Convergence tolerance (default: 1e-6).
#'
#' @return A list with components:
#' \itemize{
#'   \item transport_plan - Optimal transport matrix
#'   \item total_cost - Total transport cost
#'   \item n_iterations - Number of iterations to convergence
#'   \item converged - Whether algorithm converged
#' }
#'
#' @details
#' Uses the Sinkhorn-Knopp algorithm for fast approximate OT.
#' The entropic regularization makes the problem strongly convex and
#' enables efficient computation via matrix scaling.
#'
#' @examples
#' \donttest{
#' # Simple example with 3 pathways
#' p <- c(0.5, 0.3, 0.2)
#' q <- c(0.2, 0.5, 0.3)
#' cost <- matrix(c(0, 1, 2, 1, 0, 1, 2, 1, 0), nrow = 3)
#'
#' ot_result <- compute_sinkhorn_transport(p, q, cost, epsilon = 0.1)
#' ot_result$total_cost
#' }
#'
#' @export
compute_sinkhorn_transport <- function(p, q, cost_matrix,
                                      epsilon = 0.01,
                                      max_iter = 1000,
                                      tol = 1e-6) {
  # Check dimensions
  if (length(p) != length(q) || length(p) != nrow(cost_matrix)) {
    stop("Dimension mismatch between p, q, and cost_matrix")
  }

  # Normalize distributions
  p <- p / sum(p)
  q <- q / sum(q)

  # Gibbs kernel
  K <- exp(-cost_matrix / epsilon)

  # Sinkhorn iteration
  u <- rep(1, length(p))
  v <- rep(1, length(q))

  converged <- FALSE
  n_iter <- 0

  for (iter in seq_len(max_iter)) {
    n_iter <- iter

    # Update u
    u_prev <- u
    v_prev <- v
    Ku <- as.vector(K %*% v)
    Ku[Ku < 1e-16] <- 1e-16
    u <- p / Ku

    # Update v
    Ktu <- as.vector(t(K) %*% u)
    Ktu[Ktu < 1e-16] <- 1e-16
    v <- q / Ktu

    # Check convergence
    if (max(c(abs(u - u_prev), abs(v - v_prev))) < tol) {
      transport_plan <- diag(as.vector(u)) %*% K %*% diag(as.vector(v))
      marginal_residual <- max(c(
        abs(rowSums(transport_plan) - p),
        abs(colSums(transport_plan) - q)
      ))
      if (marginal_residual < tol) {
        converged <- TRUE
        break
      }
    }
  }

  # Compute transport plan
  transport_plan <- diag(as.vector(u)) %*% K %*% diag(as.vector(v))
  rownames(transport_plan) <- rownames(cost_matrix)
  colnames(transport_plan) <- colnames(cost_matrix)

  # Compute total cost
  total_cost <- sum(transport_plan * cost_matrix)

  # Entropic regularization term
  entropic_term <- epsilon * sum(transport_plan * log(transport_plan + 1e-10))

  list(
    transport_plan = transport_plan,
    total_cost = total_cost,
    entropic_cost = total_cost - entropic_term,
    n_iterations = n_iter,
    converged = converged,
    epsilon = epsilon
  )
}

#' Compute OT for Longitudinal Pathway Data
#'
#' @description
#' Computes optimal transport between pathway distributions across multiple
#' time intervals and groups using the Sinkhorn algorithm.
#'
#' @param prop_df Data frame with columns: group, time_bin, pathway, proportion.
#' @param time_levels Character vector of ordered time levels.
#' @param group_levels Character vector of ordered group levels.
#' @param cost_matrix Optional cost matrix. If NULL, uses biology-aware matrix.
#' @param epsilon Numeric. Sinkhorn regularization (default: 0.01). Decrease
#'   for more exact OT; increase for faster convergence.
#' @param warn_nonconvergence Logical. Emit a warning when Sinkhorn fails to
#'   converge within max_iter iterations (default: TRUE).
#'
#' @return Data frame with OT results for each group and interval.
#'
#' @export
compute_longitudinal_ot <- function(prop_df, time_levels, group_levels,
                                   cost_matrix = NULL, epsilon = 0.01,
                                   warn_nonconvergence = TRUE) {
  # Get pathway levels
  pathway_levels <- unique(prop_df$pathway)

  # Build cost matrix if needed
  if (is.null(cost_matrix)) {
    cost_matrix <- build_biology_cost_matrix(pathway_levels)
  } else {
    if (is.null(rownames(cost_matrix)) || is.null(colnames(cost_matrix))) {
      if (!identical(dim(cost_matrix), c(length(pathway_levels), length(pathway_levels)))) {
        stop("cost_matrix must either have pathway dimnames or match the number of pathways in prop_df")
      }
    } else {
      if (!all(pathway_levels %in% rownames(cost_matrix)) || !all(pathway_levels %in% colnames(cost_matrix))) {
        stop("cost_matrix rownames and colnames must cover all pathways in prop_df")
      }
      cost_matrix <- cost_matrix[pathway_levels, pathway_levels, drop = FALSE]
    }
  }

  # Compute mean proportions
  mean_prop <- prop_df %>%
    dplyr::group_by(group, time_bin, pathway) %>%
    dplyr::summarise(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop") %>%
    dplyr::group_by(group, time_bin) %>%
    dplyr::mutate(mean_prop = mean_prop / sum(mean_prop, na.rm = TRUE)) %>%
    dplyr::ungroup()

  interval_levels <- paste(head(time_levels, -1), tail(time_levels, -1), sep = " -> ")

  build_distribution <- function(group_df) {
    group_df %>%
      dplyr::select(pathway, mean_prop) %>%
      dplyr::right_join(
        data.frame(pathway = pathway_levels, stringsAsFactors = FALSE),
        by = "pathway"
      ) %>%
      dplyr::arrange(factor(pathway, levels = pathway_levels)) %>%
      dplyr::mutate(mean_prop = tidyr::replace_na(mean_prop, 0)) %>%
      dplyr::pull(mean_prop)
  }

  # Compute OT for each group and interval
  ot_results <- dplyr::bind_rows(lapply(group_levels, function(g) {
    dplyr::bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
      from_tp <- time_levels[i]
      to_tp <- time_levels[i + 1]

      from_df <- mean_prop %>%
        dplyr::filter(group == g, time_bin == from_tp)
      to_df <- mean_prop %>%
        dplyr::filter(group == g, time_bin == to_tp)

      # Handle missing pathways
      if (nrow(from_df) == 0 || nrow(to_df) == 0) {
        return(data.frame())
      }

      p <- build_distribution(from_df)
      q <- build_distribution(to_df)

      # Compute OT
      ot <- compute_sinkhorn_transport(p, q, cost_matrix, epsilon = epsilon)

      if (warn_nonconvergence && !ot$converged) {
        warning(sprintf(
          "Sinkhorn did not converge for group '%s' interval '%s -> %s'. ",
          g, from_tp, to_tp,
          "Try increasing epsilon or max_iter in compute_sinkhorn_transport()."
        ))
      }

      data.frame(
        group = g,
        interval = factor(paste(from_tp, to_tp, sep = " -> "), levels = interval_levels),
        ot_cost = ot$total_cost,
        entropic_cost = ot$entropic_cost,
        n_iterations = ot$n_iterations,
        converged = ot$converged
      )
    }))
  }))

  ot_results %>%
    dplyr::mutate(group = factor(group, levels = group_levels))
}

#' Compute Longitudinal OT Flows and Summary
#'
#' @description
#' Computes entropic optimal transport across consecutive timepoints and returns
#' both interval-level summary metrics and pathway-level transport flows.
#'
#' @param prop_df Data frame with columns: group, time_bin, pathway, proportion.
#' @param time_levels Character vector of ordered time levels.
#' @param group_levels Character vector of ordered group levels.
#' @param cost_matrix Optional cost matrix. If NULL, uses
#'   \code{\link{build_biology_cost_matrix}}.
#' @param epsilon Numeric. Sinkhorn regularization (default: 0.01).
#' @param min_flow Numeric. Minimum flow mass to retain in the long flow table
#'   (default: 0).
#' @param warn_nonconvergence Logical. Emit a warning when Sinkhorn fails to
#'   converge within max_iter iterations (default: TRUE).
#'
#' @return A list with components:
#' \itemize{
#'   \item summary - Interval-level OT cost summary
#'   \item flows - Long data frame of pathway-to-pathway transported mass
#'   \item pathway_levels - Pathway order used in the transport plans
#'   \item cost_matrix - Cost matrix used
#' }
#'
#' @export
compute_longitudinal_ot_flows <- function(prop_df, time_levels, group_levels,
                                          cost_matrix = NULL, epsilon = 0.01,
                                          min_flow = 0,
                                          warn_nonconvergence = TRUE) {
  pathway_levels <- sort(unique(prop_df$pathway))

  if (is.null(cost_matrix)) {
    cost_matrix <- build_biology_cost_matrix(pathway_levels)
  }

  mean_prop <- prop_df %>%
    dplyr::group_by(group, time_bin, pathway) %>%
    dplyr::summarise(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop") %>%
    tidyr::complete(group, time_bin, pathway = pathway_levels,
                    fill = list(mean_prop = 0)) %>%
    dplyr::group_by(group, time_bin) %>%
    dplyr::mutate(mean_prop = mean_prop / sum(mean_prop, na.rm = TRUE)) %>%
    dplyr::ungroup()

  interval_levels <- paste(head(time_levels, -1), tail(time_levels, -1), sep = " -> ")
  summary_list <- list()
  flow_list <- list()

  for (g in group_levels) {
    for (i in seq_len(length(time_levels) - 1)) {
      from_tp <- time_levels[i]
      to_tp <- time_levels[i + 1]

      p <- mean_prop %>%
        dplyr::filter(group == g, time_bin == from_tp) %>%
        dplyr::arrange(factor(pathway, levels = pathway_levels)) %>%
        dplyr::pull(mean_prop)

      q <- mean_prop %>%
        dplyr::filter(group == g, time_bin == to_tp) %>%
        dplyr::arrange(factor(pathway, levels = pathway_levels)) %>%
        dplyr::pull(mean_prop)

      if (length(p) == 0 || length(q) == 0) {
        next
      }

      ot <- compute_sinkhorn_transport(p, q, cost_matrix, epsilon = epsilon)

      if (warn_nonconvergence && !ot$converged) {
        warning(sprintf(
          "Sinkhorn did not converge for group '%s' interval '%s -> %s'. ",
          g, from_tp, to_tp,
          "Try increasing epsilon or max_iter in compute_sinkhorn_transport()."
        ))
      }

      key <- paste(g, from_tp, to_tp, sep = "::")
      summary_list[[key]] <- data.frame(
        group = g,
        interval = factor(paste(from_tp, to_tp, sep = " -> "), levels = interval_levels),
        ot_cost = ot$total_cost,
        entropic_cost = ot$entropic_cost,
        n_iterations = ot$n_iterations,
        converged = ot$converged,
        entropy = -sum(ot$transport_plan[ot$transport_plan > 0] *
                         log(ot$transport_plan[ot$transport_plan > 0]))
      )

      flow_tbl <- as.data.frame(ot$transport_plan) %>%
        tibble::rownames_to_column("from_pathway") %>%
        tidyr::pivot_longer(-from_pathway, names_to = "to_pathway",
                            values_to = "flow_mass") %>%
        dplyr::mutate(
          group = g,
          interval = factor(paste(from_tp, to_tp, sep = " -> "), levels = interval_levels)
        ) %>%
        dplyr::filter(flow_mass >= min_flow)

      flow_list[[key]] <- flow_tbl
    }
  }

  list(
    summary = dplyr::bind_rows(summary_list) %>%
      dplyr::mutate(group = factor(group, levels = group_levels)),
    flows = dplyr::bind_rows(flow_list) %>%
      dplyr::mutate(group = factor(group, levels = group_levels)),
    pathway_levels = pathway_levels,
    cost_matrix = cost_matrix,
    epsilon = epsilon
  )
}

#' Extract Top Transport Flows
#'
#' @description
#' Identifies the strongest transport flows from an optimal transport plan.
#'
#' @param transport_plan Matrix from compute_sinkhorn_transport.
#' @param pathway_levels Character vector of pathway names.
#' @param n_flows Integer. Number of top flows to extract (default: 20).
#' @param min_flow Numeric. Minimum flow value to include (default: 0.01).
#'
#' @return Data frame with columns: from_pathway, to_pathway, flow_mass.
#'
#' @export
extract_top_flows <- function(transport_plan, pathway_levels,
                             n_flows = 20, min_flow = 0.01) {
  flow_df <- as.data.frame(transport_plan) %>%
    tibble::rownames_to_column("from_pathway") %>%
    tidyr::pivot_longer(-from_pathway, names_to = "to_pathway", values_to = "flow_mass") %>%
    dplyr::filter(from_pathway != to_pathway, flow_mass >= min_flow) %>%
    dplyr::arrange(dplyr::desc(flow_mass)) %>%
    dplyr::slice_head(n = n_flows)

  # Clean up pathway names
  flow_df$from_pathway <- pathway_levels[match(flow_df$from_pathway, pathway_levels)]
  flow_df$to_pathway <- pathway_levels[match(flow_df$to_pathway, pathway_levels)]

  as.data.frame(flow_df)
}
