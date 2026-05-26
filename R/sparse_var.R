#' Fit Sparse Vector Autoregression (VAR) Model
#'
#' @description
#' Fits an elastic-net regularized VAR model for pathway-to-pathway
#' temporal dependencies. Useful for discovering sparse directed networks.
#'
#' @param transition_pairs Data frame with paired observations (from make_transition_pairs).
#' @param pathway_levels Character vector of pathway names.
#' @param alpha Numeric. Elastic-net mixing parameter (0=ridge, 1=lasso, default: 0.5).
#' @param nlambda Integer. Number of lambda values to try (default: 100).
#' @param standardize Logical. Standardize predictors (default: TRUE).
#' @param lambda_rule Character. Which CV rule to use for the final edge matrix:
#'   \code{"lambda.min"} or \code{"lambda.1se"} (default: \code{"lambda.min"}).
#'
#' @return A list with components:
#' \itemize{
#'   \item coefficients - Sparse coefficient matrix
#'   \item edges - Tidy edge data frame with from, to, weight, lambda_used
#'   \item cv_fits - Cross-validation results per pathway
#'   \item lambda_summary - Per-target lambda, R-squared, and sparsity summary
#' }
#'
#' @details
#' For each target pathway j, fits:
#' Y_j(t+1) = sum_i beta_ij * Y_i(t) + error
#'
#' Using glmnet with elastic-net penalty to induce sparsity.
#'
#' @examples
#' \donttest{
#' # Requires glmnet
#' if (requireNamespace("glmnet", quietly = TRUE)) {
#'   set.seed(42)
#'   pathways <- paste0("P", 1:10)
#'
#'   # Create paired data
#'   pairs <- data.frame(subject = rep(1:10, 4))
#'   for (pw in pathways) {
#'     pairs[[paste0("from__", pw)]] <- rnorm(40)
#'     pairs[[paste0("to__", pw)]] <- rnorm(40)
#'   }
#'
#'   var_result <- fit_sparse_var(pairs, pathways, alpha = 0.5)
#'   head(var_result$edges)
#' }
#' }
#'
#' @export
fit_sparse_var <- function(transition_pairs, pathway_levels, alpha = 0.5,
                          nlambda = 100, standardize = TRUE,
                          lambda_rule = c("lambda.min", "lambda.1se")) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("glmnet required. Install with: install.packages('glmnet')")
  }
  lambda_rule <- match.arg(lambda_rule)

  from_cols <- paste0("from__", pathway_levels)
  to_cols <- paste0("to__", pathway_levels)

  X <- as.matrix(transition_pairs[, from_cols, drop = FALSE])
  Y <- as.matrix(transition_pairs[, to_cols, drop = FALSE])

  colnames(X) <- pathway_levels
  colnames(Y) <- pathway_levels

  # Fit models for each target pathway
  cv_fits <- list()
  coef_mat <- matrix(0, nrow = length(pathway_levels), ncol = length(pathway_levels))
  rownames(coef_mat) <- pathway_levels
  colnames(coef_mat) <- pathway_levels
  lambda_summary <- vector("list", length(pathway_levels))

  for (j in seq_along(pathway_levels)) {
    y_j <- Y[, j]

    # Skip if no variance
    if (stats::sd(y_j, na.rm = TRUE) < 1e-10) {
      next
    }

    # Cross-validated elastic net
    nfolds <- min(10, max(3, floor(nrow(X) / 3)))
    cv_fit <- glmnet::cv.glmnet(
      X, y_j,
      alpha = alpha,
      nlambda = nlambda,
      standardize = standardize,
      nfolds = nfolds
    )

    cv_fits[[pathway_levels[j]]] <- cv_fit
    lambda_used <- cv_fit[[lambda_rule]]

    # Extract coefficients at selected lambda
    coef_j <- coef(cv_fit, s = lambda_used)[-1, 1]  # Exclude intercept
    coef_mat[, j] <- coef_j

    pred <- as.numeric(stats::predict(cv_fit, newx = X, s = lambda_used))
    rss <- sum((y_j - pred)^2, na.rm = TRUE)
    tss <- sum((y_j - mean(y_j, na.rm = TRUE))^2, na.rm = TRUE)
    r2 <- if (tss > 0) 1 - rss / tss else NA_real_

    lambda_summary[[j]] <- data.frame(
      target_pathway = pathway_levels[j],
      lambda_min = cv_fit$lambda.min,
      lambda_1se = cv_fit$lambda.1se,
      lambda_used = lambda_used,
      nonzero_edges = sum(coef_j != 0),
      r2_training = r2
    )
  }

  # Convert to tidy edge format
  edge_df <- as.data.frame(coef_mat) %>%
    tibble::rownames_to_column("from") %>%
    tidyr::pivot_longer(-from, names_to = "to", values_to = "weight") %>%
    dplyr::left_join(
      dplyr::bind_rows(lambda_summary) %>%
        dplyr::transmute(to = target_pathway, lambda_used = lambda_used),
      by = "to"
    ) %>%
    dplyr::filter(abs(weight) > 0, from != to) %>%
    dplyr::arrange(dplyr::desc(abs(weight)))

  list(
    coefficients = coef_mat,
    edges = as.data.frame(edge_df),
    cv_fits = cv_fits,
    lambda_summary = dplyr::bind_rows(lambda_summary),
    alpha = alpha,
    lambda_rule = lambda_rule
  )
}

#' Bootstrap Edge Stability for Sparse VAR
#'
#' @description
#' Assesses edge stability using bootstrap resampling. Edges that appear
#' consistently across resamples are more reliable.
#'
#' @param transition_pairs Data frame with paired observations.
#' @param pathway_levels Character vector of pathway names.
#' @param n_boot Integer. Number of bootstrap samples (default: 100).
#' @param alpha Numeric. Elastic-net parameter (default: 0.5).
#' @param stability_threshold Numeric. Minimum selection proportion for stability
#'   (default: 0.6).
#' @param base_fit Optional result from \code{fit_sparse_var()}. When supplied,
#'   bootstrap models reuse the per-target \code{lambda_used} values from that fit.
#' @param standardize Logical. Passed to \code{glmnet::glmnet()} when refitting
#'   bootstrap models with fixed lambdas (default: TRUE).
#' @param seed Integer. Random seed (default: 193309).
#'
#' @return A list with components:
#' \itemize{
#'   \item stable_edges - Edges with stability >= threshold
#'   \item all_edges - All edges with selection proportions
#'   \item stability_matrix - Bootstrap selection frequencies
#'   \item base_fit - Sparse VAR fit used as the coefficient reference
#' }
#'
#' @export
bootstrap_edge_stability <- function(transition_pairs, pathway_levels,
                                   n_boot = 100, alpha = 0.5,
                                   stability_threshold = 0.6,
                                   base_fit = NULL,
                                   standardize = TRUE,
                                   seed = 193309) {
  set.seed(seed)

  if (is.null(base_fit)) {
    base_fit <- fit_sparse_var(
      transition_pairs,
      pathway_levels = pathway_levels,
      alpha = alpha,
      nlambda = 100,
      standardize = standardize,
      lambda_rule = "lambda.1se"
    )
  }

  lambda_lookup <- setNames(
    base_fit$lambda_summary$lambda_used,
    base_fit$lambda_summary$target_pathway
  )

  n <- nrow(transition_pairs)
  n_pathways <- length(pathway_levels)
  from_cols <- paste0("from__", pathway_levels)
  to_cols <- paste0("to__", pathway_levels)

  X <- as.matrix(transition_pairs[, from_cols, drop = FALSE])
  Y <- as.matrix(transition_pairs[, to_cols, drop = FALSE])
  colnames(X) <- pathway_levels
  colnames(Y) <- pathway_levels

  # Storage for edge selection
  edge_counts <- matrix(0, nrow = n_pathways, ncol = n_pathways)
  rownames(edge_counts) <- pathway_levels
  colnames(edge_counts) <- pathway_levels

  for (b in seq_len(n_boot)) {
    # Bootstrap sample
    idx <- sample(n, replace = TRUE)
    Xb <- X[idx, , drop = FALSE]
    Yb <- Y[idx, , drop = FALSE]

    coef_b <- matrix(0, nrow = n_pathways, ncol = n_pathways,
                     dimnames = list(pathway_levels, pathway_levels))

    for (target in pathway_levels) {
      lambda_use <- lambda_lookup[[target]]
      if (is.null(lambda_use) || is.na(lambda_use)) {
        next
      }

      fit_b <- tryCatch(
        glmnet::glmnet(
          Xb,
          Yb[, target],
          alpha = alpha,
          lambda = lambda_use,
          standardize = standardize,
          intercept = TRUE
        ),
        error = function(e) NULL
      )

      if (is.null(fit_b)) {
        next
      }

      beta <- as.matrix(stats::coef(fit_b))[-1, 1]
      coef_b[names(beta), target] <- beta
    }

    edge_counts <- edge_counts + (abs(coef_b) > 0) * 1L
  }

  # Compute stability proportions
  stability_mat <- edge_counts / n_boot
  coef_ref <- base_fit$coefficients

  # Get all edges with stability scores
  all_edges <- as.data.frame(stability_mat) %>%
    tibble::rownames_to_column("from") %>%
    tidyr::pivot_longer(-from, names_to = "to", values_to = "stability") %>%
    dplyr::mutate(weight = coef_ref[cbind(from, to)]) %>%
    dplyr::mutate(
      abs_weight = abs(weight),
      sign = ifelse(weight >= 0, "positive", "negative")
    ) %>%
    dplyr::filter(from != to) %>%
    dplyr::arrange(dplyr::desc(stability), dplyr::desc(abs_weight))

  # Stable edges
  stable_edges <- all_edges %>%
    dplyr::filter(stability >= stability_threshold, weight != 0)

  list(
    stable_edges = as.data.frame(stable_edges),
    all_edges = as.data.frame(all_edges),
    stability_matrix = stability_mat,
    n_boot = n_boot,
    stability_threshold = stability_threshold,
    base_fit = base_fit
  )
}

#' Select Stable Edges at Target Sparsity
#'
#' @description
#' Selects a specified number of stable edges, prioritizing those with
#' highest bootstrap stability.
#'
#' @param stability_result List from bootstrap_edge_stability.
#' @param n_edges Integer. Target number of edges (default: 50).
#' @param min_stability Numeric. Minimum stability required (default: 0.3).
#'
#' @return Data frame with selected edges.
#'
#' @export
select_stable_edges <- function(stability_result, n_edges = 50,
                               min_stability = 0.3) {
  stability_result$all_edges %>%
    dplyr::filter(stability >= min_stability) %>%
    dplyr::slice_head(n = n_edges)
}
