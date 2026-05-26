# ============================================================================
# Latent Factor Models — NMF, MOFA+, VAE Pathway Decomposition
# ============================================================================

latent_pathR_nndsvd_init <- function(X, n_factors) {
  svd_fit <- base::svd(X, nu = n_factors, nv = n_factors)

  singular_values <- svd_fit$d[seq_len(n_factors)]
  U <- svd_fit$u[, seq_len(n_factors), drop = FALSE]
  V <- svd_fit$v[, seq_len(n_factors), drop = FALSE]

  W <- matrix(0, nrow = nrow(X), ncol = n_factors)
  H <- matrix(0, nrow = n_factors, ncol = ncol(X))

  W[, 1] <- sqrt(singular_values[1]) * abs(U[, 1])
  H[1, ] <- sqrt(singular_values[1]) * abs(V[, 1])

  if (n_factors > 1) {
    for (factor_idx in 2:n_factors) {
      u_vec <- U[, factor_idx]
      v_vec <- V[, factor_idx]

      u_pos <- pmax(u_vec, 0)
      u_neg <- pmax(-u_vec, 0)
      v_pos <- pmax(v_vec, 0)
      v_neg <- pmax(-v_vec, 0)

      pos_norm <- sqrt(sum(u_pos^2)) * sqrt(sum(v_pos^2))
      neg_norm <- sqrt(sum(u_neg^2)) * sqrt(sum(v_neg^2))

      if (pos_norm >= neg_norm) {
        u_basis <- u_pos
        v_basis <- v_pos
        basis_norm <- pos_norm
      } else {
        u_basis <- u_neg
        v_basis <- v_neg
        basis_norm <- neg_norm
      }

      if (!is.finite(basis_norm) || basis_norm <= 0) {
        next
      }

      u_unit <- u_basis / sqrt(sum(u_basis^2))
      v_unit <- v_basis / sqrt(sum(v_basis^2))
      sigma_scale <- sqrt(singular_values[factor_idx] * basis_norm)

      W[, factor_idx] <- sigma_scale * u_unit
      H[factor_idx, ] <- sigma_scale * v_unit
    }
  }

  W[W < 1e-16] <- 1e-16
  H[H < 1e-16] <- 1e-16

  list(W = W, H = H)
}

#' NMF-Based Pathway Decomposition
#'
#' @description
#' Decomposes pathway score profiles using Non-negative Matrix Factorization (NMF)
#' to discover latent biological factors. Each factor represents a co-regulated
#' pathway module with non-negative loadings, making biological interpretation
#' straightforward.
#'
#' @param score_mat Matrix of pathway scores (samples × pathways). Must be
#'   non-negative. If negative values exist, they are shifted to positivity.
#' @param n_factors Integer. Number of latent factors to extract (default: 5).
#' @param method Character. NMF algorithm: \code{"lee"} (multiplicative updates,
#'   default) or \code{"brunet"} (Kullback-Leibler divergence).
#' @param n_init Integer. Number of random initializations (default: 50).
#'   The fit with the lowest residual sum of squares is retained.
#' @param init Character. Initialization strategy: 
#'   \code{"nndsvd"} (default) seeds the first run with a deterministic
#'   non-negative SVD-based initialization, while \code{"random"} uses
#'   random starts for all runs.
#' @param max_iter Integer. Maximum iterations per run (default: 2000).
#' @param seed Integer. Random seed for reproducibility (default: 193309).
#' @param tol Numeric. Convergence tolerance (default: 1e-6).
#'
#' @return A list with components:
#' \itemize{
#'   \item W - Basis matrix (pathways × factors): each column is a latent factor
#'         with pathway loadings
#'   \item H - Coefficient matrix (factors × samples): factor activity per sample
#'   \item H_long - Tidy data frame of sample × factor scores for downstream use
#'   \item factor_loadings - Tidy data frame of pathway loadings per factor
#'   \item rank_names - Character vector of factor names
#'   \item reconstruction_error - Final Frobenius error ||X - WH||
#'   \item n_iterations - Iterations to convergence
#'   \item converged - Logical indicating convergence
#'   \item initialization - Initialization used by the retained factorization
#' }
#'
#' @details
#' NMF factorizes a matrix X (samples × pathways) into two non-negative matrices
#' W (pathways × k) and H (k × samples) such that X ≈ WH.
#'
#' \strong{Biological interpretation:}
#' \itemize{
#'   \item W columns = latent factors: each is a weighted combination of pathways
#'   \item H rows = factor activity scores across samples
#'   \item Top-loading pathways on a factor suggest its biological identity
#' }
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' score_mat <- matrix(runif(100 * 20), nrow = 100, ncol = 20)
#' rownames(score_mat) <- paste0("Sample", 1:100)
#' colnames(score_mat) <- paste0("Pathway", 1:20)
#'
#' nmf_result <- nmf_pathway_decomposition(score_mat, n_factors = 4)
#' head(nmf_result$factor_loadings)
#' }
#' @export
nmf_pathway_decomposition <- function(score_mat, n_factors = 5,
                                       method = c("lee", "brunet"),
                                       n_init = 50,
                                       init = c("nndsvd", "random"),
                                       max_iter = 2000,
                                       seed = 193309, tol = 1e-6) {
  method <- match.arg(method)
  init_strategy <- match.arg(init)
  checkmate::assert_matrix(score_mat, min.rows = 5, min.cols = 3)
  checkmate::assert_int(n_factors, lower = 2, upper = min(dim(score_mat)) - 1)
  checkmate::assert_int(n_init, lower = 1)
  checkmate::assert_int(max_iter, lower = 10)

  # Ensure non-negativity
  X <- score_mat
  if (any(X < 0, na.rm = TRUE)) {
    shift <- abs(min(X, na.rm = TRUE)) + 0.01
    X <- X + shift
    message("Shifted scores by +", round(shift, 3), " to ensure non-negativity.")
  }
  X[is.na(X)] <- 0

  # Factorize pathways x samples so W stores pathway loadings and H stores
  # sample-level activities with the documented dimensions.
  X <- t(X)

  n_pathways <- nrow(X)
  n_samples <- ncol(X)

  # Store best fit
  best_error <- Inf
  best_W <- NULL
  best_H <- NULL
  best_niter <- 0
  best_converged <- FALSE
  best_init <- init_strategy

  for (init_idx in seq_len(n_init)) {
    if (init_idx == 1 && init_strategy == "nndsvd") {
      init_fit <- latent_pathR_nndsvd_init(X, n_factors)
      W <- init_fit$W
      H <- init_fit$H
      init_method <- "nndsvd"
    } else {
      set.seed(seed + init_idx - 1)
      W <- matrix(stats::runif(n_pathways * n_factors), nrow = n_pathways, ncol = n_factors)
      H <- matrix(stats::runif(n_factors * n_samples), nrow = n_factors, ncol = n_samples)
      W[W < 1e-16] <- 1e-16
      H[H < 1e-16] <- 1e-16
      init_method <- "random"
    }

    prev_error <- Inf
    converged <- FALSE

    for (iter in seq_len(max_iter)) {
      # Multiplicative update for W
      if (method == "lee") {
        # Euclidean distance updates (Lee & Seung 2001)
        WH <- W %*% H
        W_num <- X %*% t(H)
        W_den <- WH %*% t(H)
        W_den[W_den < 1e-16] <- 1e-16
        W <- W * (W_num / W_den)
        W[W < 1e-16] <- 1e-16

        # Update H
        WH <- W %*% H
        H_num <- t(W) %*% X
        H_den <- t(W) %*% WH
        H_den[H_den < 1e-16] <- 1e-16
        H <- H * (H_num / H_den)
        H[H < 1e-16] <- 1e-16

      } else {
        # KL divergence updates (Brunet et al. 2004)
        WH <- W %*% H
        WH[WH < 1e-16] <- 1e-16

        # Update H
        WH_inv <- X / WH
        H_den <- matrix(colSums(W), nrow = n_factors, ncol = n_samples)
        H_den[H_den < 1e-16] <- 1e-16
        H <- H * (t(W) %*% WH_inv) / H_den
        H[H < 1e-16] <- 1e-16

        # Recompute WH and update W
        WH <- W %*% H
        WH[WH < 1e-16] <- 1e-16
        WH_inv <- X / WH
        W_den <- matrix(rowSums(H), nrow = n_pathways, ncol = n_factors, byrow = TRUE)
        W_den[W_den < 1e-16] <- 1e-16
        W <- W * (WH_inv %*% t(H)) / W_den
        W[W < 1e-16] <- 1e-16
      }

      # Check convergence
      WH <- W %*% H
      error <- sqrt(sum((X - WH)^2))
      if (is.finite(prev_error) &&
          is.finite(error) &&
          abs(prev_error - error) / max(prev_error, 1) < tol) {
        converged <- TRUE
        break
      }
      prev_error <- error
    }

    if (error < best_error) {
      best_error <- error
      best_W <- W
      best_H <- H
      best_niter <- iter
      best_converged <- converged
      best_init <- init_method
    }
  }

  rownames(best_W) <- colnames(score_mat)
  rank_names <- paste0("Factor", seq_len(n_factors))
  colnames(best_W) <- rank_names
  rownames(best_H) <- rank_names
  colnames(best_H) <- rownames(score_mat)

  # Build tidy data frames
  H_long <- as.data.frame(t(best_H)) %>%
    tibble::rownames_to_column("sample") %>%
    tidyr::pivot_longer(-sample, names_to = "factor", values_to = "activity")

  loadings <- as.data.frame(best_W) %>%
    tibble::rownames_to_column("pathway") %>%
    tidyr::pivot_longer(-pathway, names_to = "factor", values_to = "loading")

  # Normalize loadings per factor for interpretability
  loadings <- loadings %>%
    dplyr::group_by(factor) %>%
    dplyr::mutate(loading_norm = loading / sum(loading)) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(factor, dplyr::desc(loading))

  list(
    W = best_W,
    H = best_H,
    H_long = as.data.frame(H_long),
    factor_loadings = as.data.frame(loadings),
    rank_names = rank_names,
    reconstruction_error = best_error,
    n_iterations = best_niter,
    converged = best_converged,
    n_factors = n_factors,
    method = method,
    initialization = best_init
  )
}

#' Interpret NMF Factors with Biological Categories
#'
#' @description
#' Annotates NMF latent factors with enriched biological categories,
#' top-loading pathways, and factor-level summaries for biological
#' interpretation.
#'
#' @param nmf_result List from \code{\link{nmf_pathway_decomposition}}.
#' @param pathway_categories Data frame with \code{pathway} and \code{category}
#'   columns. If NULL, uses \code{\link{get_pathway_categories}}.
#' @param top_n Integer. Number of top-loading pathways per factor (default: 8).
#'
#' @return Data frame with per-factor annotation:
#' \itemize{
#'   \item factor - Factor name
#'   \item top_pathways - Semicolon-separated top pathway names
#'   \item dominant_category - Most enriched biological category
#'   \item category_proportion - Proportion of top pathways in dominant category
#'   \item n_highly_loaded - Number of pathways with loading > mean + 1 sd
#'   \item proposed_label - Human-readable biological label
#' }
#'
#' @export
interpret_nmf_factors <- function(nmf_result, pathway_categories = NULL, top_n = 8) {
  loadings <- nmf_result$factor_loadings
  pathways <- unique(loadings$pathway)

  if (is.null(pathway_categories)) {
    pathway_categories <- get_pathway_categories(pathways)
  }

  loadings <- loadings %>%
    dplyr::left_join(pathway_categories, by = "pathway")

  # Per-factor annotation
  loadings %>%
    dplyr::group_by(factor) %>%
    dplyr::summarise(
      top_pathways = paste(
        pathway[dplyr::desc(loading)][seq_len(min(top_n, dplyr::n()))],
        collapse = "; "
      ),
      dominant_category = names(which.max(table(
        category[dplyr::desc(loading)][seq_len(min(top_n, dplyr::n()))]
      ))),
      category_proportion = {
        top_cats <- category[dplyr::desc(loading)][seq_len(min(top_n, dplyr::n()))]
        max(table(top_cats)) / length(top_cats)
      },
      n_highly_loaded = sum(loading > mean(loading) + stats::sd(loading)),
      loading_sd = stats::sd(loading),
      proposed_label = paste0(
        names(which.max(table(
          category[dplyr::desc(loading)][seq_len(min(top_n, dplyr::n()))]
        ))),
        ": ",
        paste(head(pathway[dplyr::desc(loading)], 2), collapse = " + ")
      ),
      .groups = "drop"
    )
}

#' Fit Factor Analysis on Pathway Scores
#'
#' @description
#' Performs classical factor analysis (with varimax rotation) on pathway scores
#' to identify latent dimensions of coordinated pathway activity. Unlike PCA,
#' factor analysis models measurement error and focuses on shared variance.
#'
#' @param score_mat Matrix of pathway scores (samples × pathways).
#' @param n_factors Integer. Number of latent factors (default: 5).
#' @param rotation Character. Rotation method: \code{"varimax"} (default),
#'   \code{"promax"}, or \code{"none"}.
#' @param fm Character. Factoring method: \code{"minres"} (minimum residual,
#'   default) or \code{"ml"} (maximum likelihood).
#' @param scale Logical. Scale pathways before analysis (default: TRUE).
#'
#' @return A list with components:
#' \itemize{
#'   \item loadings - Rotated factor loadings (pathways × factors)
#'   \item loadings_long - Tidy data frame of loadings
#'   \item scores - Factor scores per sample
#'   \item uniqueness - Uniqueness per pathway
#'   \item variance_explained - Variance explained per factor
#'   \item phi - Factor intercorrelation matrix (for oblique rotation)
#' }
#'
#' @details
#' Factor analysis decomposes the correlation matrix R as:
#' \deqn{R = \Lambda \Phi \Lambda' + \Psi}
#' where \eqn{\Lambda} is the loading matrix, \eqn{\Phi} is the factor
#' correlation matrix, and \eqn{\Psi} is the diagonal uniqueness matrix.
#'
#' @examples
#' \donttest{
#' score_mat <- matrix(rnorm(200), nrow = 20, ncol = 10,
#'   dimnames = list(paste0("S", 1:20), paste0("PW", 1:10)))
#' fa_result <- fit_factor_analysis(score_mat, n_factors = 3)
#' head(fa_result$loadings_long)
#' }
#'
#' @export
fit_factor_analysis <- function(score_mat, n_factors = 5,
                                 rotation = c("varimax", "promax", "none"),
                                 fm = c("minres", "ml"), scale = TRUE) {
  rotation <- match.arg(rotation)
  fm <- match.arg(fm)

  # Use psych package if available for better FA; otherwise implement classic
  if (requireNamespace("psych", quietly = TRUE)) {
    fa_fit <- psych::fa(
      score_mat, nfactors = n_factors, rotate = rotation, fm = fm
    )

    loadings_df <- as.data.frame(unclass(fa_fit$loadings))
    loadings_df$pathway <- rownames(loadings_df)
    rownames(loadings_df) <- NULL

    loadings_long <- loadings_df %>%
      tidyr::pivot_longer(-pathway, names_to = "factor", values_to = "loading")

    scores_df <- as.data.frame(fa_fit$scores)
    colnames(scores_df) <- paste0("Factor", seq_len(n_factors))
    scores_df$sample <- rownames(score_mat)

    var_exp <- data.frame(
      factor = paste0("Factor", seq_len(n_factors)),
      variance = fa_fit$values[seq_len(n_factors)],
      proportion = fa_fit$values[seq_len(n_factors)] / sum(fa_fit$values),
      cumulative = cumsum(fa_fit$values[seq_len(n_factors)]) / sum(fa_fit$values)
    )

    return(list(
      loadings = as.data.frame(loadings_df),
      loadings_long = as.data.frame(loadings_long),
      scores = as.data.frame(scores_df),
      uniqueness = fa_fit$uniquenesses,
      variance_explained = var_exp,
      phi = fa_fit$Phi,
      n_factors = n_factors,
      rotation = rotation
    ))
  }

  # Fallback: classical factor analysis via eigen-decomposition
  if (scale) {
    score_mat <- scale(score_mat)
  }
  R <- stats::cor(score_mat, use = "pairwise.complete.obs")
  R[is.na(R)] <- 0

  # Principal axis factoring
  eig <- eigen(R)
  n_keep <- min(n_factors, sum(eig$values > 0))
  lambda <- eig$vectors[, seq_len(n_keep), drop = FALSE] %*%
    diag(sqrt(pmax(eig$values[seq_len(n_keep)], 0)), n_keep)

  # Varimax rotation
  if (rotation == "varimax") {
    lambda <- stats::varimax(lambda)$loadings
  } else if (rotation == "promax") {
    lambda <- stats::promax(lambda)$loadings
  }

  loadings_df <- as.data.frame(lambda)
  rownames(loadings_df) <- colnames(score_mat)
  colnames(loadings_df) <- paste0("Factor", seq_len(n_keep))
  loadings_df$pathway <- rownames(loadings_df)
  rownames(loadings_df) <- NULL

  loadings_long <- loadings_df %>%
    tidyr::pivot_longer(-pathway, names_to = "factor", values_to = "loading")

  # Approximate factor scores via regression
  R_inv <- tryCatch(solve(R), error = function(e) MASS::ginv(R))
  scores <- score_mat %*% R_inv %*% as.matrix(lambda)
  colnames(scores) <- paste0("Factor", seq_len(n_keep))

  scores_df <- as.data.frame(scores)
  scores_df$sample <- rownames(score_mat)

  var_exp <- data.frame(
    factor = paste0("Factor", seq_len(n_keep)),
    variance = colSums(lambda^2),
    proportion = colSums(lambda^2) / sum(diag(R)),
    cumulative = cumsum(colSums(lambda^2)) / sum(diag(R))
  )

  list(
    loadings = as.data.frame(loadings_df),
    loadings_long = as.data.frame(loadings_long),
    scores = as.data.frame(scores_df),
    uniqueness = 1 - rowSums(lambda^2),
    variance_explained = var_exp,
    phi = NULL,
    n_factors = n_keep,
    rotation = rotation
  )
}

#' MOFA+ Integration for Multi-Omics Pathway Analysis
#'
#' @description
#' Integrates multiple data modalities (RNA, protein, ATAC) using Multi-Omics
#' Factor Analysis (MOFA+) via the mofapy2 Python package through reticulate.
#' Extracts latent factors that capture coordinated variation across omics layers.
#'
#' @param views Named list of matrices. Each element is one omics view
#'   (e.g., \code{list(RNA = rna_mat, Protein = prot_mat)}).
#'   Rows are samples, columns are features. All views must have the same
#'   sample order.
#' @param n_factors Integer. Number of latent factors (default: 10).
#' @param scale_views Logical. Scale each view to unit variance (default: TRUE).
#' @param likelihoods Character vector. Likelihood per view:
#'   \code{"gaussian"}, \code{"poisson"}, or \code{"bernoulli"}.
#'   Recycled if length 1.
#' @param seed Integer. Random seed (default: 193309).
#' @param verbose Logical. Show MOFA progress (default: FALSE).
#' @param conda_env Character. Conda environment name with mofapy2 installed.
#'   If NULL, uses the default Python environment (default: NULL).
#'
#' @return A list with:
#' \itemize{
#'   \item factors - Sample × factor matrix (Z)
#'   \item factor_loadings - Feature weights (W) per factor per view
#'   \item variance_explained - Variance explained per factor per view
#'   \item factor_data - Tidy long-format factor scores
#'   \item views_used - Names of the input views
#'   \item mofa_model - Raw reticulate Python object (NULL if fallback used)
#' }
#'
#' @details
#' \strong{Requirements:} This function requires the mofapy2 Python package.
#' Install with: \code{reticulate::py_install("mofapy2", pip = TRUE)}
#'
#' If mofapy2 is unavailable, falls back to concatenated PCA across views.
#'
#' @export
mofa_pathway_integration <- function(views, n_factors = 10,
                                      scale_views = TRUE,
                                      likelihoods = "gaussian",
                                      seed = 193309,
                                      verbose = FALSE,
                                      conda_env = NULL) {
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop("reticulate is required for MOFA+ integration. Install with: install.packages('reticulate')")
  }

  checkmate::assert_list(views, types = c("matrix", "data.frame"), min.len = 1,
                         names = "named")
  checkmate::assert_int(n_factors, lower = 2)

  # Validate sample alignment
  ns <- vapply(views, nrow, integer(1))
  if (length(unique(ns)) > 1) {
    stop("All views must have the same number of samples (rows). Found: ",
         paste(ns, collapse = ", "))
  }
  sample_names <- rownames(views[[1]])

  # Scale views
  if (scale_views) {
    views <- lapply(views, function(v) scale(v))
  }

  # Try MOFA2 Python
  has_mofa <- tryCatch({
    if (!is.null(conda_env)) {
      reticulate::use_condaenv(conda_env)
    }
    reticulate::import("mofa2")
    TRUE
  }, error = function(e) FALSE)

  if (has_mofa) {
    return(mofa_internal_python(views, n_factors, likelihoods, seed, verbose,
                                 sample_names))
  }

  # Fallback: concatenated PCA
  message("mofapy2 not available; falling back to concatenated PCA across views.")
  concat_mat <- do.call(cbind, lapply(names(views), function(vn) {
    mat <- views[[vn]]
    colnames(mat) <- paste(vn, colnames(mat), sep = "::")
    mat
  }))

  pca <- stats::prcomp(concat_mat, center = TRUE, scale. = TRUE, rank. = n_factors)
  factor_mat <- pca$x
  colnames(factor_mat) <- paste0("Factor", seq_len(min(n_factors, ncol(pca$x))))

  # Factor loadings per view
  loadings_list <- lapply(names(views), function(vn) {
    prefix <- paste0(vn, "::")
    cols <- grep(paste0("^", prefix), colnames(pca$rotation), value = TRUE)
    as.data.frame(pca$rotation[cols, , drop = FALSE]) %>%
      tibble::rownames_to_column("feature") %>%
      dplyr::mutate(feature = gsub(paste0("^", prefix), "", feature))
  })
  names(loadings_list) <- names(views)

  var_exp <- data.frame(
    factor = paste0("Factor", seq_len(min(n_factors, ncol(pca$x)))),
    variance = pca$sdev[seq_len(min(n_factors, ncol(pca$x)))]^2,
    proportion = pca$sdev[seq_len(min(n_factors, ncol(pca$x)))]^2 /
      sum(pca$sdev^2),
    cumulative = cumsum(pca$sdev[seq_len(min(n_factors, ncol(pca$x)))]^2) /
      sum(pca$sdev^2)
  )

  factor_data <- as.data.frame(factor_mat) %>%
    tibble::rownames_to_column("sample") %>%
    tidyr::pivot_longer(-sample, names_to = "factor", values_to = "score")

  list(
    factors = factor_mat,
    factor_loadings = loadings_list,
    variance_explained = var_exp,
    factor_data = as.data.frame(factor_data),
    views_used = names(views),
    mofa_model = NULL
  )
}

# Internal: MOFA+ via Python
mofa_internal_python <- function(views, n_factors, likelihoods, seed, verbose,
                                  sample_names) {
  mofa2 <- reticulate::import("mofa2")

  # Build MOFA entry point
  ent <- mofa2$entry_point$EntryPoint()

  # Set data options as a list
  ent$set_data_options(
    scale_views = TRUE,
    center_features = TRUE
  )

  # Set dimensions
  ent$set_data_df(views)
  ent$set_model_options(
    factors = as.integer(n_factors),
    likelihoods = as.list(likelihoods)
  )
  ent$set_train_options(
    maxiter = as.integer(2000),
    convergence_mode = "fast",
    startELBO = as.integer(1),
    freqELBO = as.integer(10),
    seed = as.integer(seed),
    verbose = verbose
  )

  # Build and train
  ent$build()
  ent$run()

  # Extract results
  model <- ent$model

  # Factor scores
  factors <- model$get_factors()
  if (length(factors) > 0) {
    factor_mat <- do.call(cbind, lapply(names(factors), function(f) {
      m <- factors[[f]]
      colnames(m) <- paste0(f, "_", colnames(m))
      m
    }))
    colnames(factor_mat) <- paste0("Factor", seq_len(ncol(factor_mat)))
    rownames(factor_mat) <- sample_names
  } else {
    factor_mat <- matrix(NA, nrow = length(sample_names), ncol = 0)
  }

  # Factor loadings
  weights <- model$get_weights()
  loadings_list <- lapply(names(weights), function(vn) {
    w <- weights[[vn]]
    as.data.frame(w) %>%
      tibble::rownames_to_column("feature")
  })
  names(loadings_list) <- names(views)

  # Variance explained
  var_exp <- model$calculate_variance_explained()
  var_exp_df <- as.data.frame(var_exp$r2_total)

  # Tidy factor data
  factor_data <- as.data.frame(factor_mat) %>%
    tibble::rownames_to_column("sample") %>%
    tidyr::pivot_longer(-sample, names_to = "factor", values_to = "score")

  list(
    factors = factor_mat,
    factor_loadings = loadings_list,
    variance_explained = var_exp_df,
    factor_data = as.data.frame(factor_data),
    views_used = names(views),
    mofa_model = model
  )
}

#' VAE-Based Latent Pathway Scoring
#'
#' @description
#' Trains a Variational Autoencoder (VAE) on pathway scores to learn a
#' compressed latent representation. Uses PyTorch via reticulate for the
#' neural network implementation. Falls back to PCA if torch is unavailable.
#'
#' @param score_mat Matrix of pathway scores (samples × pathways).
#' @param latent_dim Integer. Dimension of latent space (default: 5).
#' @param hidden_dims Integer vector. Hidden layer dimensions (default: c(32, 16)).
#' @param epochs Integer. Training epochs (default: 200).
#' @param batch_size Integer. Mini-batch size (default: 32).
#' @param learning_rate Numeric. Adam learning rate (default: 0.001).
#' @param beta Numeric. KL divergence weight (beta-VAE). Higher values encourage
#'   more disentangled representations (default: 1.0).
#' @param seed Integer. Random seed (default: 193309).
#' @param verbose Logical. Print training progress (default: TRUE).
#'
#' @return A list with components:
#' \itemize{
#'   \item latent_scores - Sample × latent_dim matrix of latent representations
#'   \item latent_data - Tidy long-format latent scores
#'   \item reconstruction - Reconstructed pathway scores
#'   \item reconstruction_error - MSE between input and reconstruction
#'   \item training_loss - Per-epoch total loss
#'   \item vae_model - Raw Python torch model (NULL if fallback used)
#'   \item latent_dim - Latent dimension used
#'   \item method - \code{"vae"} if torch was used, otherwise \code{"pca_fallback"}
#' }
#'
#' @details
#' \strong{Requirements:} This function requires PyTorch via reticulate.
#' Install with: \code{reticulate::py_install("torch", pip = TRUE)}
#'
#' The VAE consists of:
#' \itemize{
#'   \item Encoder: score_dim → hidden_dims → (mu, logvar) of size latent_dim
#'   \item Decoder: latent_dim → reverse(hidden_dims) → score_dim
#'   \item Loss: Reconstruction MSE + beta * KL divergence
#' }
#'
#' If torch is unavailable, falls back to PCA with \code{rank. = latent_dim}.
#'
#' @examples
#' \donttest{
#' score_mat <- matrix(rnorm(200), nrow = 20, ncol = 10)
#' # vae_result <- vae_pathway_scoring(score_mat, latent_dim = 3, epochs = 50)
#' }
#'
#' @export
vae_pathway_scoring <- function(score_mat, latent_dim = 5,
                                 hidden_dims = c(32, 16),
                                 epochs = 200, batch_size = 32,
                                 learning_rate = 0.001,
                                 beta = 1.0, seed = 193309,
                                 verbose = TRUE) {
  set.seed(seed)
  X <- as.matrix(score_mat)
  X[is.na(X)] <- 0
  X <- scale(X)

  n_samples <- nrow(X)
  score_dim <- ncol(X)

  if (!requireNamespace("reticulate", quietly = TRUE)) {
    warning("reticulate not available. Falling back to PCA.")
    return(vae_pca_fallback(X, latent_dim, "reticulate_missing"))
  }

  has_torch <- tryCatch({
    torch <- reticulate::import("torch")
    TRUE
  }, error = function(e) FALSE)

  if (!has_torch) {
    warning("PyTorch not available via reticulate. Falling back to PCA.")
    return(vae_pca_fallback(X, latent_dim, "torch_missing"))
  }

  vae_python_internal(
    X, latent_dim, hidden_dims, epochs, batch_size, learning_rate,
    beta, seed, verbose, score_dim, n_samples
  )
}

vae_python_internal <- function(X, latent_dim, hidden_dims, epochs, batch_size,
                                 lr, beta, seed, verbose, score_dim, n_samples) {
  torch <- reticulate::import("torch")
  np <- reticulate::import("numpy")

  # Define VAE module in Python
  reticulate::py_run_string("
import torch
import torch.nn as nn
import torch.optim as optim
import numpy as np

class PathwayVAE(nn.Module):
    def __init__(self, input_dim, hidden_dims, latent_dim):
        super(PathwayVAE, self).__init__()
        # Encoder
        layers = []
        prev_dim = input_dim
        for h in hidden_dims:
            layers.append(nn.Linear(prev_dim, h))
            layers.append(nn.ReLU())
            prev_dim = h
        self.encoder = nn.Sequential(*layers)
        self.mu = nn.Linear(hidden_dims[-1], latent_dim)
        self.logvar = nn.Linear(hidden_dims[-1], latent_dim)

        # Decoder
        dec_layers = []
        prev_dim = latent_dim
        for h in reversed(hidden_dims):
            dec_layers.append(nn.Linear(prev_dim, h))
            dec_layers.append(nn.ReLU())
            prev_dim = h
        dec_layers.append(nn.Linear(hidden_dims[0], input_dim))
        self.decoder = nn.Sequential(*dec_layers)

    def encode(self, x):
        h = self.encoder(x)
        return self.mu(h), self.logvar(h)

    def reparameterize(self, mu, logvar):
        std = torch.exp(0.5 * logvar)
        eps = torch.randn_like(std)
        return mu + eps * std

    def decode(self, z):
        return self.decoder(z)

    def forward(self, x):
        mu, logvar = self.encode(x)
        z = self.reparameterize(mu, logvar)
        return self.decode(z), mu, logvar
")

  # Training setup
  reticulate::py_run_string(sprintf("
input_dim = %d
hidden_dims = %s
latent_dim = %d
batch_size = %d
epochs = %d
lr = %f
beta = %f
device = torch.device('cpu')

model = PathwayVAE(input_dim, hidden_dims, latent_dim).to(device)
optimizer = optim.Adam(model.parameters(), lr=lr)

X_np = %s
X_t = torch.tensor(X_np, dtype=torch.float32)
dataset = torch.utils.data.TensorDataset(X_t)
dataloader = torch.utils.data.DataLoader(dataset, batch_size=batch_size, shuffle=True)

loss_history = []
for epoch in range(epochs):
    model.train()
    epoch_loss = 0.0
    for batch in dataloader:
        x = batch[0].to(device)
        optimizer.zero_grad()
        recon, mu, logvar = model(x)
        recon_loss = nn.functional.mse_loss(recon, x, reduction='sum')
        kl_loss = -0.5 * torch.sum(1 + logvar - mu.pow(2) - logvar.exp())
        loss = recon_loss + beta * kl_loss
        loss.backward()
        optimizer.step()
        epoch_loss += loss.item()
    loss_history.append(epoch_loss / len(dataloader.dataset))

model.eval()
with torch.no_grad():
    recon_full, mu_full, logvar_full = model(X_t)
    latent_z = mu_full.numpy()
    recon_np = recon_full.numpy()
",
  score_dim, paste0("(", paste(hidden_dims, collapse=","), ")"),
  latent_dim, batch_size, epochs, lr, beta,
  paste0("[", paste(apply(X, 1, function(r) paste0("[", paste(r, collapse=","), "]")), collapse=",\n"), "]")))

  # Extract results
  latent_z <- reticulate::py$latent_z
  recon_np <- reticulate::py$recon_np
  loss_history <- reticulate::py$loss_history

  colnames(latent_z) <- paste0("LD", seq_len(ncol(latent_z)))
  rownames(latent_z) <- rownames(X)
  colnames(recon_np) <- colnames(X)
  rownames(recon_np) <- rownames(X)

  latent_data <- as.data.frame(latent_z) %>%
    tibble::rownames_to_column("sample") %>%
    tidyr::pivot_longer(-sample, names_to = "dimension", values_to = "score")

  list(
    latent_scores = latent_z,
    latent_data = as.data.frame(latent_data),
    reconstruction = recon_np,
    reconstruction_error = mean((X - recon_np)^2),
    training_loss = unlist(loss_history),
    vae_model = reticulate::py$model,
    latent_dim = ncol(latent_z),
    method = "vae"
  )
}

vae_pca_fallback <- function(X, latent_dim, reason) {
  pca <- stats::prcomp(X, center = TRUE, scale. = TRUE, rank. = latent_dim)
  latent_z <- pca$x
  recon <- pca$x %*% t(pca$rotation)

  latent_data <- as.data.frame(latent_z) %>%
    tibble::rownames_to_column("sample") %>%
    tidyr::pivot_longer(-sample, names_to = "dimension", values_to = "score")

  list(
    latent_scores = latent_z,
    latent_data = as.data.frame(latent_data),
    reconstruction = recon,
    reconstruction_error = mean((X - recon)^2),
    training_loss = rep(NA_real_, 1),
    vae_model = NULL,
    latent_dim = ncol(latent_z),
    method = paste0("pca_fallback_", reason)
  )
}

# ============================================================================
# Generic latent factor extraction dispatch
# ============================================================================

#' Extract Latent Factors from Pathway Scores
#'
#' @description
#' Unified interface for latent factor extraction from pathway scores. Supports
#' NMF, Factor Analysis, and PCA-based factor extraction with a single
#' function call.
#'
#' @param score_mat Matrix of pathway scores (samples × pathways).
#' @param method Character. Method: \code{"nmf"} (default), \code{"fa"},
#'   \code{"pca"}, or \code{"vae"}.
#' @param n_factors Integer. Number of latent factors/dimensions (default: 5).
#' @param ... Additional arguments passed to the underlying method
#'   (\code{\link{nmf_pathway_decomposition}}, \code{\link{fit_factor_analysis}},
#'   \code{\link{compute_latent_trajectory}}, or \code{\link{vae_pathway_scoring}}).
#'
#' @return A list with method-specific results and a common \code{latent_data}
#'   component containing tidy sample × factor scores.
#'
#' @export
extract_latent_factors <- function(score_mat, method = c("nmf", "fa", "pca", "vae"),
                                    n_factors = 5, ...) {
  method <- match.arg(method)

  result <- switch(method,
    nmf = nmf_pathway_decomposition(score_mat, n_factors = n_factors, ...),
    fa = fit_factor_analysis(score_mat, n_factors = n_factors, ...),
    pca = {
      pca_result <- compute_latent_trajectory(
        as.data.frame(score_mat) %>%
          dplyr::mutate(subject = rownames(score_mat),
                        group = "all",
                        time_bin = "single"),
        n_components = n_factors
      )
      scores <- pca_result$scores
      latent_data <- data.frame(
        sample = rownames(score_mat),
        factor = "combined",
        score = scores[[paste0("PC", 1)]],
        stringsAsFactors = FALSE
      )
      list(scores = scores, loadings = pca_result$loadings,
           latent_data = latent_data)
    },
    vae = {
      vae_res <- vae_pathway_scoring(score_mat, latent_dim = n_factors, ...)
      list(scores = vae_res$latent_scores,
           latent_data = vae_res$latent_data,
           model = vae_res$vae_model,
           reconstruction_error = vae_res$reconstruction_error)
    }
  )

  result$method <- method
  result$n_factors <- n_factors
  result
}