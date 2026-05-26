#' Fit Ridge Regression Transition Model
#'
#' @description
#' Fits ridge regression models predicting pathway scores at time t+1 from
#' pathway scores at time t. Models the continuous-state dynamics of the
#' pathway network.
#'
#' @param score_pairs Data frame with paired observations from consecutive
#'   timepoints. Must contain columns: from__PATHWAY and to__PATHWAY for each
#'   pathway.
#' @param pathway_levels Character vector of pathway names.
#' @param lambda Numeric. Ridge penalty parameter (default: 5). Ignored when
#'   \code{cv_lambda = TRUE}.
#' @param scale Logical. Whether to standardize inputs (default: TRUE).
#' @param cv_lambda Logical. If TRUE, select lambda via leave-one-out cross-
#'   validation over a log-spaced grid (requires glmnet). Default: FALSE.
#' @param nlambda Integer. Number of lambda candidates for CV grid (default: 50).
#'
#' @return A list with components:
#' \itemize{
#'   \item coefficients - Transition coefficient matrix (pathway x pathway)
#'   \item overall_r2 - Overall R-squared across all pathways
#'   \item pathway_r2 - Per-pathway R-squared values
#'   \item coef_long - Tidy coefficient data frame
#'   \item lambda - Penalty parameter used (CV-selected when cv_lambda = TRUE)
#' }
#'
#' @details
#' The model fits: Y(t+1) = X(t) * B + error
#' where Y and X are standardized pathway score matrices.
#'
#' Analytic solution: \eqn{B = (X'X + \lambda I)^{-1} X'Y}
#'
#' When \code{cv_lambda = TRUE}, glmnet is used to pick the best lambda via
#' cross-validation (alpha = 0, pure ridge), averaged across all response
#' pathways.
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' pathways <- paste0("P", 1:10)
#' n <- 50
#'
#' score_pairs <- data.frame(
#'   subject = rep(paste0("S", 1:10), each = 5),
#'   group = rep(c("CTL", "LS"), length.out = n),
#'   interval = rep("BL -> M3", n)
#' )
#' for (pw in pathways) {
#'   score_pairs[[paste0("from__", pw)]] <- rnorm(n)
#'   score_pairs[[paste0("to__", pw)]] <- rnorm(n)
#' }
#'
#' # Fixed lambda
#' ridge_result <- fit_ridge_transition(score_pairs, pathways, lambda = 5)
#' ridge_result$overall_r2
#'
#' # CV-selected lambda (requires glmnet)
#' # ridge_cv <- fit_ridge_transition(score_pairs, pathways, cv_lambda = TRUE)
#' # ridge_cv$lambda
#' }
#'
#' @export
fit_ridge_transition <- function(score_pairs, pathway_levels, lambda = 5,
                                 scale = TRUE, cv_lambda = FALSE,
                                 nlambda = 50) {
  from_cols <- paste0("from__", pathway_levels)
  to_cols <- paste0("to__", pathway_levels)

  X <- as.matrix(score_pairs[, from_cols, drop = FALSE])
  Y <- as.matrix(score_pairs[, to_cols, drop = FALSE])
  colnames(X) <- pathway_levels
  colnames(Y) <- pathway_levels

  if (scale) {
    X <- scale(X)
    Y <- scale(Y)
  }

  # Cross-validate lambda if requested
  if (cv_lambda) {
    if (!requireNamespace("glmnet", quietly = TRUE)) {
      warning("glmnet not available for CV; using fixed lambda = ", lambda)
    } else {
      lambda_grid <- exp(seq(log(0.001), log(1000), length.out = nlambda))
      cv_lambdas <- vapply(seq_along(pathway_levels), function(j) {
        y_j <- Y[, j]
        if (stats::sd(y_j, na.rm = TRUE) < 1e-10) return(NA_real_)
        cv <- glmnet::cv.glmnet(X, y_j, alpha = 0, lambda = lambda_grid,
                                nfolds = min(10, nrow(X)))
        cv$lambda.min
      }, numeric(1))
      lambda <- median(cv_lambdas, na.rm = TRUE)
      message(sprintf("CV-selected lambda: %.4f (median across pathways)", lambda))
    }
  }

  # Analytic ridge solution (ridge penalty keeps matrix well-conditioned)
  B <- tryCatch(
    solve(t(X) %*% X + diag(lambda, ncol(X)), t(X) %*% Y),
    error = function(e) {
      stop("solve() failed despite ridge penalty (lambda = ", lambda, "). ",
           "Try a larger lambda value. Original error: ", e$message)
    }
  )
  rownames(B) <- pathway_levels
  colnames(B) <- pathway_levels

  Y_hat <- X %*% B
  overall_r2 <- 1 - sum((Y - Y_hat)^2, na.rm = TRUE) /
    sum((Y - colMeans(Y))^2, na.rm = TRUE)

  pathway_r2 <- data.frame(
    pathway = pathway_levels,
    r2 = vapply(seq_along(pathway_levels), function(j) {
      obs <- Y[, j]; pred <- Y_hat[, j]
      1 - sum((obs - pred)^2, na.rm = TRUE) /
        sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE)
    }, numeric(1))
  )

  coef_long <- as.data.frame(B) %>%
    tibble::rownames_to_column("from_pathway") %>%
    tidyr::pivot_longer(-from_pathway, names_to = "to_pathway",
                        values_to = "coefficient") %>%
    dplyr::arrange(dplyr::desc(abs(coefficient)))

  list(
    coefficients = B,
    overall_r2 = overall_r2,
    pathway_r2 = pathway_r2,
    coef_long = coef_long,
    lambda = lambda,
    cv_lambda = cv_lambda,
    n_pairs = nrow(score_pairs)
  )
}

#' Fit HMM-Style Latent State Model
#'
#' @description
#' Fits a Hidden Markov Model-style latent state model using k-means clustering
#' on pathway profiles, followed by transition probability estimation.
#'
#' @param score_wide Data frame with pathway scores (samples x pathways).
#'   Must include subject, group, time_bin columns.
#' @param k Integer. Number of hidden states (default: 5).
#' @param nstart Integer. Number of random starts (default: 100).
#' @param seed Integer. Random seed (default: 193309).
#' @param time_levels Character vector of ordered time levels.
#' @param group_levels Character vector of ordered group levels.
#'
#' @return A list with components:
#' \itemize{
#'   \item latent_states - Data frame with state assignments
#'   \item state_profiles - State centroid profiles
#'   \item transitions - State transition data frame
#'   \item transition_probs - Transition probability matrix
#'   \item kmeans_obj - Raw kmeans object
#' }
#'
#' @details
#' This is a wrapper around discover_latent_states that adds transition
#' modeling for HMM-style analysis.
#'
#' @export
fit_hmm_states <- function(score_wide, k = 5, nstart = 100, seed = 193309,
                           time_levels = NULL, group_levels = NULL) {
  # Discover latent states
  latent_result <- discover_latent_states(
    score_wide, k = k, nstart = nstart, seed = seed, scale_data = TRUE
  )

  # Get time/group levels if not provided
  if (is.null(time_levels)) {
    time_levels <- sort(unique(score_wide$time_bin))
  }
  if (is.null(group_levels)) {
    group_levels <- sort(unique(score_wide$group))
  }

  # Build interval levels
  interval_levels <- paste(head(time_levels, -1), tail(time_levels, -1), sep = " -> ")

  # Build wide format for transitions
  latent_wide <- latent_result@assignments %>%
    dplyr::select(subject, group, time_bin, latent_state) %>%
    tidyr::pivot_wider(
      names_from = time_bin,
      values_from = latent_state,
      values_fn = dplyr::first
    )

  # Build transitions per interval, filtering only on the two relevant timepoints
  state_levels_hmm <- unique(latent_result@state_profiles$latent_state)

  transitions <- dplyr::bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
    from_tp <- time_levels[i]
    to_tp <- time_levels[i + 1]

    latent_wide %>%
      dplyr::filter(!is.na(.data[[from_tp]]), !is.na(.data[[to_tp]])) %>%
      dplyr::transmute(
        subject = subject,
        group = factor(group, levels = group_levels),
        interval = factor(paste(from_tp, to_tp, sep = " -> "), levels = interval_levels),
        from = factor(.data[[from_tp]], levels = state_levels_hmm),
        to = factor(.data[[to_tp]], levels = state_levels_hmm)
      )
  }))

  # Compute transition probabilities
  transition_probs <- transitions %>%
    dplyr::count(group, interval, from, to, name = "n", .drop = FALSE) %>%
    dplyr::group_by(group, interval, from) %>%
    dplyr::mutate(probability = n / sum(n)) %>%
    dplyr::ungroup()

  list(
    latent_states = latent_result@assignments,
    state_profiles = latent_result@state_profiles,
    state_annotation = latent_result@annotation,
    transitions = as.data.frame(transitions),
    transition_probs = as.data.frame(transition_probs),
    kmeans_obj = latent_result@kmeans_obj,
    k = k
  )
}

#' Fit True Hidden Markov Model via depmixS4
#'
#' @description
#' Fits a continuous-observation Hidden Markov Model (HMM) to longitudinal
#' pathway scores using the \pkg{depmixS4} package.
#'
#' @param score_wide Data frame with samples as rows, pathways as columns,
#'   plus metadata columns (subject, time_num).
#' @param pathway_levels Character vector of pathway names to include as emissions.
#' @param k Integer. Number of hidden states (default: 3).
#' @param scale Logical. Scale pathway scores before fitting (default: TRUE).
#' @param seed Integer. Random seed (default: 193309).
#'
#' @return A list with components:
#' \itemize{
#'   \item model - The fitted depmixS4 object
#'   \item posterior_states - Data frame with Viterbi state assignments per subject/time
#' }
#'
#' @export
fit_depmix_hmm <- function(score_wide, pathway_levels, k = 3,
                           scale = TRUE, seed = 193309) {
  if (!requireNamespace("depmixS4", quietly = TRUE)) {
    stop("depmixS4 required. Install with: install.packages('depmixS4')")
  }
  set.seed(seed)

  # Sort data by subject and time, drop missing obs for HMM fitting
  df <- score_wide %>%
    dplyr::arrange(subject, time_num) %>%
    tidyr::drop_na(dplyr::all_of(pathway_levels))

  if (scale) {
    df[pathway_levels] <- scale(df[pathway_levels])
  }

  # Count observations per subject (required by depmixS4 for sequence boundaries)
  ntimes <- df %>%
    dplyr::count(subject) %>%
    dplyr::pull(n)

  # Build response list for depmix (each pathway emission ~ 1)
  resp_list <- lapply(pathway_levels, function(pw) {
    stats::as.formula(paste(pw, "~ 1"))
  })
  fam_list <- rep(list(stats::gaussian()), length(pathway_levels))

  # Initialize model
  mod <- depmixS4::depmix(
    response = resp_list, data = df, nstates = k,
    family = fam_list, ntimes = ntimes
  )

  # Fit model
  fit_mod <- tryCatch(
    depmixS4::fit(mod, verbose = FALSE),
    error = function(e) stop("Failed to fit depmixS4 model: ", e$message)
  )

  # Extract posterior states (Viterbi sequence)
  post_df <- cbind(df[, c("subject", "time_num")], depmixS4::posterior(fit_mod))

  list(model = fit_mod, posterior_states = as.data.frame(post_df), k = k)
}

#' Compute Total Variation Distribution Shift
#'
#' @description
#' Computes total variation (TV) distance between pathway proportion
#' distributions at consecutive timepoints. This is a fast, parameter-free
#' alternative to full optimal transport.
#'
#' For biology-aware optimal transport with a pathway cost matrix, use
#' \code{\link{compute_longitudinal_ot}} from \file{optimal_transport.R}.
#'
#' @param prop_df Data frame with pathway proportions. Must have columns:
#'   subject, group, time_bin, pathway, proportion.
#' @param time_levels Character vector of ordered time levels.
#' @param group_levels Character vector of ordered group levels.
#'
#' @return Data frame with:
#' \itemize{
#'   \item group - Group identifier
#'   \item interval - Time interval
#'   \item total_variation - Total variation distance (0-1 scale)
#' }
#'
#' @details
#' Total variation distance between distributions P and Q is:
#' 0.5 * sum(|P_i - Q_i|)
#'
#' This measures how much the pathway composition changes between timepoints
#' without requiring a cost matrix. For transport that accounts for pathway
#' similarity, use \code{\link{compute_longitudinal_ot}}.
#'
#' @examples
#' \donttest{
#' props <- data.frame(
#'   subject = rep(paste0("S", 1:5), each = 6),
#'   group = rep(c("CTL", "LS"), each = 30),
#'   time_bin = rep(c("BL", "M3"), 15),
#'   pathway = rep(c("P1", "P2", "P3"), 10),
#'   proportion = runif(30)
#' )
#'
#' tv_result <- compute_tv_distribution_shift(props, c("BL", "M3"), c("CTL", "LS"))
#' tv_result
#' }
#'
#' @export
compute_tv_distribution_shift <- function(prop_df, time_levels, group_levels) {
  mean_prop <- prop_df %>%
    dplyr::group_by(group, time_bin, pathway) %>%
    dplyr::summarise(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop") %>%
    dplyr::group_by(group, time_bin) %>%
    dplyr::mutate(mean_prop = mean_prop / sum(mean_prop, na.rm = TRUE)) %>%
    dplyr::ungroup()

  interval_levels <- paste(head(time_levels, -1), tail(time_levels, -1), sep = " -> ")

  transport_summary <- dplyr::bind_rows(lapply(group_levels, function(g) {
    dplyr::bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
      from_tp <- time_levels[i]
      to_tp <- time_levels[i + 1]

      p <- mean_prop %>%
        dplyr::filter(group == g, time_bin == from_tp) %>%
        dplyr::select(pathway, from_prop = mean_prop)

      q <- mean_prop %>%
        dplyr::filter(group == g, time_bin == to_tp) %>%
        dplyr::select(pathway, to_prop = mean_prop)

      merged <- dplyr::full_join(p, q, by = "pathway") %>%
        dplyr::mutate(
          from_prop = tidyr::replace_na(from_prop, 0),
          to_prop = tidyr::replace_na(to_prop, 0),
          abs_delta = abs(to_prop - from_prop)
        )

      data.frame(
        group = g,
        interval = factor(paste(from_tp, to_tp, sep = " -> "), levels = interval_levels),
        total_variation = 0.5 * sum(merged$abs_delta)
      )
    }))
  }))

  transport_summary %>%
    dplyr::mutate(group = factor(group, levels = group_levels))
}

#' @describeIn compute_tv_distribution_shift Deprecated alias kept for
#'   backward compatibility. Use \code{compute_tv_distribution_shift} instead.
#' @export
compute_ot_distribution_shift <- function(prop_df, time_levels, group_levels) {
  .Deprecated("compute_tv_distribution_shift",
              msg = paste("compute_ot_distribution_shift() is deprecated.",
                          "It computes total variation distance, not optimal transport.",
                          "Use compute_tv_distribution_shift() for TV distance or",
                          "compute_longitudinal_ot() for full Sinkhorn OT."))
  compute_tv_distribution_shift(prop_df, time_levels, group_levels)
}

#' Create Transition Pairs from Longitudinal Data
#'
#' @description
#' Helper function to create paired observations from consecutive timepoints
#' for use in ridge regression and other transition models.
#'
#' @param score_wide Data frame with samples as rows, pathways as columns,
#'   plus metadata columns (subject, group, time_bin).
#' @param pathway_levels Character vector of pathway names.
#' @param time_levels Character vector of ordered time levels.
#'
#' @return Data frame with paired from__ and to__ columns for each pathway.
#'
#' @export
make_transition_pairs <- function(score_wide, pathway_levels, time_levels) {
  # Identify metadata columns
  meta_cols <- c("subject", "group", "time_bin", "time_num", "row_id")
  value_cols <- intersect(pathway_levels, colnames(score_wide))

  if (length(value_cols) == 0) {
    stop("No pathway columns found in score_wide")
  }

  interval_levels <- paste(head(time_levels, -1), tail(time_levels, -1), sep = " -> ")

  # Build pairs for each interval
  dplyr::bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
    from_tp <- time_levels[i]
    to_tp <- time_levels[i + 1]

    x <- score_wide %>%
      dplyr::filter(time_bin == from_tp) %>%
      dplyr::select(subject, group, dplyr::all_of(value_cols)) %>%
      dplyr::rename_with(~ paste0("from__", .x), dplyr::all_of(value_cols))

    y <- score_wide %>%
      dplyr::filter(time_bin == to_tp) %>%
      dplyr::select(subject, group, dplyr::all_of(value_cols)) %>%
      dplyr::rename_with(~ paste0("to__", .x), dplyr::all_of(value_cols))

    dplyr::inner_join(x, y, by = c("subject", "group")) %>%
      dplyr::mutate(
        interval = factor(paste(from_tp, to_tp, sep = " -> "), levels = interval_levels),
        .before = 1
      )
  }))
}
