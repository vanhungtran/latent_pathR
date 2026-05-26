#' Fit Nonlinear Pathway GAMs
#'
#' @description
#' Fits generalized additive models (GAMs) for pathway trajectories, allowing
#' smooth nonlinear time effects and subject-level random effects. This is useful
#' when AD pathway dynamics are not well represented by a single linear slope.
#'
#' @param score_df Data frame with columns: subject, group, time_num, pathway,
#'   score.
#' @param pathway Character. Specific pathway to model, or NULL to fit all
#'   pathways and return a tidy summary.
#' @param formula Formula passed to \code{mgcv::gam}. The default fits
#'   group-specific smooth time curves plus a subject random effect.
#' @param spline_k Integer. Basis dimension used by the default formula
#'   (default: 5). Ignored when \code{formula} is supplied.
#' @param method Character. Estimation method passed to \code{mgcv::gam}
#'   (default: "REML").
#' @param min_obs Integer. Minimum complete observations required per pathway
#'   (default: 10).
#'
#' @return If \code{pathway} is supplied, an \code{mgcv} model object. Otherwise
#'   a list with parametric terms, smooth terms, and model metrics for each
#'   successfully fitted pathway.
#'
#' @export
fit_pathway_gam <- function(score_df, pathway = NULL, formula = NULL,
                            spline_k = 5, method = "REML", min_obs = 10) {
  if (!requireNamespace("mgcv", quietly = TRUE)) {
    stop("mgcv required. Install with: install.packages('mgcv')")
  }

  if (!is.null(pathway)) {
    dat <- prepare_gam_data(score_df, pathway, min_obs)
    gam_formula <- formula
    if (is.null(gam_formula)) {
      gam_formula <- stats::as.formula(
        paste0("score ~ group + s(time_num, by = group, k = ", spline_k,
               ") + s(subject, bs = 're')")
      )
    }

    return(tryCatch(
      mgcv::gam(gam_formula, data = dat, method = method),
      error = function(e) {
        warning("Failed to fit GAM for pathway ", pathway, ": ", e$message)
        NULL
      }
    ))
  }

  pathways <- unique(score_df$pathway)
  fits <- stats::setNames(vector("list", length(pathways)), pathways)

  for (pw in pathways) {
    fits[[pw]] <- fit_pathway_gam(
      score_df = score_df,
      pathway = pw,
      formula = formula,
      spline_k = spline_k,
      method = method,
      min_obs = min_obs
    )
  }

  fits <- fits[!vapply(fits, is.null, logical(1))]
  if (length(fits) == 0) {
    warning("No GAMs converged")
    return(NULL)
  }

  parametric_terms <- dplyr::bind_rows(lapply(names(fits), function(pw) {
    gam_parametric_terms(fits[[pw]]) %>%
      dplyr::mutate(pathway = pw, .before = 1)
  }))

  smooth_terms <- dplyr::bind_rows(lapply(names(fits), function(pw) {
    gam_smooth_terms(fits[[pw]]) %>%
      dplyr::mutate(pathway = pw, .before = 1)
  }))

  if (nrow(parametric_terms) > 0) {
    parametric_terms <- parametric_terms %>%
      dplyr::group_by(term) %>%
      dplyr::mutate(p_adj = stats::p.adjust(p.value, method = "BH")) %>%
      dplyr::ungroup()
  }

  if (nrow(smooth_terms) > 0) {
    smooth_terms <- smooth_terms %>%
      dplyr::group_by(term) %>%
      dplyr::mutate(p_adj = stats::p.adjust(p.value, method = "BH")) %>%
      dplyr::ungroup()
  }

  metrics <- dplyr::bind_rows(lapply(names(fits), function(pw) {
    sm <- summary(fits[[pw]])
    data.frame(
      pathway = pw,
      n = stats::nobs(fits[[pw]]),
      deviance_explained = sm$dev.expl,
      adjusted_r2 = sm$r.sq,
      aic = stats::AIC(fits[[pw]])
    )
  }))

  list(
    parametric_terms = as.data.frame(parametric_terms),
    smooth_terms = as.data.frame(smooth_terms),
    metrics = as.data.frame(metrics),
    models = fits,
    method = method,
    spline_k = spline_k
  )
}

#' Fit Functional PCA on Longitudinal Pathway Profiles
#'
#' @description
#' Builds subject-level pathway-by-time trajectories and performs PCA on the
#' resulting functional profile matrix. Components summarize coordinated AD
#' pathway dynamics across all measured timepoints.
#'
#' @param score_wide Data frame with samples as rows, pathway columns, and
#'   metadata columns: subject, group, time_bin.
#' @param pathway_levels Character vector of pathway columns to include.
#' @param time_levels Ordered character vector of time bins.
#' @param n_components Integer. Number of components to report (default: 3).
#' @param center Logical. Center trajectory features before PCA (default: TRUE).
#' @param scale. Logical. Scale trajectory features before PCA (default: TRUE).
#' @param impute Character. Missing-value strategy: \code{"feature_mean"} or
#'   \code{"zero"}.
#'
#' @return A list with subject scores, feature loadings, variance explained,
#'   the feature matrix used for PCA, and the raw \code{prcomp} object.
#'
#' @export
fit_functional_pca <- function(score_wide, pathway_levels, time_levels,
                               n_components = 3, center = TRUE, scale. = TRUE,
                               impute = c("feature_mean", "zero")) {
  impute <- match.arg(impute)
  value_cols <- intersect(pathway_levels, colnames(score_wide))
  if (length(value_cols) == 0) {
    stop("No pathway columns found in score_wide")
  }

  long_df <- score_wide %>%
    dplyr::select(subject, group, time_bin, dplyr::all_of(value_cols)) %>%
    dplyr::mutate(time_bin = factor(time_bin, levels = time_levels)) %>%
    tidyr::pivot_longer(
      dplyr::all_of(value_cols),
      names_to = "pathway",
      values_to = "score"
    ) %>%
    dplyr::group_by(subject, group, time_bin, pathway) %>%
    dplyr::summarise(score = mean(score, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(feature = paste(pathway, time_bin, sep = "__")) %>%
    dplyr::select(subject, group, feature, score)

  feature_order <- as.vector(outer(value_cols, time_levels, paste, sep = "__"))

  feature_df <- long_df %>%
    tidyr::pivot_wider(names_from = feature, values_from = score) %>%
    dplyr::select(subject, group, dplyr::any_of(feature_order))

  X <- as.matrix(feature_df[, setdiff(colnames(feature_df), c("subject", "group")),
                            drop = FALSE])
  storage.mode(X) <- "double"

  if (impute == "feature_mean") {
    for (j in seq_len(ncol(X))) {
      miss <- is.na(X[, j])
      if (all(miss)) {
        X[, j] <- 0
      } else if (any(miss)) {
        X[miss, j] <- mean(X[, j], na.rm = TRUE)
      }
    }
  } else {
    X[is.na(X)] <- 0
  }

  keep <- apply(X, 2, stats::sd, na.rm = TRUE) > 1e-10
  if (!any(keep)) {
    stop("All trajectory features have zero variance")
  }
  X <- X[, keep, drop = FALSE]

  pca <- stats::prcomp(X, center = center, scale. = scale.)
  n_keep <- min(n_components, ncol(pca$x))
  pc_names <- paste0("FPC", seq_len(n_keep))

  subject_scores <- data.frame(
    subject = feature_df$subject,
    group = feature_df$group,
    pca$x[, seq_len(n_keep), drop = FALSE],
    check.names = FALSE
  )
  colnames(subject_scores)[-(1:2)] <- pc_names

  rotation_keep <- pca$rotation[, seq_len(n_keep), drop = FALSE]
  colnames(rotation_keep) <- pc_names

  loadings <- as.data.frame(rotation_keep) %>%
    tibble::rownames_to_column("feature") %>%
    tidyr::separate(
      feature,
      into = c("pathway", "time_bin"),
      sep = "__",
      remove = FALSE,
      extra = "merge"
    ) %>%
    tidyr::pivot_longer(
      dplyr::all_of(pc_names),
      names_to = "component",
      values_to = "loading"
    ) %>%
    dplyr::mutate(abs_loading = abs(loading)) %>%
    dplyr::arrange(component, dplyr::desc(abs_loading))

  sdev2 <- pca$sdev^2
  variance_explained <- data.frame(
    component = paste0("FPC", seq_along(sdev2)),
    variance = sdev2,
    proportion = sdev2 / sum(sdev2),
    cumulative = cumsum(sdev2 / sum(sdev2))
  )

  list(
    subject_scores = as.data.frame(subject_scores),
    loadings = as.data.frame(loadings),
    variance_explained = variance_explained,
    feature_matrix = X,
    pca = pca,
    impute = impute
  )
}

#' Fit Lagged Panel Models for Pathway Dynamics
#'
#' @description
#' Fits interpretable autoregressive panel regressions predicting each pathway
#' at the next visit from its previous score and optional covariates such as
#' group and interval. This complements network-wide VAR models with
#' pathway-specific effect estimates.
#'
#' @param transition_pairs Data frame from \code{\link{make_transition_pairs}}.
#' @param pathway_levels Character vector of pathway names.
#' @param target Character. Specific target pathway, or NULL to fit all.
#' @param covariates Character vector of covariate columns to include when
#'   present in \code{transition_pairs} (default: c("group", "interval")).
#' @param include_self_lag Logical. Include the target pathway's own lagged
#'   score (default: TRUE).
#' @param include_cross_lags Logical. Include all other pathway lagged scores
#'   (default: FALSE).
#'
#' @return If \code{target} is supplied, an \code{lm} model object. Otherwise a
#'   list with tidy coefficient terms, model metrics, and fitted models.
#'
#' @export
fit_lagged_panel_model <- function(transition_pairs, pathway_levels,
                                   target = NULL,
                                   covariates = c("group", "interval"),
                                   include_self_lag = TRUE,
                                   include_cross_lags = FALSE) {
  value_cols <- intersect(pathway_levels, pathway_levels)
  if (length(value_cols) == 0) {
    stop("pathway_levels must contain at least one pathway")
  }

  if (!is.null(target)) {
    if (!target %in% pathway_levels) {
      stop("target must be included in pathway_levels")
    }
    formula <- build_lagged_panel_formula(
      target, pathway_levels, covariates, colnames(transition_pairs),
      include_self_lag, include_cross_lags
    )
    dat <- transition_pairs %>%
      tidyr::drop_na(dplyr::all_of(all.vars(formula)))

    if (nrow(dat) < length(stats::coef(stats::lm(formula, data = dat))) + 2) {
      warning("Few complete observations for target ", target,
              "; model may be unstable")
    }

    return(tryCatch(
      stats::lm(formula, data = dat),
      error = function(e) {
        warning("Failed to fit lagged panel model for pathway ", target, ": ",
                e$message)
        NULL
      }
    ))
  }

  fits <- stats::setNames(vector("list", length(pathway_levels)), pathway_levels)
  for (pw in pathway_levels) {
    fits[[pw]] <- fit_lagged_panel_model(
      transition_pairs = transition_pairs,
      pathway_levels = pathway_levels,
      target = pw,
      covariates = covariates,
      include_self_lag = include_self_lag,
      include_cross_lags = include_cross_lags
    )
  }

  fits <- fits[!vapply(fits, is.null, logical(1))]
  if (length(fits) == 0) {
    warning("No lagged panel models converged")
    return(NULL)
  }

  terms <- dplyr::bind_rows(lapply(names(fits), function(pw) {
    tidy_lm_terms(fits[[pw]]) %>%
      dplyr::mutate(pathway = pw, .before = 1)
  })) %>%
    dplyr::group_by(term) %>%
    dplyr::mutate(p_adj = stats::p.adjust(p.value, method = "BH")) %>%
    dplyr::ungroup()

  metrics <- dplyr::bind_rows(lapply(names(fits), function(pw) {
    sm <- summary(fits[[pw]])
    data.frame(
      pathway = pw,
      n = stats::nobs(fits[[pw]]),
      r2 = sm$r.squared,
      adjusted_r2 = sm$adj.r.squared,
      aic = stats::AIC(fits[[pw]])
    )
  }))

  list(
    terms = as.data.frame(terms),
    metrics = as.data.frame(metrics),
    models = fits,
    covariates = covariates,
    include_self_lag = include_self_lag,
    include_cross_lags = include_cross_lags
  )
}

prepare_gam_data <- function(score_df, pathway, min_obs) {
  pathway_value <- pathway
  dat <- score_df %>%
    dplyr::filter(.data$pathway == pathway_value) %>%
    tidyr::drop_na(subject, group, time_num, score) %>%
    dplyr::mutate(
      subject = factor(subject),
      group = factor(group)
    ) %>%
    as.data.frame()

  if (nrow(dat) < min_obs) {
    stop("Pathway ", pathway, " has fewer than ", min_obs,
         " complete observations")
  }
  dat
}

gam_parametric_terms <- function(fit) {
  tab <- as.data.frame(summary(fit)$p.table)
  if (nrow(tab) == 0) {
    return(data.frame(
      term = character(), estimate = numeric(), std.error = numeric(),
      statistic = numeric(), p.value = numeric()
    ))
  }
  data.frame(
    term = rownames(tab),
    estimate = tab[, "Estimate"],
    std.error = tab[, "Std. Error"],
    statistic = tab[, "t value"],
    p.value = tab[, "Pr(>|t|)"],
    row.names = NULL
  )
}

gam_smooth_terms <- function(fit) {
  tab <- as.data.frame(summary(fit)$s.table)
  if (nrow(tab) == 0) {
    return(data.frame(
      term = character(), edf = numeric(), ref.df = numeric(),
      statistic = numeric(), p.value = numeric()
    ))
  }
  data.frame(
    term = rownames(tab),
    edf = tab[, "edf"],
    ref.df = tab[, "Ref.df"],
    statistic = tab[, grep("^(F|Chi\\.sq)$", colnames(tab), value = TRUE)[1]],
    p.value = tab[, grep("p-value", colnames(tab), value = TRUE)[1]],
    row.names = NULL
  )
}

build_lagged_panel_formula <- function(target, pathway_levels, covariates,
                                       available_cols, include_self_lag,
                                       include_cross_lags) {
  response <- paste0("to__", target)
  predictors <- character()

  if (include_self_lag) {
    predictors <- c(predictors, paste0("from__", target))
  }

  if (include_cross_lags) {
    predictors <- c(predictors, paste0("from__", setdiff(pathway_levels, target)))
  }

  predictors <- c(predictors, intersect(covariates, available_cols))
  predictors <- predictors[predictors %in% available_cols]

  if (!response %in% available_cols) {
    stop("Missing response column: ", response)
  }
  if (length(predictors) == 0) {
    predictors <- "1"
  }

  stats::as.formula(paste(response, "~", paste(predictors, collapse = " + ")))
}

tidy_lm_terms <- function(fit) {
  coef_mat <- as.data.frame(summary(fit)$coefficients)
  data.frame(
    term = rownames(coef_mat),
    estimate = coef_mat[, "Estimate"],
    std.error = coef_mat[, "Std. Error"],
    statistic = coef_mat[, "t value"],
    p.value = coef_mat[, "Pr(>|t|)"],
    row.names = NULL
  )
}
