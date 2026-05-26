#' Fit Mixed-Effects Pathway Model
#'
#' @description
#' Fits linear mixed-effects models for longitudinal pathway trajectories,
#' modeling GSVA scores as a function of time with subject-level random effects.
#'
#' @param score_df Data frame with columns: subject, group, time_num, pathway, score.
#' @param pathway Character. Specific pathway to model, or NULL to fit all.
#' @param formula Formula. LME formula (default: score ~ time_num * group + (1|subject)).
#' @param reml Logical. Use REML estimation (default: TRUE).
#'
#' @return If pathway specified: lmer model object.
#'   If pathway NULL: data frame with tidy results for all pathways.
#'
#' @details
#' Default model: GSVA ~ time_num * group + (1 | subject)
#'
#' Tests for:
#' \itemize{
#'   \item Overall time effect (time_num)
#'   \item Group-specific time effects (time_num:groupNL, time_num:groupLS)
#'   \item Group differences at baseline (groupNL, groupLS)
#' }
#'
#' @examples
#' \donttest{
#' # Create example longitudinal data
#' set.seed(42)
#' score_df <- data.frame(
#'   subject = rep(paste0("S", 1:10), each = 15),
#'   group = rep(c("CTL", "LS"), each = 75),
#'   time_num = rep(c(0, 3, 6, 9, 12), 30),
#'   pathway = rep(rep(paste0("P", 1:3), each = 5), 10),
#'   score = rnorm(150)
#' )
#'
#' # Fit single pathway
#' # model <- fit_pathway_lme(score_df, pathway = "P1")
#'
#' # Fit all pathways
#' if (requireNamespace("lme4", quietly = TRUE) &&
#'     requireNamespace("lmerTest", quietly = TRUE)) {
#'   all_results <- fit_pathway_lme(score_df)
#' }
#' }
#'
#' @export
fit_pathway_lme <- function(score_df, pathway = NULL,
                            formula = score ~ time_num * group + (1 | subject),
                            reml = TRUE) {
  if (!requireNamespace("lme4", quietly = TRUE) ||
      !requireNamespace("lmerTest", quietly = TRUE)) {
    stop("lme4 and lmerTest required. Install with: install.packages(c('lme4', 'lmerTest'))")
  }

  if (!is.null(pathway)) {
    # Fit single pathway
    dat <- score_df %>% dplyr::filter(.data$pathway == pathway)

    fit <- tryCatch(
      lme4::lmer(formula, data = dat, REML = reml),
      error = function(e) {
        warning("Failed to fit model for pathway ", pathway, ": ", e$message)
        NULL
      }
    )
    return(fit)
  }

  # Fit all pathways
  pathways <- unique(score_df$pathway)

  results <- lapply(pathways, function(pw) {
    dat <- score_df %>% dplyr::filter(.data$pathway == pw)

    fit <- tryCatch(
      lme4::lmer(formula, data = dat, REML = reml),
      error = function(e) NULL
    )

    if (is.null(fit)) {
      return(NULL)
    }

    tidy_lmer_fixed_effects(fit) %>%
      dplyr::mutate(pathway = pw, .before = 1)
  })

  results <- results[!vapply(results, is.null, logical(1))]

  if (length(results) == 0) {
    warning("No models converged")
    return(NULL)
  }

  # Combine results
  all_terms <- dplyr::bind_rows(results) %>%
    dplyr::group_by(term) %>%
    dplyr::mutate(p_adj = stats::p.adjust(p.value, method = "BH")) %>%
    dplyr::ungroup()

  as.data.frame(all_terms)
}

tidy_lmer_fixed_effects <- function(fit) {
  if (requireNamespace("broom.mixed", quietly = TRUE)) {
    tidy_fit <- broom.mixed::tidy(fit, effects = "fixed")
    required_cols <- c("term", "estimate", "std.error", "df", "statistic", "p.value")
    for (nm in setdiff(required_cols, names(tidy_fit))) {
      tidy_fit[[nm]] <- NA_real_
    }
    return(tidy_fit %>% dplyr::select(dplyr::all_of(required_cols)))
  }

  coef_mat <- as.data.frame(summary(fit)$coefficients)
  coef_mat$term <- rownames(coef_mat)
  rownames(coef_mat) <- NULL

  col_map <- c(
    "Estimate" = "estimate",
    "Std. Error" = "std.error",
    "df" = "df",
    "t value" = "statistic",
    "Pr(>|t|)" = "p.value"
  )

  for (src in names(col_map)) {
    dest <- col_map[[src]]
    if (!src %in% names(coef_mat)) {
      coef_mat[[dest]] <- NA_real_
    } else {
      coef_mat[[dest]] <- coef_mat[[src]]
    }
  }

  coef_mat %>%
    dplyr::select(term, estimate, std.error, df, statistic, p.value)
}

#' Test Pathway Trajectory Differences
#'
#' @description
#' Tests for group-specific trajectory differences from mixed-effects results.
#' Computes slope differences and interaction p-values.
#'
#' @param mixed_terms Data frame from fit_pathway_lme with tidy results.
#' @param group_levels Character vector of group names (reference first).
#'   Default: c("CTL", "NL", "LS").
#' @param p_adjust_method Character. P-value adjustment method (default: "BH").
#'
#' @return Data frame with columns:
#' \itemize{
#'   \item pathway - Pathway name
#'   \item \code{GROUP_slope} - Slope per group
#'   \item \code{GROUP_p} - P-value for slope
#'   \item \code{GROUP_vs_REF_effect} - Slope difference vs reference
#'   \item \code{GROUP_vs_REF_p_adj} - Adjusted p-value for difference
#' }
#'
#' @details
#' Extracts slopes and tests for group differences in longitudinal trajectories.
#' Useful for identifying pathways with differential dynamics between groups.
#'
#' @export
test_pathway_trajectories <- function(mixed_terms,
                                      group_levels = c("CTL", "NL", "LS"),
                                      p_adjust_method = "BH") {
  ref_group <- group_levels[1]
  test_groups <- group_levels[-1]

  # Helper to extract estimate
  get_est <- function(df, term) {
    x <- df$estimate[df$term == term]
    if (length(x) == 0) 0 else x[1]
  }

  # Helper to extract p-value
  get_p <- function(df, term) {
    x <- df$p.value[df$term == term]
    if (length(x) == 0) NA_real_ else x[1]
  }

  # Compute slopes per pathway
  slope_by_group <- mixed_terms %>%
    dplyr::group_by(pathway) %>%
    dplyr::summarise(
      !!paste0(ref_group, "_slope") := get_est(dplyr::pick(dplyr::everything()), "time_num"),
      !!paste0(ref_group, "_p") := get_p(dplyr::pick(dplyr::everything()), "time_num"),
      .groups = "drop"
    )

  # Add test groups
  for (g in test_groups) {
    term_name <- paste0("time_num:group", g)

    group_slopes <- mixed_terms %>%
      dplyr::group_by(pathway) %>%
      dplyr::summarise(
        ref_slope = get_est(dplyr::pick(dplyr::everything()), "time_num"),
        int_slope = get_est(dplyr::pick(dplyr::everything()), term_name),
        int_p = get_p(dplyr::pick(dplyr::everything()), term_name),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        !!paste0(g, "_slope") := ref_slope + int_slope,
        !!paste0(g, "_p") := int_p,
        !!paste0(g, "_vs_", ref_group, "_effect") := int_slope,
        !!paste0(g, "_vs_", ref_group, "_p") := int_p
      ) %>%
      dplyr::select(pathway,
                    !!paste0(g, "_slope"),
                    !!paste0(g, "_p"),
                    !!paste0(g, "_vs_", ref_group, "_effect"),
                    !!paste0(g, "_vs_", ref_group, "_p"))

    slope_by_group <- dplyr::left_join(slope_by_group, group_slopes, by = "pathway")
  }

  # Adjust p-values
  p_cols <- grep("_p$|_vs_.*_p$", colnames(slope_by_group), value = TRUE)
  for (pc in p_cols) {
    adj_col <- sub("_p$", "_p_adj", pc)
    slope_by_group[[adj_col]] <- stats::p.adjust(slope_by_group[[pc]],
                                                  method = p_adjust_method)
  }

  as.data.frame(slope_by_group)
}

#' Summarize Mixed-Effects Results by Effect Direction
#'
#' @description
#' Summarizes mixed-effects results, counting pathways with significant
#' effects in each direction.
#'
#' @param mixed_terms Data frame from fit_pathway_lme.
#' @param term_filter Character. Regex to filter terms (default: "time_num").
#' @param p_threshold Numeric. FDR threshold (default: 0.1).
#'
#' @return Data frame with counts and pathway lists.
#'
#' @export
summarize_mixed_effects <- function(mixed_terms, term_filter = "time_num",
                                    p_threshold = 0.1) {
  filtered <- mixed_terms %>%
    dplyr::filter(grepl(term_filter, term)) %>%
    dplyr::mutate(
      effect_direction = dplyr::case_when(
        p_adj < p_threshold & estimate > 0 ~ "up",
        p_adj < p_threshold & estimate < 0 ~ "down",
        TRUE ~ "ns"
      )
    )

  summary <- filtered %>%
    dplyr::group_by(term, effect_direction) %>%
    dplyr::summarise(
      n_pathways = dplyr::n(),
      mean_estimate = mean(estimate, na.rm = TRUE),
      pathway_list = paste(pathway, collapse = "; "),
      .groups = "drop"
    )

  as.data.frame(summary)
}

#' Fit Latent Class Growth Model
#'
#' @description
#' Fits a Latent Class Mixed Model (LCMM) to discover patient trajectory
#' endotypes based on longitudinal pathway scores.
#'
#' @param score_df Data frame with columns: subject, time_num, pathway, score.
#' @param pathway_name Character. Specific pathway to model.
#' @param k Integer. Number of latent classes to discover (default: 2).
#' @param fixed Formula. Fixed effects (default: score ~ time_num).
#' @param random Formula. Random effects (default: ~ time_num).
#' @param mixture Formula. Variables with class-specific fixed effects (default: ~ time_num).
#'
#' @return A list with components:
#' \itemize{
#'   \item model - The fitted lcmm object
#'   \item class_assignments - Data frame mapping subjects to latent classes
#' }
#'
#' @export
fit_trajectory_classes <- function(score_df, pathway_name, k = 2,
                                   fixed = score ~ time_num,
                                   random = ~ time_num,
                                   mixture = ~ time_num) {
  if (!requireNamespace("lcmm", quietly = TRUE)) {
    stop("lcmm required. Install with: install.packages('lcmm')")
  }

  # lcmm strictly expects a standard data.frame and a numeric subject ID
  pathway_value <- pathway_name
  dat_clean <- score_df %>%
    dplyr::filter(.data$pathway == pathway_value) %>%
    tidyr::drop_na(score, time_num) %>%
    dplyr::mutate(subject_num = as.numeric(as.factor(subject))) %>%
    as.data.frame()

  # lcmm handles multi-class models better if initialized with a 1-class fit
  mod1 <- tryCatch(
    lcmm::hlme(
      fixed = fixed, random = random, subject = "subject_num",
      ng = 1, data = dat_clean
    ),
    error = function(e) stop("Failed to fit baseline 1-class LCMM: ", e$message)
  )

  if (k == 1) {
    return(list(model = mod1, k = 1, pathway = pathway_name))
  }

  # Fit k-class model
  mod_k <- tryCatch(
    lcmm::hlme(
      fixed = fixed, mixture = mixture, random = random,
      subject = "subject_num", ng = k, data = dat_clean, B = mod1
    ),
    error = function(e) stop("Failed to fit k-class LCMM: ", e$message)
  )

  # Map back the original subject strings
  subj_map <- dat_clean %>%
    dplyr::select(subject_num, subject) %>%
    dplyr::distinct()

  # Extract subject-level latent class assignments and probabilities
  assignments <- mod_k$pprob %>%
    dplyr::left_join(subj_map, by = "subject_num") %>%
    dplyr::select(subject, class, dplyr::starts_with("prob")) %>%
    dplyr::mutate(class = factor(class))

  list(
    model = mod_k, class_assignments = as.data.frame(assignments),
    k = k, pathway = pathway_name
  )
}
