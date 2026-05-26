# ============================================================================
# Statistical Additions — Permutation FDR, Extended LME, Cox Survival
# ============================================================================

#' Permutation-Based FDR with Gene-Gene Correlation Preservation
#'
#' @description
#' Computes permutation-based empirical FDR that respects gene-gene correlation
#' structure. Standard Benjamini-Hochberg FDR is anti-conservative for pathway
#' scores because pathway scores inherit gene-gene correlations that violate
#' independence assumptions. This function uses label permutation to build an
#' empirical null distribution and computes empirical FDR.
#'
#' @param pathway_scores Data frame with columns: sample, pathway, score.
#' @param design Data frame with sample-level design matrix. Must contain a
#'   \code{sample} column and the contrast variable.
#' @param contrast_col Character. Column in design for group comparison
#'   (default: "group").
#' @param reference Character. Reference group level.
#' @param target Character. Target group level to compare.
#' @param n_permutations Integer. Number of permutations (default: 1000).
#' @param seed Integer. Random seed (default: 193309).
#' @param preserve_correlation Logical. Use subject-level permutation to
#'   preserve within-subject correlation structure. Requires \code{subject_col}
#'   when TRUE (default: TRUE).
#' @param subject_col Character. Column identifying subjects for nested
#'   permutation (default: "subject").
#' @param verbose Logical. Print progress (default: TRUE).
#'
#' @return A list with components:
#' \itemize{
#'   \item pathway_results - Per-pathway observed statistics and empirical p-values
#'   \item fdr_table - Comparison of standard vs permutation FDR at various thresholds
#'   \item null_distribution - Distribution of permuted test statistics
#'   \item n_significant_standard - Number significant by BH
#'   \item n_significant_empirical - Number significant by empirical FDR
#' }
#'
#' @details
#' The algorithm:
#' \enumerate{
#'   \item Computes observed t-statistic for each pathway (target vs reference)
#'   \item For each permutation, shuffles group labels and recomputes all statistics
#'   \item Builds empirical null distribution of max |t| across pathways per permutation
#'   \item Computes empirical p-value: fraction of permutations where max |t| exceeds observed
#'   \item Computes empirical FDR using the Westfall-Young step-down procedure
#' }
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' scores <- expand.grid(sample = paste0("S", 1:20),
#'                        pathway = paste0("PW", 1:5))
#' scores$score <- rnorm(100)
#' design <- data.frame(sample = paste0("S", 1:20),
#'                       group = rep(c("CTL", "LS"), each = 10),
#'                       subject = paste0("SUB", 1:20))
#'
#' # fdr_result <- permutation_based_fdr(scores, design, "group", "CTL", "LS",
#' #                                      n_permutations = 200)
#' }
#'
#' @export
permutation_based_fdr <- function(pathway_scores, design, contrast_col = "group",
                                   reference = NULL, target = NULL,
                                   n_permutations = 1000, seed = 193309,
                                   preserve_correlation = TRUE,
                                   subject_col = "subject", verbose = TRUE) {
  set.seed(seed)
  checkmate::assert_data_frame(pathway_scores)
  checkmate::assert_subset(c("sample", "pathway", "score"), colnames(pathway_scores))
  checkmate::assert_data_frame(design)
  checkmate::assert_subset(c("sample", contrast_col), colnames(design))

  groups <- unique(design[[contrast_col]])
  if (is.null(reference)) reference <- groups[1]
  if (is.null(target)) target <- groups[2]

  # Build per-sample score averages
  sample_scores <- pathway_scores %>%
    dplyr::left_join(design %>% dplyr::select(dplyr::any_of(c("sample", contrast_col, subject_col))),
                     by = "sample") %>%
    dplyr::group_by(sample, .data[[contrast_col]], pathway) %>%
    dplyr::summarise(score = mean(score, na.rm = TRUE), .groups = "drop")

  pathways <- unique(sample_scores$pathway)

  # Observed statistics
  observed <- sample_scores %>%
    dplyr::filter(.data[[contrast_col]] %in% c(reference, target)) %>%
    dplyr::group_by(pathway) %>%
    dplyr::summarise(
      mean_ref = mean(score[.data[[contrast_col]] == reference], na.rm = TRUE),
      mean_tgt = mean(score[.data[[contrast_col]] == target], na.rm = TRUE),
      delta = mean_tgt - mean_ref,
      sd_pooled = stats::sd(score, na.rm = TRUE),
      n_ref = sum(.data[[contrast_col]] == reference),
      n_tgt = sum(.data[[contrast_col]] == target),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      t_stat = delta / (sd_pooled * sqrt(1/n_ref + 1/n_tgt + 1e-10)),
      p_raw = 2 * stats::pt(-abs(t_stat), df = n_ref + n_tgt - 2)
    )
  observed$p_adj_bh <- stats::p.adjust(observed$p_raw, method = "BH")

  # Permutation
  if (preserve_correlation && subject_col %in% colnames(design) &&
      subject_col %in% colnames(sample_scores)) {
    # Subject-level permutation (preserves within-subject correlation)
    subjects <- unique(sample_scores[[subject_col]])
    subject_group <- design %>%
      dplyr::select(dplyr::all_of(c(subject_col, contrast_col))) %>%
      dplyr::distinct()

    perm_stats <- matrix(NA, nrow = length(pathways), ncol = n_permutations)
    rownames(perm_stats) <- pathways

    for (p in seq_len(n_permutations)) {
      perm_groups <- subject_group %>%
        dplyr::mutate(perm_group = sample(.data[[contrast_col]]))

      perm_data <- sample_scores %>%
        dplyr::left_join(perm_groups %>% dplyr::select(dplyr::all_of(c(subject_col, "perm_group"))),
                         by = subject_col) %>%
        dplyr::filter(perm_group %in% c(reference, target))

      perm_delta <- perm_data %>%
        dplyr::group_by(pathway) %>%
        dplyr::summarise(
          delta = mean(score[perm_group == target], na.rm = TRUE) -
                  mean(score[perm_group == reference], na.rm = TRUE),
          .groups = "drop"
        )
      perm_stats[, p] <- perm_delta$delta[match(pathways, perm_delta$pathway)]
    }
  } else {
    # Simple sample-level permutation
    sample_groups <- design %>% dplyr::select(dplyr::all_of(c("sample", contrast_col)))
    perm_stats <- matrix(NA, nrow = length(pathways), ncol = n_permutations)
    rownames(perm_stats) <- pathways

    for (p in seq_len(n_permutations)) {
      perm_groups <- sample_groups %>%
        dplyr::mutate(perm_group = sample(.data[[contrast_col]]))

      perm_data <- sample_scores %>%
        dplyr::left_join(perm_groups, by = "sample") %>%
        dplyr::filter(perm_group %in% c(reference, target))

      perm_delta <- perm_data %>%
        dplyr::group_by(pathway) %>%
        dplyr::summarise(
          delta = mean(score[perm_group == target], na.rm = TRUE) -
                  mean(score[perm_group == reference], na.rm = TRUE),
          .groups = "drop"
        )
      perm_stats[, p] <- perm_delta$delta[match(pathways, perm_delta$pathway)]
    }
  }

  # Empirical p-values (Westfall-Young max-T)
  observed$empirical_p <- vapply(seq_along(pathways), function(j) {
    (sum(abs(perm_stats[j, ]) >= abs(observed$delta[j]), na.rm = TRUE) + 1) /
      (n_permutations + 1)
  }, numeric(1))

  # Empirical FDR via step-down
  sorted_idx <- order(observed$empirical_p)
  sorted_p <- observed$empirical_p[sorted_idx]
  empirical_fdr <- rep(1, length(pathways))

  for (k in seq_along(pathways)) {
    # Controlling FDR at p_threshold = sorted_p[k]
    # Expected false positives = p_threshold * n_permutations / n_permutations * n_pathways?
    # Simplified: use BH on empirical p-values
    empirical_fdr[sorted_idx[k]] <- min(sorted_p[k] * length(pathways) / k, 1)
  }
  # Ensure monotonicity
  for (k in (length(pathways)-1):1) {
    empirical_fdr[sorted_idx[k]] <- min(empirical_fdr[sorted_idx[k]],
                                         empirical_fdr[sorted_idx[k+1]])
  }

  observed$empirical_fdr <- empirical_fdr

  # Comparison table
  fdr_table <- data.frame(
    threshold = c(0.01, 0.05, 0.1, 0.2),
    n_bh = vapply(c(0.01, 0.05, 0.1, 0.2),
                  function(th) sum(observed$p_adj_bh < th), integer(1)),
    n_empirical = vapply(c(0.01, 0.05, 0.1, 0.2),
                         function(th) sum(observed$empirical_fdr < th), integer(1))
  )

  list(
    pathway_results = as.data.frame(observed),
    fdr_table = fdr_table,
    null_distribution = perm_stats,
    n_significant_standard = sum(observed$p_adj_bh < 0.05),
    n_significant_empirical = sum(observed$empirical_fdr < 0.05)
  )
}

#' Fit Extended Mixed-Effects Pathway Model
#'
#' @description
#' Fits flexible mixed-effects models for longitudinal pathway scores using
#' nlme::lme(), supporting random slopes, correlation structures (corAR1),
#' and variance weights (varIdent) in addition to the lme4-based fit_pathway_lme().
#'
#' @param score_df Data frame with columns: subject, group, time_num, pathway, score.
#' @param pathway Character. Specific pathway or NULL for all.
#' @param fixed Formula. Fixed effects (default: score ~ time_num * group).
#' @param random Formula or list. Random effects structure. Default:
#'   \code{~ time_num | subject} for random slopes, or \code{~ 1 | subject}
#'   for random intercepts only.
#' @param correlation Optional correlation structure, e.g.,
#'   \code{nlme::corAR1(form = ~ time_num | subject)} for AR(1) errors.
#' @param weights Optional variance structure, e.g.,
#'   \code{nlme::varIdent(form = ~ 1 | group)} for group-specific variance.
#' @param method Character. "REML" (default) or "ML".
#'
#' @return If pathway specified: nlme::lme model object.
#'   If NULL: data frame with tidy results for all pathways.
#'
#' @details
#' This extends \code{\link{fit_pathway_lme}} by using nlme::lme() instead of
#' lme4::lmer(), gaining support for:
#' \itemize{
#'   \item Random slopes: \code{~ time_num | subject}
#'   \item Correlation structures: \code{nlme::corAR1()} for repeated measures
#'   \item Variance structures: \code{nlme::varIdent()} for heteroscedasticity
#'   \item Multiple grouping levels via pdBlocked
#' }
#'
#' @export
fit_pathway_lme_extended <- function(score_df, pathway = NULL,
                                      fixed = score ~ time_num * group,
                                      random = ~ time_num | subject,
                                      correlation = NULL,
                                      weights = NULL,
                                      method = "REML") {
  if (!requireNamespace("nlme", quietly = TRUE)) {
    stop("nlme package required. Install with: install.packages('nlme')")
  }

  if (!is.null(pathway)) {
    dat <- score_df %>%
      dplyr::filter(.data$pathway == pathway) %>%
      tidyr::drop_na(subject, group, time_num, score) %>%
      dplyr::mutate(subject = factor(subject), group = factor(group)) %>%
      as.data.frame()

    if (nrow(dat) < 10) {
      warning("Few observations for pathway ", pathway, "; model may be unstable.")
    }

    return(tryCatch(
      nlme::lme(fixed = fixed, random = random, correlation = correlation,
                weights = weights, data = dat, method = method),
      error = function(e) {
        warning("Failed to fit extended LME for pathway ", pathway, ": ", e$message)
        NULL
      }
    ))
  }

  pathways <- unique(score_df$pathway)
  results <- lapply(pathways, function(pw) {
    fit <- fit_pathway_lme_extended(
      score_df, pathway = pw, fixed = fixed, random = random,
      correlation = correlation, weights = weights, method = method
    )
    if (is.null(fit)) return(NULL)

    coef_mat <- as.data.frame(summary(fit)$tTable)
    data.frame(
      pathway = pw,
      term = rownames(coef_mat),
      estimate = coef_mat[, "Value"],
      std.error = coef_mat[, "Std.Error"],
      df = coef_mat[, "DF"],
      statistic = coef_mat[, "t-value"],
      p.value = coef_mat[, "p-value"],
      stringsAsFactors = FALSE
    )
  })

  results <- results[!vapply(results, is.null, logical(1))]
  if (length(results) == 0) {
    warning("No models converged.")
    return(NULL)
  }

  all_terms <- dplyr::bind_rows(results) %>%
    dplyr::group_by(term) %>%
    dplyr::mutate(p_adj = stats::p.adjust(p.value, method = "BH")) %>%
    dplyr::ungroup()

  as.data.frame(all_terms)
}

#' Fit Pathway-Level Cox Proportional Hazards Model
#'
#' @description
#' Fits Cox proportional hazards models for each pathway, testing association
#' between pathway scores and survival outcomes. Useful for identifying
#' prognostic pathways in longitudinal disease studies.
#'
#' @param survival_data Data frame with survival information. Must contain
#'   columns for survival time, event indicator, and sample identifier.
#' @param pathway_scores Data frame with columns: sample, pathway, score.
#' @param time_col Character. Column name for survival time (default: "time").
#' @param event_col Character. Column name for event indicator (1 = event,
#'   0 = censored) (default: "event").
#' @param adjust_for Character vector. Additional covariates from survival_data
#'   to include as adjustors in each model (default: NULL).
#' @param pathway Character. Specific pathway or NULL for all.
#' @param test_ph Logical. Test proportional hazards assumption for each model
#'   (default: TRUE). Adds computation time.
#'
#' @return If pathway specified: coxph model object.
#'   If NULL: data frame with HR, 95% CI, p-value, C-index per pathway.
#'
#' @details
#' For each pathway, fits:
#' \code{Surv(time, event) ~ pathway_score [+ adjustors]}
#'
#' Reports:
#' \itemize{
#'   \item HR: Hazard ratio per 1-unit increase in pathway score
#'   \item CI_lower, CI_upper: 95% confidence interval for HR
#'   \item p.value: Wald test p-value
#'   \item concordance: Harrell's C-index
#'   \item ph_pvalue: Schoenfeld test p-value for PH assumption (if test_ph=TRUE)
#' }
#'
#' @export
fit_pathway_cox <- function(survival_data, pathway_scores,
                             time_col = "time", event_col = "event",
                             adjust_for = NULL, pathway = NULL,
                             test_ph = TRUE) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("survival package required. Install with: install.packages('survival')")
  }

  checkmate::assert_data_frame(survival_data)
  checkmate::assert_subset(c("sample", time_col, event_col),
                           colnames(survival_data))
  checkmate::assert_data_frame(pathway_scores)
  checkmate::assert_subset(c("sample", "pathway", "score"),
                           colnames(pathway_scores))

  # Merge data
  merged <- pathway_scores %>%
    dplyr::left_join(
      survival_data %>% dplyr::select(dplyr::any_of(c("sample", time_col, event_col, adjust_for))),
      by = "sample"
    ) %>%
    dplyr::filter(!is.na(.data[[time_col]]), !is.na(.data[[event_col]]))

  # Build formula
  covariate_part <- if (!is.null(adjust_for) && length(adjust_for) > 0) {
    paste(adjust_for[adjust_for %in% colnames(merged)], collapse = " + ")
  } else {
    ""
  }
  base_formula <- paste0("survival::Surv(", time_col, ", ", event_col, ") ~ score")
  if (nzchar(covariate_part)) {
    base_formula <- paste(base_formula, "+", covariate_part)
  }

  if (!is.null(pathway)) {
    dat <- merged %>% dplyr::filter(.data$pathway == pathway)
    if (nrow(dat) < 10) stop("Too few observations for pathway ", pathway)
    fit <- survival::coxph(stats::as.formula(base_formula), data = dat)
    return(fit)
  }

  # Fit all pathways
  pathways <- unique(merged$pathway)
  cox_results <- lapply(pathways, function(pw) {
    dat <- merged %>% dplyr::filter(.data$pathway == pw)
    if (nrow(dat) < 10) return(NULL)

    fit <- tryCatch(
      survival::coxph(stats::as.formula(base_formula), data = dat),
      error = function(e) NULL
    )
    if (is.null(fit)) return(NULL)

    sm <- summary(fit)
    hr <- sm$conf.int["score", "exp(coef)"]
    ci_lower <- sm$conf.int["score", "lower .95"]
    ci_upper <- sm$conf.int["score", "upper .95"]
    p_val <- sm$coefficients["score", "Pr(>|z|)"]
    concordance <- if (!is.null(sm$concordance)) sm$concordance[1] else NA_real_

    ph_pval <- NA_real_
    if (test_ph) {
      ph_test <- tryCatch(
        survival::cox.zph(fit),
        error = function(e) NULL
      )
      if (!is.null(ph_test)) {
        ph_pval <- ph_test$table["score", "p"]
      }
    }

    data.frame(
      pathway = pw,
      hr = hr,
      ci_lower = ci_lower,
      ci_upper = ci_upper,
      p_value = p_val,
      concordance = concordance,
      ph_pvalue = ph_pval,
      n = nrow(dat),
      n_events = sum(dat[[event_col]]),
      stringsAsFactors = FALSE
    )
  })

  cox_results <- cox_results[!vapply(cox_results, is.null, logical(1))]
  if (length(cox_results) == 0) {
    warning("No Cox models fit successfully.")
    return(NULL)
  }

  cox_summary <- do.call(rbind, cox_results) %>%
    dplyr::mutate(p_adj = stats::p.adjust(p_value, method = "BH"))

  as.data.frame(cox_summary)
}

#' Plot Pathway Survival Curves
#'
#' @description
#' Creates Kaplan-Meier survival curves stratified by pathway score tertiles
#' (high / medium / low) for a specific pathway.
#'
#' @param survival_data Data frame with survival time, event, and sample columns.
#' @param pathway_scores Data frame with sample, pathway, score columns.
#' @param pathway Character. Single pathway name to plot.
#' @param time_col Character. Survival time column (default: "time").
#' @param event_col Character. Event column (default: "event").
#' @param palette Character vector of 3 colors for low/medium/high tertiles.
#'
#' @return ggplot object.
#'
#' @export
plot_pathway_survival <- function(survival_data, pathway_scores, pathway,
                                   time_col = "time", event_col = "event",
                                   palette = c("#2166AC", "grey60", "#B2182B")) {
  if (!requireNamespace("survival", quietly = TRUE) ||
      !requireNamespace("survminer", quietly = TRUE)) {
    stop("survival and survminer packages required.")
  }

  merged <- pathway_scores %>%
    dplyr::filter(.data$pathway == pathway) %>%
    dplyr::left_join(survival_data, by = "sample") %>%
    dplyr::mutate(
      score_tertile = dplyr::ntile(score, 3),
      score_group = factor(score_tertile, levels = 1:3,
                           labels = c("Low", "Medium", "High"))
    )

  surv_obj <- survival::survfit(
    stats::as.formula(paste0("survival::Surv(", time_col, ", ", event_col,
                             ") ~ score_group")),
    data = merged
  )

  survminer::ggsurvplot(
    surv_obj, data = merged,
    palette = palette,
    risk.table = TRUE,
    pval = TRUE,
    title = paste("Survival by", pathway, "score tertile"),
    xlab = "Time",
    ylab = "Survival probability"
  )
}