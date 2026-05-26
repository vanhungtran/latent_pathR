test_that("fit_functional_pca returns subject scores and loadings", {
  set.seed(42)
  pathways <- paste0("P", 1:4)
  score_wide <- expand.grid(
    subject = paste0("S", 1:8),
    time_bin = c("BL", "M3", "M6"),
    KEEP.OUT.ATTRS = FALSE
  )
  score_wide$group <- rep(c("CTL", "LS"), length.out = nrow(score_wide))
  for (pw in pathways) {
    score_wide[[pw]] <- rnorm(nrow(score_wide))
  }

  result <- fit_functional_pca(
    score_wide,
    pathway_levels = pathways,
    time_levels = c("BL", "M3", "M6"),
    n_components = 2
  )

  expect_type(result, "list")
  expect_s3_class(result$subject_scores, "data.frame")
  expect_s3_class(result$loadings, "data.frame")
  expect_true(all(c("FPC1", "FPC2") %in% names(result$subject_scores)))
  expect_true(all(c("pathway", "time_bin", "component", "loading") %in%
                    names(result$loadings)))
})

test_that("fit_lagged_panel_model returns terms and metrics", {
  set.seed(42)
  pathways <- paste0("P", 1:3)
  pairs <- data.frame(
    subject = paste0("S", 1:30),
    group = rep(c("CTL", "LS"), 15),
    interval = rep(c("BL -> M3", "M3 -> M6"), 15)
  )
  for (pw in pathways) {
    pairs[[paste0("from__", pw)]] <- rnorm(30)
    pairs[[paste0("to__", pw)]] <- 0.4 * pairs[[paste0("from__", pw)]] + rnorm(30)
  }

  result <- fit_lagged_panel_model(pairs, pathway_levels = pathways)

  expect_type(result, "list")
  expect_s3_class(result$terms, "data.frame")
  expect_s3_class(result$metrics, "data.frame")
  expect_equal(nrow(result$metrics), length(pathways))
  expect_true(all(c("pathway", "term", "estimate", "p_adj") %in%
                    names(result$terms)))
})

test_that("fit_pathway_gam returns nonlinear trajectory summaries", {
  skip_if_not_installed("mgcv")

  set.seed(42)
  score_df <- expand.grid(
    subject = paste0("S", 1:8),
    time_num = c(0, 3, 6, 9),
    pathway = paste0("P", 1:2),
    KEEP.OUT.ATTRS = FALSE
  )
  score_df$group <- rep(c("CTL", "LS"), length.out = nrow(score_df))
  score_df$score <- sin(score_df$time_num / 3) +
    ifelse(score_df$group == "LS", 0.3, 0) +
    rnorm(nrow(score_df), sd = 0.2)

  result <- fit_pathway_gam(score_df, spline_k = 4, min_obs = 8)

  expect_type(result, "list")
  expect_s3_class(result$smooth_terms, "data.frame")
  expect_s3_class(result$metrics, "data.frame")
  expect_equal(nrow(result$metrics), 2)
  expect_true(all(c("pathway", "deviance_explained", "aic") %in%
                    names(result$metrics)))
})
