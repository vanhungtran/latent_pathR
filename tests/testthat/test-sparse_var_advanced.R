test_that("fit_sparse_var returns lambda summary and edges", {
  skip_if_not_installed("glmnet")

  set.seed(42)
  pathways <- paste0("P", 1:5)
  pairs <- data.frame(subject = paste0("S", 1:30))
  for (pw in pathways) {
    pairs[[paste0("from__", pw)]] <- rnorm(30)
    pairs[[paste0("to__", pw)]] <- rnorm(30)
  }

  result <- fit_sparse_var(
    pairs,
    pathway_levels = pathways,
    alpha = 0.75,
    nlambda = 25,
    lambda_rule = "lambda.1se"
  )

  expect_type(result, "list")
  expect_true("lambda_summary" %in% names(result))
  expect_s3_class(result$lambda_summary, "data.frame")
  expect_equal(nrow(result$lambda_summary), length(pathways))
  expect_true(all(c("target_pathway", "lambda_used", "r2_training") %in%
                    names(result$lambda_summary)))
})

test_that("bootstrap_edge_stability reuses base fit coefficients", {
  skip_if_not_installed("glmnet")

  set.seed(42)
  pathways <- paste0("P", 1:4)
  pairs <- data.frame(subject = paste0("S", 1:25))
  for (pw in pathways) {
    pairs[[paste0("from__", pw)]] <- rnorm(25)
    pairs[[paste0("to__", pw)]] <- rnorm(25)
  }

  base_fit <- fit_sparse_var(
    pairs,
    pathway_levels = pathways,
    alpha = 0.75,
    nlambda = 20,
    lambda_rule = "lambda.1se"
  )
  stability <- bootstrap_edge_stability(
    pairs,
    pathway_levels = pathways,
    n_boot = 10,
    alpha = 0.75,
    base_fit = base_fit,
    seed = 42
  )

  expect_s3_class(stability$all_edges, "data.frame")
  expect_true(all(c("stability", "weight", "abs_weight", "sign") %in%
                    names(stability$all_edges)))
  expect_equal(dim(stability$stability_matrix), c(length(pathways), length(pathways)))
})
