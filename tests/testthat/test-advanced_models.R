test_that("assign_pathways_to_latent_states assigns one state per pathway", {
  state_profiles <- data.frame(
    latent_state = c("State_1", "State_2"),
    label = c("A", "B"),
    P1 = c(2, 0),
    P2 = c(1, 3),
    P3 = c(-1, 4)
  )

  result <- assign_pathways_to_latent_states(state_profiles)

  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 3)
  expect_true(all(c("pathway", "latent_state", "latent_label", "state_z") %in%
                    names(result)))
})

test_that("compute_longitudinal_ot_flows returns summary and flow tables", {
  prop_df <- data.frame(
    group = rep(c("CTL", "LS"), each = 12),
    time_bin = rep(rep(c("BL", "M3"), each = 3), 4),
    pathway = rep(c("P1", "P2", "P3"), 8),
    proportion = c(0.5, 0.3, 0.2, 0.2, 0.5, 0.3,
                   0.4, 0.4, 0.2, 0.3, 0.4, 0.3,
                   0.3, 0.4, 0.3, 0.2, 0.6, 0.2,
                   0.6, 0.2, 0.2, 0.5, 0.3, 0.2)
  )

  result <- compute_longitudinal_ot_flows(
    prop_df,
    time_levels = c("BL", "M3"),
    group_levels = c("CTL", "LS"),
    epsilon = 0.05
  )

  expect_type(result, "list")
  expect_true(all(c("summary", "flows", "pathway_levels", "cost_matrix") %in%
                    names(result)))
  expect_s3_class(result$summary, "data.frame")
  expect_s3_class(result$flows, "data.frame")
  expect_equal(nrow(result$summary), 2)
  expect_true(all(c("from_pathway", "to_pathway", "flow_mass") %in% names(result$flows)))
})

test_that("compute_longitudinal_ot preserves pathway alignment when timepoints miss pathways", {
  prop_df <- data.frame(
    group = "CTL",
    time_bin = c("BL", "BL", "M3", "M3"),
    pathway = c("P3", "P1", "P3", "P1"),
    proportion = c(0.7, 0.3, 0.7, 0.3)
  )

  cost_matrix <- matrix(
    c(0, 5, 5,
      5, 0, 5,
      5, 5, 0),
    nrow = 3,
    dimnames = list(c("P1", "P2", "P3"), c("P1", "P2", "P3"))
  )

  result <- compute_longitudinal_ot(
    prop_df,
    time_levels = c("BL", "M3"),
    group_levels = "CTL",
    cost_matrix = cost_matrix,
    epsilon = 0.01,
    warn_nonconvergence = FALSE
  )

  expect_equal(nrow(result), 1)
  expect_lt(result$ot_cost, 1e-3)
})

test_that("nmf_pathway_decomposition brunet returns documented matrix dimensions", {
  set.seed(42)
  score_mat <- matrix(runif(12 * 5), nrow = 12, ncol = 5)
  rownames(score_mat) <- paste0("Sample", seq_len(nrow(score_mat)))
  colnames(score_mat) <- paste0("P", seq_len(ncol(score_mat)))

  result <- nmf_pathway_decomposition(
    score_mat,
    n_factors = 2,
    method = "brunet",
    n_init = 1,
    max_iter = 25,
    seed = 42
  )

  expect_type(result, "list")
  expect_equal(dim(result$W), c(ncol(score_mat), 2))
  expect_equal(dim(result$H), c(2, nrow(score_mat)))
  expect_true(all(is.finite(result$W)))
  expect_true(all(is.finite(result$H)))
  expect_true(all(result$W >= 0))
  expect_true(all(result$H >= 0))
})

test_that("nmf_pathway_decomposition records NNDSVD initialization metadata", {
  set.seed(7)
  score_mat <- matrix(runif(15 * 6), nrow = 15, ncol = 6)
  rownames(score_mat) <- paste0("Sample", seq_len(nrow(score_mat)))
  colnames(score_mat) <- paste0("P", seq_len(ncol(score_mat)))

  result <- nmf_pathway_decomposition(
    score_mat,
    n_factors = 3,
    method = "lee",
    n_init = 1,
    init = "nndsvd",
    max_iter = 50,
    seed = 7
  )

  expect_equal(result$initialization, "nndsvd")
  expect_equal(dim(result$W), c(ncol(score_mat), 3))
  expect_equal(dim(result$H), c(3, nrow(score_mat)))
  expect_true(all(is.finite(result$W)))
  expect_true(all(is.finite(result$H)))
  expect_true(all(result$W >= 0))
  expect_true(all(result$H >= 0))
})
