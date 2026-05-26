test_that("build_markov_transitions returns expected structure", {
  dominant_states <- data.frame(
    subject = rep(paste0("S", 1:20), each = 3),
    group = rep(c("CTL", "LS"), each = 30),
    time_bin = rep(c("BL", "M3", "M6"), 20),
    dominant_pathway = sample(c("P1", "P2", "P3"), 60, replace = TRUE)
  )

  result <- build_markov_transitions(
    dominant_states,
    time_levels = c("BL", "M3", "M6"),
    group_levels = c("CTL", "LS")
  )

  expect_type(result, "list")
  expect_named(result, c("transition_df", "count_full", "overall_full",
                        "summary_by_group_interval", "summary_by_group",
                        "state_levels", "time_levels", "group_levels"))

  expect_s3_class(result$summary_by_group, "data.frame")
  expect_equal(nrow(result$summary_by_group), 2)
})

test_that("transition probabilities are valid", {
  dominant_states <- data.frame(
    subject = rep(paste0("S", 1:30), each = 3),
    group = "CTL",
    time_bin = rep(c("BL", "M3", "M6"), 30),
    dominant_pathway = sample(c("P1", "P2", "P3"), 90, replace = TRUE, prob = c(0.5, 0.3, 0.2))
  )

  result <- build_markov_transitions(
    dominant_states,
    time_levels = c("BL", "M3", "M6"),
    group_levels = "CTL"
  )

  # Probabilities should be between 0 and 1
  expect_true(all(result$count_full$probability >= 0, na.rm = TRUE))
  expect_true(all(result$count_full$probability <= 1, na.rm = TRUE))

  # Probabilities should sum to 1 within each from-state group
  prob_sums <- result$count_full %>%
    subset(row_total > 0) %>%
    aggregate(probability ~ group + interval + from, data = ., FUN = sum)
  expect_true(all(abs(prob_sums$probability - 1) < 0.01))
})

test_that("permutation_test_markov runs without errors", {
  set.seed(42)
  transition_df <- data.frame(
    subject = rep(paste0("S", 1:20), each = 2),
    group = rep(c("CTL", "LS"), each = 20),
    interval = "BL -> M3",
    from = sample(c("P1", "P2"), 40, replace = TRUE),
    to = sample(c("P1", "P2"), 40, replace = TRUE),
    changed = sample(c(TRUE, FALSE), 40, replace = TRUE)
  )

  result <- permutation_test_markov(
    transition_df,
    group_a = "CTL",
    group_b = "LS",
    n_perm = 100,
    seed = 42
  )

  expect_s3_class(result, "data.frame")
  expect_named(result, c("comparison", "statistic", "observed_distance",
                        "permutations", "p_value"))
  expect_equal(result$permutations, 100)
  expect_true(result$p_value >= 0 && result$p_value <= 1)
})

test_that("permutation_test_markov uses the correct transition matrix layout", {
  transition_df <- data.frame(
    subject = paste0("S", seq_len(20)),
    group = rep(c("A", "B"), each = 10),
    interval = "BL -> M3",
    from = c(rep("S1", 5), rep("S2", 5), rep("S1", 5), rep("S2", 5)),
    to = c(rep("S1", 4), "S2", rep("S2", 4), "S1", rep("S1", 2), rep("S2", 3), rep("S1", 1), rep("S2", 4)),
    changed = c(FALSE, FALSE, FALSE, FALSE, TRUE,
                FALSE, FALSE, FALSE, FALSE, TRUE,
                FALSE, FALSE, TRUE, TRUE, TRUE,
                TRUE, FALSE, FALSE, FALSE, FALSE)
  )

  result <- permutation_test_markov(
    transition_df,
    group_a = "A",
    group_b = "B",
    n_perm = 10,
    seed = 42
  )

  expected_a <- matrix(c(0.8, 0.2, 0.2, 0.8), nrow = 2, byrow = TRUE)
  expected_b <- matrix(c(0.4, 0.6, 0.2, 0.8), nrow = 2, byrow = TRUE)
  expected_distance <- sqrt(sum((expected_a - expected_b)^2))

  expect_equal(result$observed_distance, expected_distance, tolerance = 1e-8)
})

test_that("estimate_group_transitions returns valid matrices", {
  transition_df <- data.frame(
    subject = rep(paste0("S", 1:30), each = 2),
    group = rep(c("A", "B"), each = 30),
    interval = "BL -> M3",
    from = sample(c("S1", "S2", "S3"), 60, replace = TRUE),
    to = sample(c("S1", "S2", "S3"), 60, replace = TRUE),
    changed = sample(c(TRUE, FALSE), 60, replace = TRUE)
  )

  mats <- estimate_group_transitions(transition_df, groups = c("A", "B"))

  expect_type(mats, "list")
  expect_named(mats, c("A", "B"))

  # Each matrix should be square and rows sum to 1
  for (g in names(mats)) {
    mat <- mats[[g]]
    expect_equal(nrow(mat), ncol(mat))
    expect_true(all(abs(rowSums(mat) - 1) < 0.01 | rowSums(mat) == 0))
  }
})
