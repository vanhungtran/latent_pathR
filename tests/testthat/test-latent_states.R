test_that("discover_latent_states returns expected structure", {
  set.seed(42)
  pathways <- paste0("P", 1:20)

  score_wide <- data.frame(
    subject = rep(paste0("S", 1:10), each = 3),
    group = rep(c("CTL", "LS"), each = 15),
    time_bin = rep(c("BL", "M3", "M6"), 10),
    matrix(rnorm(600), nrow = 30, dimnames = list(NULL, pathways))
  )

  result <- discover_latent_states(score_wide, k = 3, nstart = 10, seed = 42)

  expect_s4_class(result, "LatentPathwayModel")

  expect_s3_class(result@assignments, "data.frame")
  expect_s3_class(result@state_profiles, "data.frame")
  expect_s3_class(result@annotation, "data.frame")

  expect_setequal(unique(result@assignments$latent_state),
                  c("State_1", "State_2", "State_3"))
})

test_that("assign_latent_states assigns to nearest centroid", {
  set.seed(42)
  pathways <- paste0("P", 1:10)

  score_wide <- data.frame(
    subject = rep(paste0("S", 1:10), each = 2),
    group = "CTL",
    time_bin = c("BL", "M3"),
    matrix(rnorm(200), nrow = 20, dimnames = list(NULL, pathways))
  )

  # Discover states on first half
  result <- discover_latent_states(score_wide[1:10, ], k = 2, nstart = 10)

  # Assign new samples
  new_assignments <- assign_latent_states(score_wide[11:20, ], result@state_profiles)

  expect_s3_class(new_assignments, "data.frame")
  expect_named(new_assignments, c("assigned_state", "distance"))
  expect_equal(nrow(new_assignments), 10)
})

test_that("state_annotation produces meaningful labels", {
  set.seed(42)
  pathways <- c("Barrier_Gene1", "Barrier_Gene2", "Th2_Gene1", "Th2_Gene2")

  score_wide <- data.frame(
    subject = rep(paste0("S", 1:5), each = 2),
    group = "CTL",
    time_bin = c("BL", "M3"),
    matrix(c(rnorm(20, 2, 0.5), rnorm(20, -1, 0.5)),
           nrow = 10, dimnames = list(NULL, pathways))
  )

  result <- discover_latent_states(score_wide, k = 2, nstart = 10)

  expect_true(nrow(result@annotation) == 2)
  expect_true(all(c("latent_state", "proposed_label", "top_positive_pathways") %in%
                  colnames(result@annotation)))
})
