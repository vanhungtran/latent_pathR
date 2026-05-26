test_that("score_gene_sets returns tidy data frame", {
  set.seed(42)
  expr <- matrix(rnorm(1000 * 10), nrow = 1000,
                 dimnames = list(paste0("GENE", 1:1000), paste0("S", 1:10)))

  gene_sets <- list(
    Set1 = paste0("GENE", 1:20),
    Set2 = paste0("GENE", 21:40)
  )

  scores <- score_gene_sets(expr, gene_sets, is_counts = FALSE, verbose = FALSE)

  expect_s3_class(scores, "data.frame")
  expect_named(scores, c("sample", "pathway", "score"))
  expect_equal(nrow(scores), 20)  # 10 samples * 2 pathways
})

test_that("score_gene_sets filters by min_genes", {
  set.seed(42)
  expr <- matrix(rnorm(100 * 5), nrow = 100,
                 dimnames = list(paste0("GENE", 1:100), paste0("S", 1:5)))

  gene_sets <- list(
    GoodSet = paste0("GENE", 1:10),
    BadSet = c("NOTAPRESENT", "ALSONOTHERE")
  )

  scores <- score_gene_sets(expr, gene_sets, is_counts = FALSE,
                           min_genes = 2, verbose = FALSE)

  expect_equal(unique(scores$pathway), "GoodSet")
})

test_that("score_gene_sets handles case conversion", {
  set.seed(42)
  expr <- matrix(rnorm(50 * 3), nrow = 50,
                 dimnames = list(paste0("Gene", 1:50), paste0("S", 1:3)))

  gene_sets <- list(
    MixedCase = c("GENE1", "gene2", "Gene3")
  )

  scores <- score_gene_sets(expr, gene_sets, is_counts = FALSE, verbose = FALSE)
  expect_equal(nrow(scores), 3)
})

test_that("score_gene_sets supports SummarizedExperiment", {
  skip_if_not_installed("SummarizedExperiment")
  set.seed(42)
  expr_mat <- matrix(rnorm(100 * 5), nrow = 100,
                     dimnames = list(paste0("GENE", 1:100), paste0("S", 1:5)))
  col_data <- data.frame(group = c("A", "A", "B", "B", "C"), row.names = paste0("S", 1:5))
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = expr_mat), colData = col_data)

  gene_sets <- list(
    Set1 = paste0("GENE", 1:10),
    Set2 = paste0("GENE", 11:20)
  )

  se_scores <- score_gene_sets(se, gene_sets, is_counts = FALSE, verbose = FALSE)

  expect_s4_class(se_scores, "SummarizedExperiment")
  expect_equal(nrow(se_scores), 2)
  expect_equal(ncol(se_scores), 5)
  expect_equal(SummarizedExperiment::colData(se_scores)$group, col_data$group)
})

test_that("compute_pathway_proportions returns valid proportions", {
  scores_df <- data.frame(
    sample = rep(paste0("S", 1:5), each = 3),
    pathway = rep(c("P1", "P2", "P3"), 5),
    score = rnorm(15)
  )

  props <- compute_pathway_proportions(scores_df)

  expect_s3_class(props, "data.frame")
  expect_named(props, c("sample", "pathway", "score", "proportion"))

  # Proportions should sum to 1 per sample
  prop_sums <- tapply(props$proportion, props$sample, sum)
  expect_true(all(abs(prop_sums - 1) < 0.01))

  # Proportions should be non-negative
  expect_true(all(props$proportion >= 0))
})

test_that("compute_pathway_proportions supports SummarizedExperiment", {
  skip_if_not_installed("SummarizedExperiment")
  set.seed(42)
  score_mat <- matrix(rnorm(15), nrow = 3, dimnames = list(c("P1", "P2", "P3"), paste0("S", 1:5)))
  col_data <- data.frame(group = c("A", "A", "B", "B", "C"), row.names = paste0("S", 1:5))
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(scores = score_mat), colData = col_data)

  se_props <- compute_pathway_proportions(se, group_var = "group")

  expect_s4_class(se_props, "SummarizedExperiment")
  expect_true("proportions" %in% SummarizedExperiment::assayNames(se_props))

  prop_mat <- SummarizedExperiment::assay(se_props, "proportions")
  expect_equal(dim(prop_mat), c(3, 5))

  # Proportions should sum to 1 per sample
  prop_sums <- colSums(prop_mat)
  expect_true(all(abs(prop_sums - 1) < 0.01))

  # Proportions should be non-negative
  expect_true(all(prop_mat >= 0))
})
