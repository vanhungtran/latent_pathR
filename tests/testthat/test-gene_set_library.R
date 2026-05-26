test_that("get_gene_sets returns expected collections", {
  # Test all62 collection
  all_sets <- get_gene_sets("all62")
  expect_type(all_sets, "list")
  expect_gt(length(all_sets), 60)

  # Test category collections
  immune <- get_gene_sets("ad_immune")
  barrier <- get_gene_sets("ad_barrier")
  innate <- get_gene_sets("ad_innate")
  signaling <- get_gene_sets("ad_signaling")

  expect_gt(length(immune), 10)
  expect_gt(length(barrier), 10)
  expect_gt(length(innate), 10)
  expect_gt(length(signaling), 5)
})

test_that("gene sets contain valid gene symbols", {
  all_sets <- get_gene_sets("all62")

  for (set_name in names(all_sets)) {
    genes <- all_sets[[set_name]]
    expect_type(genes, "character")
    expect_gt(length(genes), 0)
    # All genes should be uppercase
    expect_true(all(genes == toupper(genes)))
  }
})

test_that("get_pathway_categories returns valid categories", {
  all_sets <- get_gene_sets("all62")
  cat_map <- get_pathway_categories(names(all_sets))

  expect_equal(nrow(cat_map), length(all_sets))
  expect_true(all(cat_map$category %in% c(
    "Adaptive / Cytokine",
    "Barrier / Structure",
    "Innate / Antimicrobial",
    "Signaling / Stress",
    "Other"
  )))
})

test_that("AD core signatures are present", {
  all_sets <- get_gene_sets("all62")

  expect_true("AD_Core" %in% names(all_sets))
  expect_true("AD_Inflammatory_Core" %in% names(all_sets))
  expect_true("AD_Barrier_Core" %in% names(all_sets))
})
