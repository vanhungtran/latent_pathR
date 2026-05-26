#' Latent Pathway Analysis for Longitudinal Transcriptomics
#'
#' @description
#' The latentPathR package provides a comprehensive toolkit for analyzing
#' longitudinal transcriptomic data through latent pathway modeling. It implements
#' gene set variation analysis (GSVA), latent state discovery, Markov transition
#' modeling, ridge regression dynamics, sparse vector autoregression, optimal
#' transport analysis, and mixed-effects longitudinal modeling.
#'
#' @details
#' The package is organized around several core analysis families:
#'
#' \strong{Pathway Scoring}
#' \itemize{
#'   \item \code{\link{score_gene_sets}} - Core pathway scoring engine
#'   \item \code{\link{compute_pathway_proportions}} - Normalize and shift scores
#' }
#'
#' \strong{Latent State Modeling}
#' \itemize{
#'   \item \code{\link{discover_latent_states}} - K-means clustering of pathway profiles
#'   \item \code{\link{annotate_latent_states}} - Name states by top markers
#'   \item \code{\link{assign_latent_states}} - Assign states to new samples
#' }
#'
#' \strong{Markov Analysis}
#' \itemize{
#'   \item \code{\link{build_markov_transitions}} - Time-specific transition matrices
#'   \item \code{\link{estimate_group_transitions}} - Group-specific probabilities
#'   \item \code{\link{permutation_test_markov}} - LS vs NL Frobenius test
#' }
#'
#' \strong{Dynamic Models}
#' \itemize{
#'   \item \code{\link{fit_ridge_transition}} - Pathway(t) -> pathway(t+1) ridge
#'   \item \code{\link{fit_hmm_states}} - Hidden Markov latent states
#'   \item \code{\link{compute_ot_distribution_shift}} - Total variation distance
#' }
#'
#' \strong{Network Analysis}
#' \itemize{
#'   \item \code{\link{fit_sparse_var}} - Bootstrap-stable sparse VAR
#'   \item \code{\link{bootstrap_edge_stability}} - Edge stability analysis
#' }
#'
#' \strong{Visualization}
#' \itemize{
#'   \item \code{\link{plot_gsva_spaghetti}} - Longitudinal pathway trajectories
#'   \item \code{\link{plot_pathway_heatmap}} - Pathway score heatmaps
#'   \item \code{\link{plot_transition_network}} - Network visualization
#' }
#'
#' @section Built-in Gene Sets:
#' The package includes 62+ AD-relevant gene sets organized into categories:
#' adaptive immunity, barrier function, innate immunity, and signaling.
#' Access via \code{\link{get_gene_sets}}.
#'
#' @references
#' Based on analysis framework developed for GSE193309 atopic dermatitis
#' longitudinal study.
#'
#' @docType package
#' @name latentPathR
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom dplyr %>%
#' @importFrom methods new setClass setMethod show
#' @importFrom rlang .data
#' @importFrom stats coef kmeans median quantile setNames
#' @importFrom utils head modifyList tail
## usethis namespace: end
NULL

utils::globalVariables(c(
  ".", ":=", "Dim1", "Dim2", "PC1", "PC2", "abs_loading", "abs_weight",
  "UMAP1", "UMAP2", "activity", "adjusted_r2", "aic", "baseline_date",
  "category", "changed", "coefficient", "component", "cohort_group",
  "correlation", "cumulative", "degree", "degree_total", "delta",
  "edge_class", "deviance_explained", "df", "edf", "effect_direction",
  "entropy", "estimate", "feature", "flow", "flow_mass", "flow_weight", "from",
  "from_category", "from_group", "from_pathway", "from_prop", "group",
  "gene", "gene1", "gene2", "int_p", "int_slope", "interval", "label",
  "lambda_used", "latent_label", "latent_short", "latent_state", "loading",
  "loading_magnitude", "max_es", "max_prop", "mean_ref", "mean_score",
  "mean_tgt", "metric", "module", "n", "n_overlap", "n_ref", "n_tgt",
  "name", "next_x", "next_y", "node_group", "nonzero_edges", "order_time",
  "ot_cost", "p.value", "p_value", "pathway", "pct", "pct_lab", "perm_group",
  "persistence", "pos_rank", "proportion", "r2", "r2_training", "ref.df",
  "ref_slope", "row_label", "row_num", "row_total", "running_score",
  "rwr_score", "score", "score_tertile", "sd_pooled", "sign", "stability",
  "state", "state_plot", "state_z", "statistic", "std.error",
  "stratum", "subject", "subject_line_id", "subject_num", "subject1", "subject2",
  "switching", "t_stat", "target_pathway", "term", "time_bin", "time_num",
  "to", "to_category", "to_group", "to_pathway", "to_prop", "total",
  "total_flow", "total_variation", "value", "visit_date", "weight", "x", "y"
))
