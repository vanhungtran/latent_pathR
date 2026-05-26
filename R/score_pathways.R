#' Score Gene Sets Using GSVA or Z-Score Fallback
#'
#' @description
#' Computes pathway scores from a gene expression matrix or SummarizedExperiment using GSVA when available,
#' falling back to simple z-score aggregation when GSVA is not installed.
#' This is the core pathway scoring engine for latentPathR.
#'
#' @param expr Matrix, data.frame, or SummarizedExperiment of gene expression values.
#'   For matrices/data.frames, rows are genes and columns are samples.
#'   For RNA-seq count data, will be converted to log-CPM.
#' @param gene_sets Named list of gene sets, where each element is a character
#'   vector of gene symbols.
#' @param is_counts Logical indicating if expr contains RNA-seq counts (default: TRUE).
#'   If TRUE, converts to log-CPM using edgeR.
#' @param min_genes Minimum number of genes required per gene set (default: 2).
#' @param kcdf Character string for GSVA kernel. One of "Gaussian" or "Poisson".
#'   Ignored if GSVA not available (default: "Gaussian").
#' @param verbose Logical indicating whether to print progress messages
#'   (default: TRUE).
#'
#' @return If `expr` is a SummarizedExperiment, returns a new SummarizedExperiment
#'   where the assay contains pathway scores and colData is preserved.
#'   Otherwise, returns a data frame with columns:
#' \itemize{
#'   \item sample - Sample identifier
#'   \item pathway - Pathway name
#'   \item score - Pathway enrichment score
#' }
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Filters gene sets to those with at least min_genes present in expr
#'   \item If is_counts=TRUE, converts to log-CPM using edgeR::cpm with log=TRUE
#'   \item Attempts GSVA if available, otherwise uses simple z-score method
#'   \item Returns either a SummarizedExperiment or tidy data frame
#' }
#'
#' @examples
#' \donttest{
#' # Create example expression matrix
#' set.seed(42)
#' expr <- matrix(rnorm(1000 * 10), nrow = 1000,
#'                dimnames = list(paste0("GENE", 1:1000), paste0("S", 1:10)))
#'
#' # Define gene sets
#' gene_sets <- list(
#'   Set1 = paste0("GENE", 1:20),
#'   Set2 = paste0("GENE", 21:40)
#' )
#'
#' # Score pathways
#' scores <- score_gene_sets(expr, gene_sets, is_counts = FALSE)
#' head(scores)
#' }
#'
#' @export
score_gene_sets <- function(expr, gene_sets, is_counts = TRUE, min_genes = 2,
                            kcdf = "Gaussian", verbose = TRUE) {
  is_se <- inherits(expr, "SummarizedExperiment")

  # Input validation and extraction
  if (is_se) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("SummarizedExperiment package is required when providing a SummarizedExperiment object.")
    }
    expr_mat <- SummarizedExperiment::assay(expr)
    cdata <- SummarizedExperiment::colData(expr)
  } else {
    checkmate::assert(
      checkmate::check_matrix(expr, min.rows = 2, min.cols = 2),
      checkmate::check_data_frame(expr, min.rows = 2, min.cols = 2),
      .var.name = "expr"
    )
    if (is.data.frame(expr)) {
      expr_mat <- as.matrix(expr)
    } else {
      expr_mat <- expr
    }
  }

  checkmate::assert_list(gene_sets, types = "character", min.len = 1,
                         names = "named", .var.name = "gene_sets")
  checkmate::assert_flag(is_counts)
  checkmate::assert_int(min_genes, lower = 1)
  checkmate::assert_flag(verbose)

  # Ensure gene symbols are uppercase
  rownames(expr_mat) <- toupper(rownames(expr_mat))

  # Filter gene sets to those with sufficient genes present
  gene_sets <- lapply(gene_sets, function(gs) intersect(toupper(gs), rownames(expr_mat)))
  gene_sets <- gene_sets[vapply(gene_sets, length, integer(1)) >= min_genes]

  if (length(gene_sets) == 0) {
    stop("No gene sets with >= ", min_genes, " genes found in expression matrix.")
  }

  if (verbose) {
    message(sprintf("Gene sets with >= %d matches: %d", min_genes, length(gene_sets)))
    for (nm in names(gene_sets)) {
      message(sprintf("  %-30s %d genes", nm, length(gene_sets[[nm]])))
    }
  }

  # Convert counts to log-CPM if needed
  if (is_counts) {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
      stop("edgeR package required for count normalization. Install with: BiocManager::install('edgeR')")
    }
    expr_mat <- edgeR::cpm(expr_mat, log = TRUE, prior.count = 2)
  }

  # Check for GSVA availability
  has_gsva <- requireNamespace("GSVA", quietly = TRUE)

  if (has_gsva) {
    if (verbose) message("Using GSVA for pathway scoring...")

    # Create gene set list in GSVA format
    gs_list <- lapply(names(gene_sets), function(nm) gene_sets[[nm]])
    names(gs_list) <- names(gene_sets)

    # Run GSVA
    gsva_params <- GSVA::gsvaParam(
      exprData = expr_mat,
      geneSets = gs_list,
      kcdf = kcdf,
      minSize = min_genes,
      maxSize = nrow(expr_mat)
    )

    scores_mat <- GSVA::gsva(gsva_params, verbose = verbose)

  } else {
    if (verbose) message("GSVA not available, using z-score fallback...")

    scores_list <- lapply(names(gene_sets), function(set_name) {
      genes <- gene_sets[[set_name]]
      gene_means <- rowMeans(expr_mat[genes, , drop = FALSE], na.rm = TRUE)
      gene_sds <- apply(expr_mat[genes, , drop = FALSE], 1, stats::sd, na.rm = TRUE)
      gene_sds[gene_sds == 0 | is.na(gene_sds)] <- 1

      z_scores <- sweep(expr_mat[genes, , drop = FALSE], 1, gene_means, "-")
      z_scores <- sweep(z_scores, 1, gene_sds, "/")

      colMeans(z_scores, na.rm = TRUE)
    })

    names(scores_list) <- names(gene_sets)
    scores_mat <- do.call(rbind, scores_list)
  }

  if (is_se) {
    out <- SummarizedExperiment::SummarizedExperiment(
      assays = list(scores = scores_mat),
      colData = cdata
    )
    return(out)
  } else {
    scores_df <- as.data.frame(scores_mat) %>%
      tibble::rownames_to_column("pathway") %>%
      tidyr::pivot_longer(-pathway, names_to = "sample", values_to = "score") %>%
      dplyr::select(sample, pathway, score)
    return(scores_df)
  }
}

#' Compute Pathway Proportions from Scores
#'
#' @description
#' Converts pathway scores to relative proportions within each sample.
#' Applies shift and softmax-like normalization to ensure positive proportions
#' that sum to 1 within each sample.
#'
#' @param scores_df Data frame from score_gene_sets with columns:
#'   sample, pathway, score. Alternatively, a SummarizedExperiment object
#'   containing a "scores" assay.
#' @param shift_quantile Quantile to use for shifting scores to positive values.
#'   Default 0.025 means shift by the 2.5th percentile (most negative).
#' @param group_var Optional character. If provided, proportions are computed
#'   within each group instead of globally (default: NULL).
#' @param preserve_cols Character vector of additional columns to preserve in
#'   output (e.g., c("subject", "group", "time_bin")). Columns must be
#'   constant per sample; the first non-NA value is kept (default: NULL).
#'   Ignored if `scores_df` is a SummarizedExperiment.
#'
#' @return If `scores_df` is a SummarizedExperiment, returns a SummarizedExperiment
#'   with a new "proportions" assay. Otherwise, returns a data frame with columns:
#' \itemize{
#'   \item sample - Sample identifier
#'   \item pathway - Pathway name
#'   \item score - Original pathway score
#'   \item proportion - Relative proportion (0-1, sums to 1 per sample)
#'   \item (plus any columns named in \code{preserve_cols})
#' }
#'
#' @details
#' The normalization process:
#' \enumerate{
#'   \item Shifts scores so minimum (at shift_quantile) is at epsilon
#'   \item Applies exponential transformation for softmax-like behavior
#'   \item Normalizes to sum to 1 within each sample
#' }
#'
#' @examples
#' \donttest{
#' # Using scores from score_gene_sets
#' set.seed(42)
#' scores_df <- data.frame(
#'   sample = rep(paste0("S", 1:5), each = 3),
#'   pathway = rep(c("P1", "P2", "P3"), 5),
#'   score = rnorm(15)
#' )
#'
#' props <- compute_pathway_proportions(scores_df)
#' head(props)
#'
#' # Verify proportions sum to 1
#' tapply(props$proportion, props$sample, sum)
#' }
#'
#' @export
compute_pathway_proportions <- function(scores_df, shift_quantile = 0.025,
                                        group_var = NULL,
                                        preserve_cols = NULL) {
  is_se <- inherits(scores_df, "SummarizedExperiment")
  orig_se <- NULL

  if (is_se) {
    if (!"scores" %in% SummarizedExperiment::assayNames(scores_df)) {
      stop("SummarizedExperiment must contain an assay named 'scores'.")
    }
    score_mat <- SummarizedExperiment::assay(scores_df, "scores")
    cdata <- SummarizedExperiment::colData(scores_df)
    orig_se <- scores_df

    # Convert SE to long DF for processing
    scores_df <- as.data.frame(score_mat) %>%
      tibble::rownames_to_column("pathway") %>%
      tidyr::pivot_longer(-pathway, names_to = "sample", values_to = "score")

    # Add cdata to df for potential grouping
    if (ncol(cdata) > 0) {
      cdata_df <- as.data.frame(cdata) %>% tibble::rownames_to_column("sample")
      scores_df <- scores_df %>% dplyr::left_join(cdata_df, by = "sample")
    }
    preserve_cols <- NULL # SE retains its colData automatically
  }

  if (!all(c("sample", "pathway", "score") %in% colnames(scores_df))) {
    stop("scores_df must contain columns: sample, pathway, score")
  }

  # Identify extra columns to preserve (constant per sample)
  if (is.null(preserve_cols) && !is_se) {
    preserve_cols <- intersect(
      c("subject", "group", "time_bin", "time_num"),
      colnames(scores_df)
    )
  } else if (!is_se) {
    preserve_cols <- intersect(preserve_cols, colnames(scores_df))
  } else {
    preserve_cols <- character(0)
  }

  # Build a per-sample lookup for preserved columns
  sample_lookup <- NULL
  if (length(preserve_cols) > 0) {
    sample_lookup <- scores_df %>%
      dplyr::select(sample, dplyr::all_of(preserve_cols)) %>%
      dplyr::distinct() %>%
      dplyr::group_by(sample) %>%
      dplyr::summarise(
        dplyr::across(dplyr::all_of(preserve_cols), ~ dplyr::first(stats::na.omit(.x))),
        .groups = "drop"
      )
  }

  # Compute shift value based on quantile
  shift_val <- quantile(scores_df$score, shift_quantile, na.rm = TRUE)
  epsilon <- 0.001

  # Helper: softmax-like transform then renormalize per sample
  softmax_per_sample <- function(df) {
    df %>%
      dplyr::mutate(
        shifted = .data$score - shift_val + epsilon,
        exp_shifted = exp(.data$shifted - mean(.data$shifted, na.rm = TRUE))
      ) %>%
      dplyr::group_by(sample) %>%
      dplyr::mutate(proportion = .data$exp_shifted / sum(.data$exp_shifted, na.rm = TRUE)) %>%
      dplyr::ungroup()
  }

  # Group-wise or global proportion computation (always sums to 1 per sample)
  if (!is.null(group_var) && group_var %in% colnames(scores_df)) {
    scores_df <- scores_df %>%
      dplyr::group_by(.data[[group_var]]) %>%
      dplyr::group_modify(~ softmax_per_sample(.x)) %>%
      dplyr::ungroup()
  } else {
    scores_df <- softmax_per_sample(scores_df)
  }

  # Build clean output
  out <- scores_df %>%
    dplyr::select(sample, pathway, score, proportion) %>%
    dplyr::mutate(proportion = pmax(0, pmin(1, proportion)))

  # Join back preserved columns
  if (!is.null(sample_lookup)) {
    out <- out %>%
      dplyr::left_join(sample_lookup, by = "sample")
  }

  if (is_se) {
    # Convert out$proportion back to matrix
    prop_mat <- out %>%
      dplyr::select(sample, pathway, proportion) %>%
      tidyr::pivot_wider(names_from = sample, values_from = proportion) %>%
      tibble::column_to_rownames("pathway") %>%
      as.matrix()

    # Re-order to match original SE
    prop_mat <- prop_mat[rownames(orig_se), colnames(orig_se), drop = FALSE]
    SummarizedExperiment::assay(orig_se, "proportions") <- prop_mat
    return(orig_se)
  }

  as.data.frame(out)
}
