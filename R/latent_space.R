#' Compute Latent Trajectory via PCA
#'
#' @description
#' Computes PCA on pathway profiles and derives subject trajectories and
#' group-time centroids for visualization.
#'
#' @param score_wide Data frame with samples as rows and pathways as columns.
#'   Must include subject, group, time_bin columns.
#' @param n_components Integer. Number of PCs to retain (default: 10).
#' @param scale. Logical. Scale variables before PCA (default: TRUE).
#' @param center Logical. Center variables before PCA (default: TRUE).
#'
#' @return A list with components:
#' \itemize{
#'   \item pca - Full prcomp result
#'   \item scores - Data frame with PC scores merged with metadata
#'   \item centroids - Group-time centroids in PC space
#'   \item loadings - Pathway loadings on PCs
#'   \item var_explained - Proportion variance explained per PC
#' }
#'
#' @examples
#' \donttest{
#' # Create example data
#' set.seed(42)
#' pathways <- paste0("P", 1:20)
#' score_wide <- data.frame(
#'   subject = rep(paste0("S", 1:10), each = 3),
#'   group = rep(c("CTL", "LS"), each = 15),
#'   time_bin = rep(c("BL", "M3", "M6"), 10),
#'   matrix(rnorm(600), nrow = 30, dimnames = list(NULL, pathways))
#' )
#'
#' pca_result <- compute_latent_trajectory(score_wide, n_components = 5)
#' head(pca_result$scores)
#' }
#'
#' @export
compute_latent_trajectory <- function(score_wide, n_components = 10,
                                     scale. = TRUE, center = TRUE) {
  # Identify pathway columns
  meta_cols <- c("subject", "group", "time_bin", "time_num", "sample", "row_id")
  pathway_cols <- setdiff(colnames(score_wide), meta_cols)

  # Extract matrix
  mat <- as.matrix(score_wide[, pathway_cols, drop = FALSE])

  # Remove rows with all NA
  valid_rows <- rowSums(is.na(mat)) < ncol(mat)
  mat <- mat[valid_rows, , drop = FALSE]
  score_valid <- score_wide[valid_rows, , drop = FALSE]

  # Run PCA
  pca <- stats::prcomp(mat, scale. = scale., center = center, rank. = n_components)

  # Build scores data frame
  scores_df <- as.data.frame(pca$x[, seq_len(n_components)])
  colnames(scores_df) <- paste0("PC", seq_len(n_components))

  # Merge with metadata
  meta_df <- score_valid[, intersect(colnames(score_valid), meta_cols), drop = FALSE]
  scores_full <- cbind(scores_df, meta_df)

  # Compute centroids
  centroids <- scores_full %>%
    dplyr::group_by(group, time_bin) %>%
    dplyr::summarise(
      dplyr::across(dplyr::starts_with("PC"), \(x) mean(x, na.rm = TRUE)),
      n = dplyr::n(),
      .groups = "drop"
    )

  # Loadings
  loadings <- as.data.frame(pca$rotation)

  # Variance explained
  var_explained <- pca$sdev^2 / sum(pca$sdev^2)

  list(
    pca = pca,
    scores = as.data.frame(scores_full),
    centroids = as.data.frame(centroids),
    loadings = loadings,
    var_explained = var_explained,
    n_components = n_components,
    pathway_cols = pathway_cols
  )
}

#' Project New Samples into PCA Space
#'
#' @description
#' Projects new pathway profiles into existing PCA coordinates.
#' Applies the same centering and scaling used during training before projection.
#'
#' @param new_scores Data frame with new samples (pathways as columns).
#' @param pca_result List from compute_latent_trajectory containing pca object.
#'
#' @return Data frame with PC projections.
#'
#' @export
project_pca <- function(new_scores, pca_result) {
  pathway_cols <- pca_result$pathway_cols
  mat <- as.matrix(new_scores[, pathway_cols, drop = FALSE])

  # Apply the same centering and scaling used during training
  pca_obj <- pca_result$pca
  if (!is.null(pca_obj$center)) {
    mat <- sweep(mat, 2, pca_obj$center, "-")
  }
  if (!is.null(pca_obj$scale) && !identical(pca_obj$scale, FALSE)) {
    mat <- sweep(mat, 2, pca_obj$scale, "/")
  }

  projected <- mat %*% pca_obj$rotation

  as.data.frame(projected)
}

#' Compute Trajectory Distances
#'
#' @description
#' Computes trajectory similarity metrics between subjects or groups.
#'
#' @param scores Data frame with PC scores and metadata.
#' @param id_col Character. Column identifying subjects (default: "subject").
#' @param time_col Character. Column identifying timepoints (default: "time_bin").
#'
#' @return Data frame with pairwise trajectory distances.
#'
#' @export
compute_trajectory_distances <- function(scores, id_col = "subject",
                                        time_col = "time_bin") {
  pc_cols <- grep("^PC[0-9]+$", colnames(scores), value = TRUE)

  # Get trajectories (average over multiple samples per subject-time)
  trajectories <- scores %>%
    dplyr::group_by(.data[[id_col]], .data[[time_col]]) %>%
    dplyr::summarise(
      dplyr::across(dplyr::all_of(pc_cols), mean, na.rm = TRUE),
      .groups = "drop"
    )

  # Convert to wide per subject
  traj_wide <- trajectories %>%
    tidyr::pivot_wider(
      id_cols = id_col,
      names_from = time_col,
      values_from = dplyr::all_of(pc_cols),
      names_sep = "_"
    )

  # Compute distances
  mat <- as.matrix(traj_wide[, -1])
  rownames(mat) <- traj_wide[[id_col]]

  # Remove rows with NA
  valid <- rowSums(is.na(mat)) == 0
  mat <- mat[valid, , drop = FALSE]

  if (nrow(mat) < 2) {
    warning("Insufficient complete trajectories for distance calculation")
    return(NULL)
  }

  dist_mat <- as.matrix(stats::dist(mat))

  # Convert to tidy
  dist_df <- as.data.frame(dist_mat) %>%
    tibble::rownames_to_column("subject1") %>%
    tidyr::pivot_longer(-subject1, names_to = "subject2", values_to = "distance") %>%
    dplyr::filter(subject1 < subject2)

  as.data.frame(dist_df)
}

#' Align Trajectories to Reference via Procrustes
#'
#' @description
#' Aligns subject trajectories to a reference group using Procrustes analysis
#' (rotation, reflection, and isotropic scaling). Requires the vegan package.
#' Falls back to mean-centering when vegan is unavailable.
#'
#' @param scores Data frame with PC scores and metadata.
#' @param reference Character. Reference group to align to.
#' @param align_by Character. Column identifying groups (default: "group").
#' @param id_col Character. Subject identifier column (default: "subject").
#' @param time_col Character. Timepoint column (default: "time_bin").
#' @param scale Logical. Allow isotropic scaling in Procrustes (default: FALSE).
#'
#' @return Data frame with Procrustes-aligned PC scores.
#'
#' @export
align_trajectories <- function(scores, reference, align_by = "group",
                               id_col = "subject", time_col = "time_bin",
                               scale = FALSE) {
  pc_cols <- grep("^PC[0-9]+$", colnames(scores), value = TRUE)

  if (!requireNamespace("vegan", quietly = TRUE)) {
    warning("vegan not available; falling back to mean-centering. ",
            "Install vegan for proper Procrustes alignment.")
    ref_means <- scores %>%
      dplyr::filter(.data[[align_by]] == reference) %>%
      dplyr::summarise(dplyr::across(dplyr::all_of(pc_cols),
                                     \(x) mean(x, na.rm = TRUE)))
    aligned <- scores
    for (pc in pc_cols) {
      aligned[[pc]] <- aligned[[pc]] - ref_means[[pc]]
    }
    return(aligned)
  }

  # Build group centroid matrices (timepoints as observations, PCs as variables)
  make_centroid_mat <- function(grp) {
    scores %>%
      dplyr::filter(.data[[align_by]] == grp) %>%
      dplyr::group_by(.data[[time_col]]) %>%
      dplyr::summarise(dplyr::across(dplyr::all_of(pc_cols),
                                     \(x) mean(x, na.rm = TRUE)),
                       .groups = "drop") %>%
      dplyr::arrange(.data[[time_col]]) %>%
      dplyr::select(dplyr::all_of(pc_cols)) %>%
      as.matrix()
  }

  ref_mat <- make_centroid_mat(reference)

  # Align each non-reference group via Procrustes then apply to all samples
  aligned <- scores
  groups <- setdiff(unique(scores[[align_by]]), reference)

  for (grp in groups) {
    grp_mat <- make_centroid_mat(grp)

    # Procrustes: find rotation mapping grp_mat -> ref_mat
    proc <- vegan::procrustes(ref_mat, grp_mat, scale = scale)
    R <- proc$rotation
    trans <- proc$translation
    scl <- if (scale) proc$scale else 1

    # Apply transformation to all samples in this group
    grp_rows <- scores[[align_by]] == grp
    raw <- as.matrix(scores[grp_rows, pc_cols, drop = FALSE])
    transformed <- scl * (raw %*% R) + matrix(trans, nrow = sum(grp_rows),
                                               ncol = length(pc_cols),
                                               byrow = TRUE)
    aligned[grp_rows, pc_cols] <- transformed
  }

  aligned
}
