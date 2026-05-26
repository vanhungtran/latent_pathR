#' Discover Latent States via K-Means Clustering
#'
#' @description
#' Discovers latent pathway states by k-means clustering of subject-level
#' pathway score profiles. This is useful for identifying distinct biological
#' states from high-dimensional pathway data.
#'
#' @param score_wide Data frame with samples as rows and pathways as columns.
#'   Must include id columns: subject, group, time_bin.
#' @param k Integer. Number of clusters/states to discover (default: 5).
#' @param nstart Integer. Number of random starts for k-means (default: 100).
#' @param seed Integer. Random seed for reproducibility (default: 193309).
#' @param scale_data Logical. Whether to z-scale pathway profiles before clustering
#'   (default: TRUE, recommended).
#'
#' @return A \code{LatentPathwayModel} object with slots:
#' \itemize{
#'   \item \code{assignments} - Data frame with subject, group, time_bin,
#'         latent_state, latent_label
#'   \item \code{state_profiles} - Data frame with state profiles (pathway z-scores)
#'   \item \code{annotation} - Data frame with proposed labels for each state
#'   \item \code{kmeans_obj} - The raw kmeans object for further inspection
#' }
#'
#' @details
#' The function:
#' \enumerate{
#'   \item Extracts pathway matrix from score_wide
#'   \item Z-scales the pathway profiles (if scale_data=TRUE)
#'   \item Runs k-means clustering with multiple starts
#'   \item Annotates each state with top marker pathways
#' }
#'
#' @examples
#' \donttest{
#' # Create example pathway scores
#' set.seed(42)
#' pathways <- paste0("P", 1:20)
#' score_wide <- data.frame(
#'   subject = rep(paste0("S", 1:10), each = 3),
#'   group = rep(c("CTL", "LS"), each = 15),
#'   time_bin = rep(c("BL", "M3", "M6"), 10),
#'   matrix(rnorm(600), nrow = 30, dimnames = list(NULL, pathways))
#' )
#'
#' # Discover latent states
#' latent_result <- discover_latent_states(score_wide, k = 3)
#' latent_result@annotation
#' }
#'
#' @export
discover_latent_states <- function(score_wide, k = 5, nstart = 100,
                                   seed = 193309, scale_data = TRUE) {
  # Input validation
  checkmate::assert_data_frame(score_wide, min.rows = 2, min.cols = 3)
  checkmate::assert_subset(c("subject", "time_bin"), colnames(score_wide))
  checkmate::assert_int(k, lower = 2, upper = min(nrow(score_wide) - 1, 50))
  checkmate::assert_int(nstart, lower = 1)
  checkmate::assert_int(seed)
  checkmate::assert_flag(scale_data)
  # Identify pathway columns (exclude metadata)
  meta_cols <- c("subject", "group", "time_bin", "time_num", "sample", "row_id")
  pathway_cols <- setdiff(colnames(score_wide), meta_cols)

  if (length(pathway_cols) < 2) {
    stop("Need at least 2 pathway columns for clustering")
  }

  # Extract pathway matrix
  profile_mat <- as.matrix(score_wide[, pathway_cols, drop = FALSE])
  rownames(profile_mat) <- seq_len(nrow(profile_mat))

  # Scale if requested
  if (scale_data) {
    profile_scaled <- scale(profile_mat)
  } else {
    profile_scaled <- profile_mat
  }

  # Run k-means
  set.seed(seed)
  km <- kmeans(profile_scaled, centers = k, nstart = nstart, iter.max = 100)

  # Build state profiles
  state_profiles <- as.data.frame(km$centers)
  colnames(state_profiles) <- pathway_cols

  # Annotate states
  state_names <- apply(state_profiles, 1, function(x) {
    paste(names(sort(x, decreasing = TRUE))[1:2], collapse = " + ")
  })

  latent_lookup <- data.frame(
    latent_state = paste0("State_", seq_len(k)),
    label = state_names
  )

  # Create assignments data frame
  latent_assignments <- score_wide[, intersect(colnames(score_wide), meta_cols)] %>%
    dplyr::mutate(
      latent_state = paste0("State_", km$cluster),
      latent_label = latent_lookup$label[km$cluster]
    )

  # Build annotation table
  state_profiles_df <- cbind(latent_lookup, state_profiles)
  state_annotation <- annotate_states_internal(state_profiles_df, latent_lookup, pathway_cols)

  methods::new("LatentPathwayModel",
      assignments = as.data.frame(latent_assignments),
      state_profiles = state_profiles_df,
      annotation = as.data.frame(state_annotation),
      kmeans_obj = km)
}

#' Annotate Latent States with Biological Labels
#'
#' @description
#' Generates biological annotations for discovered latent states based on
#' their pathway profiles and category composition.
#'
#' @param state_profiles Data frame with pathway z-scores (states x pathways).
#' @param latent_lookup Data frame mapping state IDs to labels.
#' @param pathway_cols Character vector of pathway column names.
#' @param top_n Integer. Number of top marker pathways to use for labeling
#'   (default: 8).
#'
#' @return Data frame with columns:
#' \itemize{
#'   \item latent_state - State identifier
#'   \item proposed_label - Human-readable biological label
#'   \item top_positive_pathways - Top marker pathways
#'   \item dominant_categories - Most represented categories
#' }
#'
#' @details
#' The annotation uses:
#' \itemize{
#'   \item Top positive pathways (by z-score) to name the state
#'   \item Pathway categories to classify biological function
#'   \item Heuristic rules for interpretable labels
#' }
#'
#' @export
annotate_latent_states <- function(state_profiles, latent_lookup,
                                   pathway_cols, top_n = 8) {
  annotate_states_internal(state_profiles, latent_lookup, pathway_cols, top_n)
}

#' Internal state annotation function
#' @keywords internal
annotate_states_internal <- function(state_profiles, latent_lookup,
                                     pathway_cols, top_n = 8) {
  # Get pathway categories
  pathway_map <- get_pathway_categories(pathway_cols)

  # Convert to long format; join state IDs directly from latent_lookup
  profile_long <- state_profiles %>%
    tibble::rownames_to_column("row_num") %>%
    dplyr::mutate(
      latent_state = latent_lookup$latent_state[as.integer(.data$row_num)]
    ) %>%
    dplyr::select(-row_num, -dplyr::any_of("label")) %>%
    tidyr::pivot_longer(-latent_state, names_to = "pathway", values_to = "state_z") %>%
    dplyr::left_join(pathway_map, by = "pathway")

  # Get top markers per state
  top_markers <- profile_long %>%
    dplyr::group_by(latent_state) %>%
    dplyr::arrange(dplyr::desc(state_z), .by_group = TRUE) %>%
    dplyr::mutate(pos_rank = dplyr::row_number()) %>%
    dplyr::filter(pos_rank <= top_n) %>%
    dplyr::ungroup()

  # Build annotation per state
  state_annotation <- top_markers %>%
    dplyr::group_by(latent_state) %>%
    dplyr::summarise(
      top_positive_pathways = paste(pathway, collapse = "; "),
      dominant_categories = paste(
        names(sort(table(category), decreasing = TRUE))[seq_len(min(3, dplyr::n_distinct(category)))],
        collapse = "; "
      ),
      proposed_label = paste0(
        dplyr::case_when(
          any(category == "Barrier / Structure") &
            any(grepl("Barrier|Cornified|Differentiation|Envelope|Repair",
                      pathway, ignore.case = TRUE)) ~ "Barrier differentiation",
          any(category == "Adaptive / Cytokine") &
            any(grepl("Th2|Type2|JAK|STAT|IFN|Cytokine",
                      pathway, ignore.case = TRUE)) ~ "Cytokine immune",
          any(category == "Innate / Antimicrobial") ~ "Innate antimicrobial",
          any(grepl("Remodeling|Migration|Matrix|Fibroblast|Angiogenesis",
                    pathway, ignore.case = TRUE)) ~ "Remodeling developmental",
          any(grepl("Stress|Damage|Apoptosis|Autophagy|ER|Oxidative",
                    pathway, ignore.case = TRUE)) ~ "Stress damage",
          TRUE ~ "Mixed pathway"
        ),
        " state: ",
        paste(head(pathway, 2), collapse = " + ")
      ),
      .groups = "drop"
    )

  # Add original labels
  state_annotation$original_label <- latent_lookup$label[
    match(state_annotation$latent_state, latent_lookup$latent_state)
  ]

  state_annotation
}

#' Assign Latent States to New Samples
#'
#' @description
#' Assigns new samples to existing latent states based on their pathway
#' profiles. Uses nearest centroid classification.
#'
#' @param new_scores Data frame with samples as rows and pathways as columns.
#'   Must have same pathways as used for state discovery.
#' @param state_profiles Data frame with state centroids (from discover_latent_states).
#' @param scale Logical. Whether to z-scale new profiles before assignment
#'   (default: TRUE, should match discovery).
#'
#' @return Data frame with columns:
#' \itemize{
#'   \item row index from new_scores
#'   \item assigned_state - Nearest state
#'   \item distance - Euclidean distance to assigned state centroid
#' }
#'
#' @examples
#' \donttest{
#' # Assign new samples to discovered states
#' # new_assignments <- assign_latent_states(new_scores, latent_result$state_profiles)
#' }
#'
#' @export
assign_latent_states <- function(new_scores, state_profiles, scale = TRUE) {
  # Identify pathway columns
  meta_cols <- c("subject", "group", "time_bin", "time_num", "sample", "row_id",
                 "latent_state", "latent_label")
  pathway_cols <- setdiff(colnames(state_profiles),
                          c("latent_state", "label", "state_num"))

  # Extract matrices
  new_mat <- as.matrix(new_scores[, pathway_cols, drop = FALSE])
  centroids <- as.matrix(state_profiles[, pathway_cols, drop = FALSE])

  # Scale if needed
  if (scale) {
    new_mat <- scale(new_mat)
  }

  # Compute distances and assign
  distances <- as.matrix(stats::dist(rbind(new_mat, centroids)))[seq_len(nrow(new_mat)),
                                                                 seq_len(nrow(centroids)) + nrow(new_mat)]

  assignments <- apply(distances, 1, which.min)
  min_distances <- apply(distances, 1, min)

  data.frame(
    assigned_state = state_profiles$latent_state[assignments],
    distance = min_distances
  )
}

#' Assign Pathways to Dominant Latent State
#'
#' @description
#' Assigns each pathway to the latent state where it has the highest profile
#' loading or z-score. This is useful for annotating network nodes or
#' transport maps with state-level pathway membership.
#'
#' @param state_profiles Data frame from \code{\link{discover_latent_states}}
#'   containing \code{latent_state}, optional \code{label}, and pathway columns.
#' @param pathway_cols Optional character vector of pathway columns. If NULL,
#'   inferred by excluding metadata columns.
#'
#' @return Data frame with one row per pathway and columns:
#' \itemize{
#'   \item pathway - Pathway name
#'   \item latent_state - Assigned latent state
#'   \item latent_label - Optional state label
#'   \item state_z - Pathway value in the assigned state profile
#' }
#'
#' @export
assign_pathways_to_latent_states <- function(state_profiles, pathway_cols = NULL) {
  meta_cols <- c("latent_state", "label", "proposed_label", "original_label")
  if (is.null(pathway_cols)) {
    pathway_cols <- setdiff(colnames(state_profiles), meta_cols)
  }

  pathway_long <- state_profiles %>%
    dplyr::select(dplyr::any_of(c("latent_state", "label")), dplyr::all_of(pathway_cols)) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(pathway_cols),
      names_to = "pathway",
      values_to = "state_z"
    )

  pathway_long %>%
    dplyr::group_by(pathway) %>%
    dplyr::slice_max(order_by = state_z, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::rename(latent_label = label) %>%
    as.data.frame()
}

#' Select Optimal k for Latent State Discovery
#'
#' @description
#' Runs k-means clustering across a range of k values and computes within-cluster
#' sum of squares (elbow method) and average silhouette width to help choose k.
#' Plot the result to identify the elbow or silhouette peak.
#'
#' @param score_wide Data frame with samples as rows and pathways as columns.
#'   Same format as for \code{\link{discover_latent_states}}.
#' @param k_range Integer vector. Range of k values to evaluate (default: 2:10).
#' @param nstart Integer. Number of random starts per k (default: 50).
#' @param seed Integer. Random seed (default: 193309).
#' @param scale Logical. Z-scale pathway profiles before clustering (default: TRUE).
#'
#' @return A data frame with columns:
#' \itemize{
#'   \item k - Number of clusters
#'   \item tot_withinss - Total within-cluster sum of squares
#'   \item silhouette - Average silhouette width (NA if cluster package unavailable)
#' }
#' Use this to plot elbow curves and choose k before calling discover_latent_states.
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' pathways <- paste0("P", 1:20)
#' score_wide <- data.frame(
#'   subject = rep(paste0("S", 1:10), each = 3),
#'   group = rep(c("CTL", "LS"), each = 15),
#'   time_bin = rep(c("BL", "M3", "M6"), 10),
#'   matrix(rnorm(600), nrow = 30, dimnames = list(NULL, pathways))
#' )
#'
#' k_stats <- select_k(score_wide, k_range = 2:8)
#' # Plot elbow: plot(k_stats$k, k_stats$tot_withinss, type = "b")
#' # Plot silhouette: plot(k_stats$k, k_stats$silhouette, type = "b")
#' }
#'
#' @export
select_k <- function(score_wide, k_range = 2:10, nstart = 50,
                     seed = 193309, scale = TRUE) {
  meta_cols <- c("subject", "group", "time_bin", "time_num", "sample", "row_id")
  pathway_cols <- setdiff(colnames(score_wide), meta_cols)

  if (length(pathway_cols) < 2) {
    stop("Need at least 2 pathway columns for clustering")
  }

  profile_mat <- as.matrix(score_wide[, pathway_cols, drop = FALSE])
  if (scale) {
    profile_mat <- scale(profile_mat)
  }

  has_cluster <- requireNamespace("cluster", quietly = TRUE)

  set.seed(seed)
  results <- lapply(k_range, function(k) {
    km <- kmeans(profile_mat, centers = k, nstart = nstart, iter.max = 100)

    sil_avg <- NA_real_
    if (has_cluster && k < nrow(profile_mat)) {
      d <- stats::dist(profile_mat)
      sil <- cluster::silhouette(km$cluster, d)
      sil_avg <- mean(sil[, "sil_width"])
    }

    data.frame(k = k, tot_withinss = km$tot.withinss, silhouette = sil_avg)
  })

  do.call(rbind, results)
}
