#' Build Markov Transition Matrices
#'
#' @description
#' Constructs time-specific Markov transition matrices from longitudinal
#' pathway state data. Computes transition probabilities between dominant
#' pathway states over consecutive time intervals.
#'
#' @param dominant_states Data frame with columns: subject, group, time_bin,
#'   dominant_pathway (or dominant_state).
#' @param time_levels Character vector of ordered time levels
#'   (e.g., c("BL", "Month 3", "Month 6")).
#' @param group_levels Character vector of ordered group levels
#'   (e.g., c("CTL", "NL", "LS")).
#' @param state_levels Character vector of all possible state/pathway levels.
#'   If NULL, derived from data (default: NULL).
#'
#' @return A list with components:
#' \itemize{
#'   \item transition_df - All subject-level transitions
#'   \item count_full - Transition counts and probabilities by group and interval
#'   \item overall_full - Overall transition probabilities by group
#'   \item summary_by_group_interval - Persistence/switching summary
#'   \item summary_by_group - Overall persistence/switching by group
#' }
#'
#' @details
#' The function:
#' \enumerate{
#'   \item Identifies dominant state at each timepoint per subject
#'   \item Constructs wide format with states at consecutive times
#'   \item Computes transition probabilities for each interval and group
#'   \item Summarizes persistence (same state) vs switching rates
#' }
#'
#' @examples
#' \donttest{
#' # Example dominant states data
#' dominant_states <- data.frame(
#'   subject = rep(paste0("S", 1:5), each = 3),
#'   group = rep(c("CTL", "LS"), each = 15),
#'   time_bin = rep(c("BL", "M3", "M6"), 5),
#'   dominant_pathway = sample(c("P1", "P2", "P3"), 15, replace = TRUE)
#' )
#'
#' markov_result <- build_markov_transitions(
#'   dominant_states,
#'   time_levels = c("BL", "M3", "M6"),
#'   group_levels = c("CTL", "LS")
#' )
#'
#' markov_result$summary_by_group
#' }
#'
#' @export
build_markov_transitions <- function(dominant_states, time_levels, group_levels,
                                    state_levels = NULL) {
  # Input validation
  checkmate::assert_data_frame(dominant_states, min.rows = 1)
  checkmate::assert_subset(c("subject", "time_bin"), colnames(dominant_states))
  checkmate::assert_character(time_levels, min.len = 2, unique = TRUE)
  checkmate::assert_character(group_levels, min.len = 1, unique = TRUE)
  if (!is.null(state_levels)) checkmate::assert_character(state_levels, unique = TRUE)

  # Determine state levels
  state_col <- ifelse("dominant_pathway" %in% colnames(dominant_states),
                      "dominant_pathway", "dominant_state")

  if (is.null(state_levels)) {
    state_levels <- sort(unique(dominant_states[[state_col]]))
  }

  # Build interval levels
  interval_levels <- paste(head(time_levels, -1), tail(time_levels, -1), sep = " -> ")

  # Average duplicates within subject/group/time
  subject_state <- dominant_states %>%
    dplyr::group_by(subject, group, time_bin, .data[[state_col]]) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(subject, group, time_bin) %>%
    dplyr::slice_max(order_by = n, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()

  # Get dominant state per subject/time
  dominant <- subject_state %>%
    dplyr::transmute(
      subject = subject,
      group = factor(group, levels = group_levels),
      time_bin = factor(time_bin, levels = time_levels),
      state = factor(.data[[state_col]], levels = state_levels)
    )

  # Convert to wide format
  wide_state <- dominant %>%
    tidyr::pivot_wider(
      id_cols = c(subject, group),
      names_from = time_bin,
      values_from = state,
      values_fn = dplyr::first
    )

  # Helper to make interval transitions
  make_interval_transitions <- function(dat, from_tp, to_tp) {
    dat %>%
      dplyr::filter(!is.na(.data[[from_tp]]), !is.na(.data[[to_tp]])) %>%
      dplyr::transmute(
        subject = subject,
        group = group,
        interval = paste(from_tp, to_tp, sep = " -> "),
        from = .data[[from_tp]],
        to = .data[[to_tp]],
        changed = from != to
      )
  }

  # Build all transitions
  transition_df <- dplyr::bind_rows(lapply(seq_len(length(time_levels) - 1), function(i) {
    make_interval_transitions(wide_state, time_levels[i], time_levels[i + 1])
  })) %>%
    dplyr::mutate(
      interval = factor(interval, levels = interval_levels),
      group = factor(group, levels = group_levels),
      from = factor(from, levels = state_levels),
      to = factor(to, levels = state_levels)
    )

  # Count transitions by group and interval
  count_full <- transition_df %>%
    dplyr::count(group, interval, from, to, name = "n", .drop = FALSE) %>%
    dplyr::group_by(group, interval, from) %>%
    dplyr::mutate(
      row_total = sum(n),
      probability = ifelse(row_total > 0, n / row_total, NA_real_)
    ) %>%
    dplyr::ungroup()

  # Overall transitions by group
  overall_full <- transition_df %>%
    dplyr::count(group, from, to, name = "n", .drop = FALSE) %>%
    dplyr::group_by(group, from) %>%
    dplyr::mutate(
      row_total = sum(n),
      probability = ifelse(row_total > 0, n / row_total, NA_real_)
    ) %>%
    dplyr::ungroup()

  # Summaries
  summary_by_group_interval <- transition_df %>%
    dplyr::group_by(group, interval) %>%
    dplyr::summarise(
      n_transitions = dplyr::n(),
      n_subjects = dplyr::n_distinct(subject),
      persistence = mean(!changed),
      switching = mean(changed),
      .groups = "drop"
    )

  summary_by_group <- transition_df %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_transitions = dplyr::n(),
      n_subjects = dplyr::n_distinct(subject),
      persistence = mean(!changed),
      switching = mean(changed),
      .groups = "drop"
    )

  list(
    transition_df = as.data.frame(transition_df),
    count_full = as.data.frame(count_full),
    overall_full = as.data.frame(overall_full),
    summary_by_group_interval = as.data.frame(summary_by_group_interval),
    summary_by_group = as.data.frame(summary_by_group),
    state_levels = state_levels,
    time_levels = time_levels,
    group_levels = group_levels
  )
}

#' Estimate Group-Specific Transition Probabilities
#'
#' @description
#' Estimates transition probability matrices for specific groups or conditions,
#' useful for comparing dynamics between experimental conditions.
#'
#' @param transition_df Data frame from build_markov_transitions with columns:
#'   subject, group, interval, from, to, changed.
#' @param groups Character vector of groups to estimate (default: unique groups).
#' @param state_levels Character vector of state levels.
#'
#' @return Named list of transition matrices (one per group).
#'
#' @export
estimate_group_transitions <- function(transition_df, groups = NULL,
                                       state_levels = NULL) {
  if (is.null(groups)) {
    groups <- unique(as.character(transition_df$group))
  }

  if (is.null(state_levels)) {
    state_levels <- extract_transition_state_levels(transition_df)
  }

  mats <- lapply(groups, function(g) {
    x <- transition_df %>%
      dplyr::filter(group == g) %>%
      dplyr::mutate(
        from = factor(as.character(.data$from), levels = state_levels),
        to   = factor(as.character(.data$to),   levels = state_levels)
      ) %>%
      dplyr::count(from, to, name = "n", .drop = FALSE) %>%
      dplyr::group_by(from) %>%
      dplyr::mutate(row_total = sum(n), p = ifelse(row_total > 0, n / row_total, 0)) %>%
      dplyr::ungroup()

    mat <- matrix(x$p, nrow = length(state_levels), byrow = TRUE,
                  dimnames = list(state_levels, state_levels))
    mat
  })

  names(mats) <- groups
  mats
}

#' Permutation Test for Markov Matrix Differences
#'
#' @description
#' Tests whether two groups have significantly different transition probability
#' matrices using permutation testing with Frobenius norm as distance metric.
#'
#' @param transition_df Data frame with subject-level transitions.
#' @param group_a Character. Name of first group.
#' @param group_b Character. Name of second group.
#' @param n_perm Integer. Number of permutations (default: 1000).
#' @param seed Integer. Random seed (default: 193309).
#'
#' @return Data frame with:
#' \itemize{
#'   \item comparison - Group comparison label
#'   \item statistic - Test statistic name
#'   \item observed_distance - Observed Frobenius distance
#'   \item permutations - Number of permutations
#'   \item p_value - Permutation p-value
#' }
#'
#' @details
#' The Frobenius distance between matrices A and B is:
#' sqrt(sum((A - B)^2))
#'
#' P-value is computed as (number of permutations with distance >= observed + 1)
#' divided by (n_perm + 1).
#'
#' @examples
#' \donttest{
#' # Test if LS and NL have different transition structures
#' # perm_result <- permutation_test_markov(transitions, "LS", "NL", n_perm = 1000)
#' }
#'
#' @export
permutation_test_markov <- function(transition_df, group_a, group_b,
                                     n_perm = 1000, seed = 193309) {
  # Get state levels
  state_levels <- extract_transition_state_levels(transition_df)

  # Filter to relevant groups
  ab_dat <- transition_df %>%
    dplyr::filter(group %in% c(group_a, group_b))

  # Transition distance function
  transition_distance <- function(dat) {
    mat_for <- function(g) {
      x <- dat %>%
        dplyr::filter(group == g) %>%
        dplyr::mutate(
          from = factor(as.character(.data$from), levels = state_levels),
          to = factor(as.character(.data$to), levels = state_levels)
        ) %>%
        dplyr::count(from, to, name = "n", .drop = FALSE) %>%
        dplyr::group_by(from) %>%
        dplyr::mutate(p = ifelse(sum(n) > 0, n / sum(n), 0)) %>%
        dplyr::ungroup()

      matrix(x$p, nrow = length(state_levels), byrow = TRUE,
             dimnames = list(state_levels, state_levels))
    }

    sqrt(sum((mat_for(group_a) - mat_for(group_b))^2, na.rm = TRUE))
  }

  # Observed distance
  set.seed(seed)
  observed_distance <- transition_distance(ab_dat)

  # Permutation distribution
  perm_dist <- replicate(n_perm, {
    permuted <- ab_dat %>%
      dplyr::mutate(group = sample(group))
    transition_distance(permuted)
  })

  # P-value
  perm_p <- (sum(perm_dist >= observed_distance) + 1) / (n_perm + 1)

  data.frame(
    comparison = paste(group_a, "vs", group_b, sep = "_"),
    statistic = "Frobenius distance between overall transition probability matrices",
    observed_distance = observed_distance,
    permutations = n_perm,
    p_value = perm_p
  )
}

extract_transition_state_levels <- function(transition_df) {
  from_levels <- if (is.factor(transition_df$from)) {
    levels(transition_df$from)
  } else {
    as.character(transition_df$from)
  }

  to_levels <- if (is.factor(transition_df$to)) {
    levels(transition_df$to)
  } else {
    as.character(transition_df$to)
  }

  sort(unique(stats::na.omit(c(from_levels, to_levels))))
}
