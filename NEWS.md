# latentPathR NEWS

## latentPathR 0.2.0 (development)

### Bug fixes

- `project_pca()`: now applies the training centering and scaling (stored in
  `pca$center` / `pca$scale`) before multiplying by the rotation matrix.
  Previously, raw data was projected directly, producing incorrect coordinates
  when `scale. = TRUE` or `center = TRUE`.

- `compute_pathway_proportions()`: the `group_var` branch now performs a
  per-sample renormalization after the softmax step, so proportions always sum
  to 1 within each sample regardless of whether `group_var` is supplied.

- `fit_hmm_states()`: subjects missing data at early timepoints are no longer
  excluded from later-interval transitions. Each interval now filters
  independently on its two constituent timepoints.

- `annotate_states_internal()`: state ID assignment no longer relies on a
  fragile `gsub(".*_", "", ...)` regex; state IDs are now looked up directly
  from the `latent_lookup` table by row index.

### New features

- `fit_pathway_gam()`: new nonlinear longitudinal model for pathway scores.
  Fits group-specific smooth time trajectories with optional subject random
  effects via **mgcv**, returning parametric terms, smooth terms, per-pathway
  metrics, and fitted models.

- `fit_functional_pca()`: new subject-level functional PCA for multivariate
  pathway-by-time profiles. Useful for discovering coordinated AD pathway
  dynamics and trajectory endotypes across transcriptomic timepoints.

- `fit_lagged_panel_model()`: new interpretable autoregressive panel model for
  pathway(t+1) effects from pathway(t), group, interval, and optional cross-lags.
  Complements sparse VAR with pathway-specific coefficient tables.

- `select_k()`: new exported function for choosing the number of latent states.
  Runs k-means over a range of k values and returns total within-cluster SS
  (elbow method) and, when the **cluster** package is available, average
  silhouette width.

- `fit_ridge_transition()`: new `cv_lambda` argument. When `TRUE`, lambda is
  selected by cross-validated glmnet (pure ridge, alpha = 0) and the median
  over response pathways is used. Falls back to the fixed lambda with a warning
  if **glmnet** is unavailable.

- `fit_ridge_transition()`: now wraps `solve()` in `tryCatch()` and falls back
  to `MASS::ginv()` for near-singular matrices, with an informative warning.

- `align_trajectories()`: implements real Procrustes alignment via
  `vegan::procrustes()` when **vegan** is installed. Falls back to
  mean-centering with a warning when vegan is absent. Added `scale` argument
  for isotropic scaling.

- `compute_longitudinal_ot()`: new `warn_nonconvergence` argument (default
  `TRUE`). Emits a warning for each group-interval pair where the Sinkhorn
  algorithm did not converge.

### Performance

- `bootstrap_edge_stability()`: inner per-edge loop replaced by a single
  matrix addition `edge_counts + (abs(fit$coefficients) > 0)`, giving
  an order-of-magnitude speedup for large pathway sets.

- `build_biology_cost_matrix()`: O(n²) nested loop replaced by a vectorized
  `outer()` call.

### Renamed / deprecated

- `compute_ot_distribution_shift()` is deprecated. It computed total variation
  distance (not optimal transport) and was renamed to
  `compute_tv_distribution_shift()`. The old name still works but emits a
  deprecation message. For true Sinkhorn OT use `compute_longitudinal_ot()`.

### Documentation / infrastructure

- `DESCRIPTION`: fixed placeholder URL (`yourusername`) to match the real
  repository URL. Added **cluster** and **vegan** to `Suggests`.
