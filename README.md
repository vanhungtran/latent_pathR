# latentPathR

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

**Latent Pathway Analysis for Longitudinal Transcriptomics**

A comprehensive R toolkit for analyzing longitudinal transcriptomic data through latent pathway modeling. Implements gene set variation analysis (GSVA), latent state discovery, Markov transition modeling, ridge regression dynamics, sparse vector autoregression, optimal transport analysis, nonlinear GAM trajectories, functional PCA, lagged panel models, and mixed-effects longitudinal modeling.

## Installation

```r
# Install from GitHub (when available)
# devtools::install_github("yourusername/latentPathR")

# Or install locally after cloning
devtools::install()
```

## Quick Start

```r
library(latentPathR)
library(dplyr)

# Load built-in gene sets
gene_sets <- get_gene_sets("all62")

# Score pathways (GSVA with z-score fallback)
scores <- score_gene_sets(expr_matrix, gene_sets, is_counts = TRUE)

# Compute proportions
props <- compute_pathway_proportions(scores)

# Discover latent states
latent <- discover_latent_states(score_wide, k = 5)

# Build Markov transitions
markov <- build_markov_transitions(dominant_states, time_levels, group_levels)

# Fit ridge transition model
ridge <- fit_ridge_transition(transition_pairs, pathway_levels, lambda = 5)

# Add nonlinear and multivariate longitudinal models
gam <- fit_pathway_gam(score_long)
fpca <- fit_functional_pca(score_wide, pathway_levels, time_levels)
panel <- fit_lagged_panel_model(transition_pairs, pathway_levels)
```

## Core Function Families

### 1. Pathway Scoring
- `score_gene_sets()` - Core pathway scoring with GSVA fallback
- `compute_pathway_proportions()` - Normalize to relative proportions

### 2. Latent State Modeling
- `discover_latent_states()` - K-means clustering of pathway profiles
- `annotate_latent_states()` - Biological labeling of states
- `assign_latent_states()` - Assign new samples to states

### 3. Markov Analysis
- `build_markov_transitions()` - Time-specific transition matrices
- `estimate_group_transitions()` - Group-specific probabilities
- `permutation_test_markov()` - LS vs NL Frobenius test

### 4. Dynamic Models
- `fit_ridge_transition()` - Pathway(t) → pathway(t+1) ridge regression
- `fit_hmm_states()` - Hidden Markov-style latent states
- `compute_ot_distribution_shift()` - Total variation distance

### 5. Mixed-Effects Models
- `fit_pathway_lme()` - Longitudinal mixed-effects models
- `test_pathway_trajectories()` - Group trajectory differences
- `fit_pathway_gam()` - Nonlinear group-specific smooth trajectories
- `fit_functional_pca()` - Subject-level multivariate trajectory components
- `fit_lagged_panel_model()` - Autoregressive panel models with covariates

### 6. Network Analysis
- `fit_sparse_var()` - Bootstrap-stable sparse VAR
- `bootstrap_edge_stability()` - Edge stability assessment

### 7. Visualization
- `plot_gsva_spaghetti()` - Longitudinal trajectories
- `plot_pathway_heatmap()` - Score heatmaps
- `plot_transition_network()` - Network visualization
- `plot_sparse_network()` - Sparse network plots

## Built-in Gene Sets

The package includes **62+ AD-relevant gene sets** organized into:

| Category | Count | Examples |
|----------|-------|----------|
| Adaptive Immunity | 28 | Th2_Polarization, JAK_STAT, Type2_Cytokine_Signaling |
| Barrier Function | 17 | Barrier_Repair, Cornified_Envelope, Lipid_Metabolism |
| Innate Immunity | 17 | Inflammasome, TLR_Signaling, Antimicrobial_Peptides |
| Signaling | 13 | NFkB_Signaling, MAPK_Signaling, WNT_Signaling |
| AD Core | 3 | AD_Core, AD_Inflammatory_Core, AD_Barrier_Core |

Access gene sets:
```r
all_sets <- get_gene_sets("all62")
immune_sets <- get_gene_sets("ad_immune")
barrier_sets <- get_gene_sets("ad_barrier")
```

## Tutorial

See the [GSE193309 Tutorial Vignette](vignettes/gse193309_tutorial.Rmd) for a complete walkthrough replicating the paper figures.

```r
vignette("gse193309_tutorial")
```

## Design Principles

1. **Modular architecture** - Each analysis family in its own R file
2. **Pipeline-friendly** - Functions take tidy data frames and return tidy data frames
3. **No side effects** - Pure functions that don't modify global state
4. **Windows-safe** - PDF output uses tryCatch for cairo_pdf fallback
5. **GSVA with fallback** - Uses z-score method when GSVA unavailable

## Package Structure

```
latentPathR/
├── DESCRIPTION
├── LICENSE
├── NAMESPACE
├── README.md
├── R/
│   ├── latentPathR-package.R    # Package documentation
│   ├── score_pathways.R         # Pathway scoring
│   ├── gene_set_library.R       # Built-in gene sets
│   ├── latent_states.R          # K-means state modeling
│   ├── markov_transitions.R     # Markov analysis
│   ├── dynamic_models.R         # Ridge/HMM/OT models
│   ├── sparse_var.R             # Sparse VAR
│   ├── latent_space.R           # PCA trajectories
│   ├── optimal_transport.R      # OT analysis
│   ├── mixed_models.R           # LME models
│   ├── plot.R                   # Visualization
│   └── load_geo_dataset.R       # Data loading
├── data/
│   └── example_gene_sets.R      # Built-in gene sets
├── man/                         # Auto-generated docs
├── vignettes/
│   └── gse193309_tutorial.Rmd   # Full tutorial
├── tests/testthat/              # Test suite
└── inst/scripts/                # Original standalone scripts
```

## Original Scripts

The existing analysis scripts from the project are preserved in `inst/scripts/`:

- `annotate_gse193309_dynamic_states.R` - State annotation
- `plot_gse193309_longitudinal.R` - Longitudinal plots
- `run_gse193309_dynamic_models.R` - Dynamic model analysis
- `run_gse193309_pathway_markov.R` - Markov analysis
- And more...

## Dependencies

### Required
- dplyr, tidyr, ggplot2, tibble, rlang
- edgeR (count normalization)
- AnnotationDbi, org.Hs.eg.db (gene ID mapping)

### Modeling
- lme4, lmerTest, broom.mixed, mgcv (mixed-effects and nonlinear trajectories)
- glmnet (sparse VAR)

### Visualization
- patchwork, viridis, scales
- igraph, ggraph (networks)
- ggalluvial (alluvial plots)
- ggrepel (label repulsion)

### Optional
- GSVA (preferred pathway scoring)
- BiocStyle (vignettes)

## License

MIT License - see [LICENSE](LICENSE) file.

## Citation

If you use this package in your research, please cite:

```
latentPathR: Latent Pathway Analysis for Longitudinal Transcriptomics
[Authors]. 2025.
```

## Contributing

Contributions are welcome! Please:

1. Fork the repository
2. Create a feature branch
3. Add tests for new functionality
4. Submit a pull request

## Contact

For questions or issues, please open a GitHub issue or contact the maintainers.
