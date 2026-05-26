#' Load GEO Dataset
#'
#' @description
#' Loads gene expression and metadata from GEO datasets. Supports count
#' matrices and metadata tables for downstream pathway analysis.
#'
#' @param geo_id Character. GEO accession number (e.g., "GSE193309").
#' @param data_dir Character. Directory containing data files (default: "data").
#' @param expr_file Character. Expression file name. If NULL, constructs from
#'   geo_id (default: NULL).
#' @param meta_file Character. Metadata file name. If NULL, constructs from
#'   geo_id (default: NULL).
#'
#' @return A list with components:
#' \itemize{
#'   \item expr - Expression matrix (genes x samples)
#'   \item metadata - Sample metadata data frame
#'   \item geo_id - GEO accession
#' }
#'
#' @details
#' Expects RDS files with:
#' \itemize{
#'   \item Count matrix with genes as rownames
#'   \item Metadata with sample identifiers matching column names of expr
#' }
#'
#' @examples
#' \dontrun{
#' # Load GSE193309 data (files must exist)
#' data <- load_geo_dataset("GSE193309", data_dir = "data")
#' dim(data$expr)
#' head(data$metadata)
#' }
#'
#' @export
load_geo_dataset <- function(geo_id, data_dir = "data",
                            expr_file = NULL, meta_file = NULL) {
  # Default file names
  if (is.null(expr_file)) {
    expr_file <- file.path(data_dir, paste0(geo_id, "_count_matrix.rds"))
  }
  if (is.null(meta_file)) {
    meta_file <- file.path(data_dir, paste0(geo_id, "_metadata.rds"))
  }

  # Check files exist
  if (!file.exists(expr_file)) {
    stop("Expression file not found: ", expr_file)
  }
  if (!file.exists(meta_file)) {
    stop("Metadata file not found: ", meta_file)
  }

  # Load data
  expr <- readRDS(expr_file)
  metadata <- readRDS(meta_file)

  # Validate
  if (!all(colnames(expr) %in% rownames(metadata)) &&
      !all(colnames(expr) %in% metadata[[1]])) {
    warning("Some expression columns not found in metadata. Check sample ID matching.")
  }

  list(
    expr = expr,
    metadata = metadata,
    geo_id = geo_id,
    expr_file = expr_file,
    meta_file = meta_file
  )
}

#' Normalize Gene IDs to Symbols
#'
#' @description
#' Maps gene identifiers (Entrez IDs, Ensembl, etc.) to HGNC gene symbols.
#' Uses AnnotationDbi and org.Hs.eg.db for human gene mapping.
#'
#' @param expr Matrix or data frame with gene identifiers as rownames.
#' @param from_type Character. Input ID type (default: "ENTREZID").
#' @param to_type Character. Output ID type (default: "SYMBOL").
#' @param make_unique Logical. Ensure unique rownames (default: TRUE).
#'
#' @return Expression object with converted rownames.
#'
#' @details
#' Unmapped IDs are kept as-is. Use make_unique=TRUE to handle duplicates.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
#'   # Example with Entrez IDs
#'   expr <- matrix(rnorm(100), nrow = 10)
#'   rownames(expr) <- c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10")
#'   expr_norm <- normalize_gene_ids(expr, from_type = "ENTREZID")
#'   head(rownames(expr_norm))
#' }
#' }
#'
#' @export
normalize_gene_ids <- function(expr, from_type = "ENTREZID",
                              to_type = "SYMBOL",
                              make_unique = TRUE) {
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("AnnotationDbi and org.Hs.eg.db required. Install with BiocManager::install(c('AnnotationDbi', 'org.Hs.eg.db'))")
  }

  raw_ids <- rownames(expr)

  # Map IDs
  sym <- suppressMessages(
    AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = raw_ids,
      keytype = from_type,
      column = to_type,
      multiVals = "first"
    )
  )

  # Keep unmapped IDs
  sym[is.na(sym)] <- raw_ids[is.na(sym)]

  # Make unique if requested
  if (make_unique) {
    sym <- make.unique(toupper(sym))
  } else {
    sym <- toupper(sym)
  }

  rownames(expr) <- sym
  expr
}

#' Build Metadata Table
#'
#' @description
#' Constructs analysis-ready metadata from GEO metadata or clinical data.
#' Handles timepoint parsing, group assignment, and EASI/SCORAD scores.
#'
#' @param metadata Raw metadata data frame from GEO.
#' @param sample_col Character. Column with sample IDs (default: "geo_accession").
#' @param subject_col Character. Column with subject IDs (default: "subject_id").
#' @param time_col Character. Column with timepoint info (default: "visit_id").
#' @param group_col Character. Column with group info, or NULL to infer
#'   from skin_type (default: NULL).
#' @param skin_type_col Character. Column with skin type for group inference
#'   (default: "skin_type").
#' @param date_col Character. Column with visit dates (default: "visit_date").
#' @param easi_col Character. EASI score column (default: "easi").
#' @param scorad_col Character. SCORAD score column (default: "scorad").
#'
#' @return Data frame with standardized columns:
#' \itemize{
#'   \item sample - Sample identifier
#'   \item subject - Subject identifier
#'   \item group - Assigned group (CTL, NL, LS)
#'   \item time_bin - Timepoint bin (BL, Month 3, Month 6, Month 9, Month 12)
#'   \item months_from_bl - Numeric months from baseline
#'   \item easi - EASI score (if available)
#'   \item scorad - SCORAD score (if available)
#' }
#'
#' @details
#' Group assignment rules (from skin_type):
#' \itemize{
#'   \item "LS" -> LS (lesional)
#'   \item "NL" -> NL (non-lesional)
#'   \item "HC", "healthy", "control" -> CTL (control)
#' }
#'
#' Time binning (from visit_date relative to baseline):
#' \itemize{
#'   \item < 1.5 months -> BL
#'   \item 1.5-4.5 months -> Month 3
#'   \item 4.5-7.5 months -> Month 6
#'   \item 7.5-10.5 months -> Month 9
#'   \item 10.5-13.5 months -> Month 12
#' }
#'
#' @export
build_metadata_table <- function(metadata,
                                sample_col = "geo_accession",
                                subject_col = "subject_id",
                                time_col = "visit_id",
                                group_col = NULL,
                                skin_type_col = "skin_type",
                                date_col = "visit_date",
                                easi_col = "easi",
                                scorad_col = "scorad") {
  # Ensure required columns exist
  if (!sample_col %in% colnames(metadata)) {
    stop("Sample column not found: ", sample_col)
  }
  if (!subject_col %in% colnames(metadata)) {
    stop("Subject column not found: ", subject_col)
  }

  # Build base table
  meta_tbl <- data.frame(
    sample = metadata[[sample_col]],
    subject = metadata[[subject_col]],
    stringsAsFactors = FALSE
  )

  # Add optional columns
  if (time_col %in% colnames(metadata)) {
    meta_tbl$visit_id <- metadata[[time_col]]
  }

  if (date_col %in% colnames(metadata)) {
    meta_tbl$visit_date <- as.Date(metadata[[date_col]])
  }

  if (easi_col %in% colnames(metadata)) {
    meta_tbl$easi <- suppressWarnings(as.numeric(metadata[[easi_col]]))
  }

  if (scorad_col %in% colnames(metadata)) {
    meta_tbl$scorad <- suppressWarnings(as.numeric(metadata[[scorad_col]]))
  }

  # Assign groups
  if (!is.null(group_col) && group_col %in% colnames(metadata)) {
    meta_tbl$group <- metadata[[group_col]]
  } else if (skin_type_col %in% colnames(metadata)) {
    skin_type <- as.character(metadata[[skin_type_col]])
    meta_tbl$group <- dplyr::case_when(
      grepl("\\bLS\\b|_LS_|_LS$|^LS_", skin_type, ignore.case = TRUE) ~ "LS",
      grepl("\\bNL\\b|_NL_|_NL$|^NL_", skin_type, ignore.case = TRUE) ~ "NL",
      grepl("\\bHC\\b|_HC_|_HC$|^HC_|healthy|control",
            skin_type, ignore.case = TRUE) ~ "CTL",
      TRUE ~ NA_character_
    )
  } else {
    meta_tbl$group <- NA_character_
  }

  # Compute time bins
  if ("visit_date" %in% colnames(meta_tbl)) {
    meta_tbl <- meta_tbl %>%
      dplyr::group_by(subject) %>%
      dplyr::mutate(
        baseline_date = min(visit_date, na.rm = TRUE),
        months_from_bl = as.numeric(visit_date - baseline_date) / 30.4375,
        time_bin = dplyr::case_when(
          months_from_bl < 1.5 ~ "BL",
          months_from_bl >= 1.5 & months_from_bl < 4.5 ~ "Month 3",
          months_from_bl >= 4.5 & months_from_bl < 7.5 ~ "Month 6",
          months_from_bl >= 7.5 & months_from_bl < 10.5 ~ "Month 9",
          months_from_bl >= 10.5 & months_from_bl < 13.5 ~ "Month 12",
          TRUE ~ NA_character_
        )
      ) %>%
      dplyr::ungroup()
  }

  # Filter valid entries
  meta_tbl <- meta_tbl %>%
    dplyr::filter(!is.na(sample), !is.na(subject), !is.na(group)) %>%
    as.data.frame()

  meta_tbl
}

#' Filter by Gene Set Coverage
#'
#' @description
#' Filters gene sets to those with minimum gene coverage in expression matrix.
#'
#' @param gene_sets Named list of gene sets.
#' @param expr_matrix Expression matrix with gene symbols as rownames.
#' @param min_genes Integer. Minimum genes required (default: 2).
#' @param min_coverage Numeric. Minimum proportion of genes that must be present
#'   (default: 0.5).
#'
#' @return Filtered gene set list.
#'
#' @export
filter_gene_sets <- function(gene_sets, expr_matrix, min_genes = 2,
                           min_coverage = 0.5) {
  genes_in_expr <- toupper(rownames(expr_matrix))

  filtered <- lapply(names(gene_sets), function(nm) {
    gs <- gene_sets[[nm]]
    gs_upper <- toupper(gs)
    present <- gs_upper %in% genes_in_expr

    # Check both absolute and proportional coverage
    if (sum(present) >= min_genes &&
        sum(present) / length(gs) >= min_coverage) {
      return(gs_upper[present])
    } else {
      return(NULL)
    }
  })

  names(filtered) <- names(gene_sets)
  filtered <- filtered[!vapply(filtered, is.null, logical(1))]

  message(sprintf("Filtered to %d/%d gene sets (>= %d genes, >= %.0f%% coverage)",
                  length(filtered), length(gene_sets), min_genes, min_coverage * 100))

  filtered
}
