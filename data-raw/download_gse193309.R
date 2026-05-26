# Download and prepare GSE193309 data for latentPathR testing
# Run this script once to create data/GSE193309_count_matrix.rds and
# data/GSE193309_metadata.rds

if (!requireNamespace("GEOquery", quietly = TRUE)) {
  message("Installing GEOquery ...")
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install("GEOquery", ask = FALSE)
}

library(GEOquery)

data_dir <- file.path(dirname(dirname(rstudioapi::getSourceEditorContext()$path)), "data")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

dest_meta <- file.path(data_dir, "GSE193309_metadata.rds")
dest_expr  <- file.path(data_dir, "GSE193309_count_matrix.rds")

# ---------------------------------------------------------------------------
# 1. Download metadata via GEOquery
# ---------------------------------------------------------------------------
message("Fetching series metadata ...")
gse <- GEOquery::getGEO("GSE193309", GSEMatrix = TRUE, AnnotGPL = FALSE)
gse <- gse[[1]]   # first (only) series matrix

pheno <- as.data.frame(Biobase::pData(gse), stringsAsFactors = FALSE)
saveRDS(pheno, dest_meta)
message("Metadata saved to: ", dest_meta)
message("Columns: ", paste(colnames(pheno), collapse = ", "))

# ---------------------------------------------------------------------------
# 2. Download supplementary count matrix
# ---------------------------------------------------------------------------
supp <- GEOquery::getGEOSuppFiles("GSE193309", makeDirectory = FALSE,
                                   baseDir = data_dir, fetch_files = TRUE)
message("Supplementary files downloaded:")
print(rownames(supp))

# Find the count file (usually *_count* or *_raw*)
supp_files <- rownames(supp)
count_file  <- supp_files[grepl("count|raw|matrix", basename(supp_files),
                                 ignore.case = TRUE)][1]

if (is.na(count_file) || !file.exists(count_file)) {
  message("Could not auto-detect count file. Available files:")
  print(supp_files)
  stop("Set count_file manually and re-run from the read step below.")
}

message("Reading count file: ", count_file)

# Handle .gz transparently
read_fun <- if (grepl("\\.gz$", count_file)) {
  function(f) read.table(gzfile(f), header = TRUE, row.names = 1,
                          sep = "\t", check.names = FALSE)
} else {
  function(f) read.table(f, header = TRUE, row.names = 1,
                          sep = "\t", check.names = FALSE)
}

counts <- read_fun(count_file)
counts <- as.matrix(counts)
storage.mode(counts) <- "integer"

message("Count matrix: ", nrow(counts), " genes x ", ncol(counts), " samples")
saveRDS(counts, dest_expr)
message("Count matrix saved to: ", dest_expr)
