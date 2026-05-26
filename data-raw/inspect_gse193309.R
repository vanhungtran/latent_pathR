data_dir <- "C:/Users/tranh/OneDrive/AD_RNASeq_long/data"

meta <- readRDS(file.path(data_dir, "GSE193309_metadata.rds"))
counts <- readRDS(file.path(data_dir, "GSE193309_count_matrix.rds"))

cat("=== COUNT MATRIX ===\n")
cat("Dimensions:", nrow(counts), "genes x", ncol(counts), "samples\n")
cat("Row names (first 10):", paste(head(rownames(counts), 10), collapse=", "), "\n")
cat("Col names (first 5):", paste(head(colnames(counts), 5), collapse=", "), "\n")
cat("Storage mode:", storage.mode(counts), "\n\n")

cat("=== METADATA ===\n")
cat("Class:", class(meta), "\n")
cat("Dimensions:", nrow(meta), "x", ncol(meta), "\n")
cat("Columns:\n")
print(colnames(meta))
cat("\nFirst few rows (key cols):\n")
# Show a sensible subset
show_cols <- intersect(c("geo_accession","subject_id","skin_type","visit_id",
                          "visit_date","time_bin","group","easi","scorad",
                          colnames(meta)[1:10]), colnames(meta))
print(head(meta[, show_cols, drop=FALSE], 10))

cat("\nUnique skin_type values:\n")
if ("skin_type" %in% colnames(meta)) print(table(meta$skin_type))
cat("\nUnique visit_id/time values:\n")
if ("visit_id" %in% colnames(meta)) print(table(meta$visit_id))
if ("time_bin" %in% colnames(meta)) print(table(meta$time_bin))
