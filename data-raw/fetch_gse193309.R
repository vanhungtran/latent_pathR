library(GEOquery)
library(Biobase)

data_dir <- "C:/Users/tranh/OneDrive/Latent_pathR/data"
dest_meta <- file.path(data_dir, "GSE193309_metadata.rds")
dest_expr  <- file.path(data_dir, "GSE193309_count_matrix.rds")

# ---------- 1. Metadata --------------------------------------------------
message("=== Fetching GSE193309 series matrix ===")
gse <- GEOquery::getGEO("GSE193309", GSEMatrix = TRUE, AnnotGPL = FALSE,
                         destdir = data_dir)
gse <- gse[[1]]
pheno <- as.data.frame(pData(gse), stringsAsFactors = FALSE)
saveRDS(pheno, dest_meta)
message("Metadata saved (", nrow(pheno), " samples)")
cat("Columns:", paste(head(colnames(pheno), 20), collapse=", "), "\n")

# Print characteristic columns to understand structure
char_cols <- grep("characteristics", colnames(pheno), value = TRUE)
if (length(char_cols)) {
  cat("\nCharacteristics columns:\n")
  print(head(pheno[, c("geo_accession", char_cols), drop=FALSE], 5))
}

# ---------- 2. Supplementary files ---------------------------------------
message("\n=== Downloading supplementary count files ===")
supp <- GEOquery::getGEOSuppFiles("GSE193309", makeDirectory = FALSE,
                                   baseDir = data_dir)
cat("Downloaded supplementary files:\n")
print(rownames(supp))
