# Build built-in gene set library for latentPathR package (base R version)
# Run this script to regenerate data/example_gene_sets.rda

# Source the gene set definitions from the package source
source("R/gene_set_library.R")

# Create the gene set library
example_gene_sets <- get_gene_sets("all62")

# Save as package data (base R method)
save(example_gene_sets, file = "data/example_gene_sets.rda", compress = "xz")

message("Gene set library saved to data/example_gene_sets.rda")
message(sprintf("Total gene sets: %d", length(example_gene_sets)))

# Print summary
cat("\nGene set summary:\n")
cat("=================\n")
cat(sprintf("Adaptive immunity: %d\n", length(get_gene_sets("ad_immune"))))
cat(sprintf("Barrier function:  %d\n", length(get_gene_sets("ad_barrier"))))
cat(sprintf("Innate immunity:   %d\n", length(get_gene_sets("ad_innate"))))
cat(sprintf("Signaling:         %d\n", length(get_gene_sets("ad_signaling"))))
cat(sprintf("AD Core signatures:  %d\n", length(intersect(names(example_gene_sets), 
                                                          c("AD_Core", "AD_Inflammatory_Core", "AD_Barrier_Core")))))
