# Notice: We will filter out all the background spots - spots that all gene values equal to 0. These are not meaningful spots but rather added in by the technology
library(DESpace)
library(Matrix)
library(SpatialExperiment)

cat("Loading raw data matrices...\n")
counts_matrix <- readMM("TENX95_counts.mtx")
gene_names    <- read.table("TENX95_genes.tsv", stringsAsFactors = FALSE)$V1
spot_barcodes <- read.table("TENX95_barcodes.tsv", stringsAsFactors = FALSE)$V1

rownames(counts_matrix) <- gene_names
colnames(counts_matrix) <- spot_barcodes

metadata_df <- read.csv("TENX95_metadata_despace.csv", row.names = 1)
coords_df   <- read.csv("TENX95_pure_coordinates.csv", row.names = 1)

# 1. Align barcodes across files
common_barcodes <- intersect(colnames(counts_matrix), rownames(metadata_df))
common_barcodes <- intersect(common_barcodes, rownames(coords_df))

counts_matrix_aligned <- counts_matrix[, common_barcodes]
metadata_df_aligned   <- metadata_df[common_barcodes, ]
coords_matrix_aligned <- as.matrix(coords_df[common_barcodes, c("spatial_x", "spatial_y")])



#2. Find spots that have greater than zero total counts
spot_sums <- colSums(counts_matrix_aligned)
non_zero_spots <- spot_sums > 0

# Find genes that have greater than zero total counts across the tissue
gene_sums <- rowSums(counts_matrix_aligned)
non_zero_genes <- gene_sums > 0

# Subset the matrices to eliminate ALL zero-variance properties entirely
counts_matrix_cleaned <- counts_matrix_aligned[non_zero_genes, non_zero_spots]
metadata_df_cleaned   <- metadata_df_aligned[non_zero_spots, ]
coords_matrix_cleaned <- coords_matrix_aligned[non_zero_spots, ]

cat("Data Sanitization Complete:\n")
cat("  - Removed", sum(!non_zero_spots), "empty background spots.\n")
cat("  - Removed", sum(!non_zero_genes), "empty/unexpressed genes.\n")
cat("  - Final Matrix Size passed to DESpace:", nrow(counts_matrix_cleaned), "genes x", ncol(counts_matrix_cleaned), "spots.\n\n")

# 3. Assemble clean container
spe <- SpatialExperiment(
  assays = list(counts = counts_matrix_cleaned),
  colData = metadata_df_cleaned
)
spatialCoords(spe) <- coords_matrix_cleaned


# 4. Run the Verified Loop (FDR < 0.001)

patches <- c("P1", "P2", "P3")
significance_threshold <- 0.001

for (p in patches) {
  target_column <- paste0("DESpace_", p, "_NonConvex")
  
  if (target_column %in% colnames(colData(spe))) {
    cat("\nExecuting verified DESpace_test() for patch:", p, "...\n")
    
    colData(spe)$current_target <- as.factor(colData(spe)[[target_column]])
    
    # Run test using the explicit column name string
    res <- DESpace_test(spe = spe, spatial_cluster = "current_target", verbose = FALSE)
    
    slot_names <- names(res)
    df_slot <- slot_names[grep("result|df|table", slot_names, ignore.case = TRUE)[1]]
    
    results_df <- as.data.frame(res[[df_slot]])
    
    filtered_df <- results_df[results_df$FDR < significance_threshold, ]
    filtered_df <- filtered_df[order(filtered_df$FDR), ]
    
    #write.csv(results_df, paste0("TENX95_DESpace_", p, "_NonConvex_all_stats.csv"), row.names = FALSE)
    write.csv(filtered_df, paste0("TENX95_DESpace_", p, "_NonConvex_filtered_p001.csv"), row.names = FALSE)
    
    cat("Success!", p, "yielded", nrow(filtered_df), "statistically valid SVGs.\n")
  }
}