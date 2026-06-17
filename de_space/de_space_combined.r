# Notice: Background filler spots (all gene values equal to 0) are now pre-filtered out 
# by our upstream Python pipeline. This ensures seamless memory mapping and math execution.

library(DESpace)
library(Matrix)
library(SpatialExperiment)

run_despace_pipeline <- function(sample_name, significance_threshold = 0.001) {
  
  cat(paste0("\n==================================================\n"))
  cat(paste0("STARTING CSV DESPACE RUN FOR SAMPLE: ", sample_name, "\n"))
  cat(paste0("==================================================\n"))
  
  # Set up and automatically create the output directory if it does not exist
  output_dir <- "despace_output"
  if (!dir.exists(output_dir)) {
    dir.create(output_dir)
    cat(paste0("Created directory: ", output_dir, "\n"))
  }
  
  counts_file   <- paste0(sample_name, "_counts_matrix.csv")
  metadata_file <- paste0(sample_name, "_metadata_despace.csv")
  coords_file   <- paste0(sample_name, "_pure_coordinates.csv")
  
  cat("Loading flat CSV spreadsheets...\n")
  raw_csv_counts <- read.csv(counts_file, row.names = 1, check.names = FALSE)
  metadata_df    <- read.csv(metadata_file, row.names = 1)
  coords_df      <- read.csv(coords_file, row.names = 1)
  
  common_barcodes <- intersect(rownames(raw_csv_counts), rownames(metadata_df))
  common_barcodes <- intersect(common_barcodes, rownames(coords_df))
  
  counts_filtered       <- raw_csv_counts[common_barcodes, ]
  metadata_df_aligned   <- metadata_df[common_barcodes, ]
  coords_matrix_aligned <- as.matrix(coords_df[common_barcodes, c("spatial_x", "spatial_y")])
  
  counts_matrix_aligned <- t(as.matrix(counts_filtered))
  
  cat(paste0("  - Genes Loaded: ", nrow(counts_matrix_aligned), "\n"))
  cat(paste0("  - Aligned Tissue Spots: ", ncol(counts_matrix_aligned), "\n\n"))
  
  spe <- SpatialExperiment(
    assays = list(counts = counts_matrix_aligned),
    colData = metadata_df_aligned
  )
  spatialCoords(spe) <- coords_matrix_aligned
  
  cat("SpatialExperiment assembled with zero dimension mismatches!\n")
  
  patches <- c("P1", "P2", "P3")
  variants <- c("NonConvex", "Convex")
  
  for (p in patches) {
    for (v in variants) {
      target_column <- paste0("DESpace_", p, "_", v)
      
      if (target_column %in% colnames(colData(spe))) {
        cat(paste0("Executing verified DESpace_test() for patch: ", p, " (", v, ") ...\n"))
        
        colData(spe)$current_target <- as.factor(colData(spe)[[target_column]])
        #For Macbook, the older version will be DeSpace_test - keep the arguments same
        #For Window - the PC, the newer version is just svg_test => Just updating syntax
        # res <- DESpace::svg_test(spe = spe, cluster_col = "current_target", verbose = FALSE)

        res <- DESpace_test(spe = spe, cluster_col = "current_target", verbose = FALSE)
        
        slot_names <- names(res)
        df_slot <- slot_names[grep("result|df|table", slot_names, ignore.case = TRUE)[1]]
        
        if (!is.na(df_slot)) {
            results_df <- as.data.frame(res[[df_slot]])
        } else {
            results_df <- as.data.frame(res[[1]])
        }
        
        filtered_df <- results_df[results_df$FDR < significance_threshold, ]
        filtered_df <- filtered_df[order(filtered_df$FDR), ]
        
        # Route the file path directly into the despace_output folder
        filtered_path  <- file.path(output_dir, paste0(sample_name, "_DESpace_", p, "_", v, "_filtered_p001.csv"))
        
        # Save ONLY the filtered targets
        write.csv(filtered_df, filtered_path, row.names = FALSE)
        
        cat(paste0("Success! ", p, " (", v, ") yielded ", nrow(filtered_df), " valid SVGs.\n\n"))
      }
    }
  }
  cat(paste0("Finished execution for: ", sample_name, "\n\n"))
}