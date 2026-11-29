library(here)

# 1. Project root and raw-data directory
project_root <- here::here()
raw_dir <- file.path(project_root, "data", "_raw")

cat("Project root:", project_root, "\n")
cat("Raw data directory:", raw_dir, "\n")

# 2. List tissues
tissues <- c(
  "t53-cortex",
  "t55-gastrocnemius",
  "t58-heart",
  "t59-kidney",
  "t66-lung",
  "t68-liver",
  "t70-white-adipose"
)

# 3. Create output directory
output_dir <- file.path(project_root, "results", "05_pathways_analysis", "initial_data_inspection")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 4. Inspect each tissue
inspection_summary <- list()

for (tissue in tissues) {
  
  cat("TISSUE:", tissue, "\n")
  
  tissue_dir <- file.path(raw_dir, tissue, "prot-pr")
  
  if (!dir.exists(tissue_dir)) {
    warning("Folder not found: ", tissue_dir)
    next
  }
  
  tissue_files <- list.files(tissue_dir, full.names = TRUE)
  
  ratio_file <- tissue_files[
    grepl("ratio-results", basename(tissue_files), fixed = TRUE)
  ]
  rii_file <- tissue_files[
    grepl("rii-results", basename(tissue_files), fixed = TRUE)
  ]
  metadata_file <- tissue_files[
    grepl("vial-metadata", basename(tissue_files), fixed = TRUE)
  ]
  
  if (length(ratio_file) != 1 ||
      length(rii_file) != 1 ||
      length(metadata_file) != 1) {
    warning("Could not uniquely identify all three files for ", tissue)
    next
  }
  
  # Load ratio data and metadata
  ratio_data <- read.delim(ratio_file, check.names = FALSE)
  vial_metadata <- read.delim(metadata_file, check.names = FALSE)
  
  # For the large RII file, inspect its header and first 3 rows only
  # to avoid loading the full file into memory for every tissue.
  rii_header <- names(read.delim(
    rii_file, check.names = FALSE, nrows = 0
  ))
  rii_preview <- read.delim(
    rii_file, check.names = FALSE, nrows = 3
  )
  
  # Print dimensions and basic information
  cat("\nRatio data dimensions:", dim(ratio_data), "\n")
  cat("\nRII column names:\n")
  print(rii_header)
  cat("\nMetadata dimensions:", dim(vial_metadata), "\n")
  
  cat("\nRatio data column names:\n")
  print(colnames(ratio_data))
  
  cat("\nVial metadata:\n")
  print(vial_metadata)
  
  cat("\nFirst 3 rows of ratio data:\n")
  print(head(ratio_data, 3))
  
  cat("\nFirst 3 rows of RII data:\n")
  print(rii_preview)
  
  if ("is_contaminant" %in% colnames(ratio_data)) {
    cat("\nContaminant counts:\n")
    print(table(ratio_data$is_contaminant, useNA = "ifany"))
  }
  
  # Store summary information for this tissue
  inspection_summary[[tissue]] <- data.frame(
    tissue = tissue,
    ratio_rows = nrow(ratio_data),
    ratio_columns = ncol(ratio_data),
    rii_columns = length(rii_header),
    metadata_rows = nrow(vial_metadata),
    metadata_columns = ncol(vial_metadata)
  )
  
  # Save per-tissue inspection files
  tissue_output <- file.path(output_dir, tissue)
  dir.create(tissue_output, recursive = TRUE, showWarnings = FALSE)
  
  write.table(
    vial_metadata,
    file = file.path(tissue_output, "vial_metadata.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  writeLines(
    colnames(ratio_data),
    file.path(tissue_output, "ratio_data_column_names.txt")
  )
  
  writeLines(
    rii_header,
    file.path(tissue_output, "rii_data_column_names.txt")
  )
  
  write.table(
    head(ratio_data, 3),
    file = file.path(tissue_output, "ratio_data_preview.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  write.table(
    rii_preview,
    file = file.path(tissue_output, "rii_data_preview.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
  
  # Remove large objects before next tissue
  rm(ratio_data, vial_metadata, rii_preview, rii_header)
  gc()
}

# 5. Combine and save summary
if (length(inspection_summary) > 0) {
  summary_df <- do.call(rbind, inspection_summary)
  
  cat("\n--- SUMMARY OF ALL TISSUES ---\n")
  print(summary_df)
  
  write.table(
    summary_df,
    file = file.path(output_dir, "all_tissues_summary.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )
}

cat("\nInspection completed for available tissues.\n")
cat("Output folder:", output_dir, "\n")
