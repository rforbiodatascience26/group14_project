
# 1. Load packages

library(tidyverse)
library(gprofiler2)

# 2. Load annotated differential results

annotated_results <- read.delim(
  "results/05_pathways_analysis/04_pathway_annotation/annotated_differential_results.tsv",
  stringsAsFactors = FALSE
)

# Remove proteins without gene annotation

annotated_results <- annotated_results %>%
  filter(!is.na(gene_id), gene_id != "")

# Check required columns

required_columns <- c(
  "tissue", "protein_id", "gene_id",
  "logFC", "t", "p_value", "FDR"
)

missing_columns <- setdiff(
  required_columns,
  colnames(annotated_results)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# 3. Define enrichment databases

pathway_sources <- c(
  "GO:BP",
  "GO:MF",
  "GO:CC",
  "REAC"
)

# 4. Prepare output directory

output_dir <- "results/05_pathways_analysis/05_pathway_enrichment"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 5. Function to convert list columns for export

convert_list_columns <- function(df) {
  
  df %>%
    mutate(
      across(
        where(is.list),
        ~ purrr::map_chr(
          .x,
          function(x) {
            
            if (is.null(x)) {
              return(NA_character_)
            }
            
            if (is.atomic(x)) {
              return(paste(x, collapse = ";"))
            }
            
            paste(capture.output(print(x)), collapse = " ")
          }
        )
      )
    )
}

# 6. Prepare gene-level data for each tissue

tissues <- unique(annotated_results$tissue)

gene_level_results <- list()
background_genes <- list()

for (tissue_name in tissues) {
  
  tissue_data <- annotated_results %>%
    filter(tissue == tissue_name) %>%
    filter(
      !is.na(t),
      !is.na(p_value),
      !is.na(FDR)
    )
  
  # Retain one protein record per gene
  # Select the protein with the largest absolute moderated t-statistic
  
  gene_data <- tissue_data %>%
    group_by(gene_id) %>%
    slice_max(
      order_by = abs(t),
      n = 1,
      with_ties = FALSE
    ) %>%
    ungroup()
  
  # Define background as all mapped genes tested in this tissue
  
  background_genes[[tissue_name]] <- unique(gene_data$gene_id)
  
  # Ranking based on the moderated t-statistic from limma
  
  gene_data <- gene_data %>%
    arrange(desc(t))
  
  gene_level_results[[tissue_name]] <- gene_data
  
  cat(
    tissue_name,
    "- mapped unique genes:",
    nrow(gene_data),
    "\n"
  )
}

# 7. Perform ORA per tissue

ora_results <- list()

for (tissue_name in tissues) {
  
  gene_data <- gene_level_results[[tissue_name]]
  
  # Select significantly differentially abundant genes
  
  significant_genes <- gene_data %>%
    filter(FDR < 0.05) %>%
    pull(gene_id) %>%
    unique()
  
  background <- background_genes[[tissue_name]]
  
  cat(
    "\nORA:",
    tissue_name,
    "- significant genes:",
    length(significant_genes),
    "\n"
  )
  
  # Skip tissues without significant genes
  
  if (length(significant_genes) == 0) {
    next
  }
  
  # Run over-representation analysis
  
  ora <- gprofiler2::gost(
    query = significant_genes,
    organism = "rnorvegicus",
    sources = pathway_sources,
    custom_bg = background,
    correction_method = "g_SCS",
    significant = FALSE
  )
  
  if (!is.null(ora$result) && nrow(ora$result) > 0) {
    
    ora_results[[tissue_name]] <- ora$result %>%
      mutate(tissue = tissue_name)
  }
}

# 8. Combine and save ORA results

ora_combined <- bind_rows(ora_results)

if (nrow(ora_combined) > 0) {
  
  write.table(
    convert_list_columns(ora_combined),
    file.path(output_dir, "ORA_all_tissues.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

# 9. Perform ordered enrichment per tissue

ordered_results <- list()

for (tissue_name in tissues) {
  
  gene_data <- gene_level_results[[tissue_name]]
  
  # Ranked gene list based on moderated t-statistic
  
  ranked_genes <- gene_data %>%
    arrange(desc(t)) %>%
    pull(gene_id)
  
  background <- background_genes[[tissue_name]]
  
  cat(
    "\nOrdered enrichment:",
    tissue_name,
    "- ranked genes:",
    length(ranked_genes),
    "\n"
  )
  
  # Run ordered enrichment analysis
  
  ordered_result <- gprofiler2::gost(
    query = ranked_genes,
    organism = "rnorvegicus",
    sources = pathway_sources,
    ordered_query = TRUE,
    custom_bg = background,
    correction_method = "g_SCS",
    significant = FALSE
  )
  
  if (
    !is.null(ordered_result$result) &&
    nrow(ordered_result$result) > 0
  ) {
    
    ordered_results[[tissue_name]] <- ordered_result$result %>%
      mutate(tissue = tissue_name)
  }
}

# 10. Combine and save ordered enrichment results

ordered_combined <- bind_rows(ordered_results)

if (nrow(ordered_combined) > 0) {
  
  write.table(
    convert_list_columns(ordered_combined),
    file.path(output_dir, "GSEA_all_tissues.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

# 11. Save gene-level results

gene_level_combined <- bind_rows(
  lapply(
    names(gene_level_results),
    function(tissue_name) {
      
      gene_level_results[[tissue_name]] %>%
        mutate(tissue = tissue_name)
    }
  )
)

write.table(
  gene_level_combined,
  file.path(output_dir, "gene_level_results.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# 12. Save background gene lists

saveRDS(
  background_genes,
  file.path(output_dir, "background_genes.rds")
)

# 13. Export significant ORA results

if (nrow(ora_combined) > 0) {
  
  ora_significant <- ora_combined %>%
    filter(significant == TRUE)
  
  write.table(
    convert_list_columns(ora_significant),
    file.path(output_dir, "ORA_significant.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

# 14. Export significant ordered enrichment results

if (nrow(ordered_combined) > 0) {
  
  ordered_significant <- ordered_combined %>%
    filter(significant == TRUE)
  
  write.table(
    convert_list_columns(ordered_significant),
    file.path(output_dir, "GSEA_significant.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

# 15. Summarize pathway results

cat("\nPathway enrichment completed.\n")

cat(
  "ORA results:",
  ifelse(exists("ora_combined"), nrow(ora_combined), 0),
  "\n"
)

cat(
  "Ordered enrichment results:",
  ifelse(exists("ordered_combined"), nrow(ordered_combined), 0),
  "\n"
)
