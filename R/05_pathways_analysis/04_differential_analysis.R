
# 04_differential_analysis.R

# 1. Load libraries

library(tidyverse)
library(here)
library(limma)

# 2. Load prepared proteomics data

proteomics_aug <- readRDS(
  here(
    "data",
    "05_pathways_analysis",
    "processed",
    "normalized_proteomics_prepared.rds"
  )
)

if (is.list(proteomics_aug)) {
  proteomics_aug <- bind_rows(proteomics_aug, .id = "tissue")
}

# 3. Select experimental conditions and timepoint

proteomics_aug <- proteomics_aug %>%
  filter(
    condition %in% c("Control", "Training"),
    study_group_timepoint %in% c(
      "Control - 8 weeks",
      "Training - 8 weeks"
    )
  ) %>%
  mutate(
    condition = factor(condition, levels = c("Control", "Training")),
    sex = factor(sex)
  )

# 4. Check experimental design

design_summary <- proteomics_aug %>%
  distinct(tissue, vial_ID, condition, sex) %>%
  count(tissue, condition, sex)

print(design_summary)

sample_summary <- proteomics_aug %>%
  distinct(tissue, vial_ID, condition) %>%
  count(tissue, condition)

print(sample_summary)

# Check that each vial has only one condition and one sex per tissue

sample_metadata <- proteomics_aug %>%
  distinct(tissue, vial_ID, condition, sex)

metadata_check <- sample_metadata %>%
  group_by(tissue, vial_ID) %>%
  summarise(
    n_condition = n_distinct(condition),
    n_sex = n_distinct(sex),
    .groups = "drop"
  ) %>%
  filter(n_condition > 1 | n_sex > 1)

if (nrow(metadata_check) > 0) {
  stop("Some vial_IDs have inconsistent condition or sex assignments.")
}

# Check duplicate protein measurements within samples

duplicate_check <- proteomics_aug %>%
  count(tissue, protein_id, vial_ID) %>%
  filter(n > 1)

if (nrow(duplicate_check) > 0) {
  stop(
    "Duplicate protein measurements detected per sample. ",
    "Resolve duplicates before running differential analysis."
  )
}

# 5. Filter proteins based on missing values

# Retain proteins with at least 70% detection in each group
# within each tissue.

protein_filter <- proteomics_aug %>%
  group_by(tissue, protein_id, condition) %>%
  summarise(
    n_samples = n_distinct(vial_ID),
    n_observed = sum(!is.na(abundance)),
    detection_rate = n_observed / n_samples,
    .groups = "drop"
  ) %>%
  group_by(tissue, protein_id) %>%
  summarise(
    min_detection_rate = min(detection_rate),
    .groups = "drop"
  ) %>%
  filter(min_detection_rate >= 0.70)

proteomics_filtered <- proteomics_aug %>%
  semi_join(
    protein_filter,
    by = c("tissue", "protein_id")
  )

# 6. Check retained proteins

protein_summary <- proteomics_filtered %>%
  distinct(tissue, protein_id) %>%
  count(tissue, name = "proteins_retained")

print(protein_summary)

# 7. Differential analysis function using limma

analyse_tissue <- function(data) {
  
  # 7.1 Prepare sample metadata
  
  sample_info <- data %>%
    distinct(vial_ID, condition, sex) %>%
    arrange(vial_ID)
  
  # Check sample metadata consistency
  
  if (nrow(sample_info) != n_distinct(data$vial_ID)) {
    stop("Sample metadata is not unique within tissue.")
  }
  
  sample_info <- sample_info %>%
    mutate(
      condition = factor(condition, levels = c("Control", "Training")),
      sex = droplevels(factor(sex))
    )
  
  # 7.2 Create protein abundance matrix
  
  abundance_wide <- data %>%
    select(protein_id, vial_ID, abundance) %>%
    pivot_wider(
      names_from = vial_ID,
      values_from = abundance
    )
  
  abundance_matrix <- abundance_wide %>%
    column_to_rownames("protein_id") %>%
    as.matrix()
  
  # Reorder matrix columns to match sample metadata
  
  abundance_matrix <- abundance_matrix[
    ,
    sample_info$vial_ID,
    drop = FALSE
  ]
  
  # 7.3 Define design matrix
  
  if (n_distinct(sample_info$sex) > 1) {
    
    design <- model.matrix(
      ~ condition + sex,
      data = sample_info
    )
    
  } else {
    
    design <- model.matrix(
      ~ condition,
      data = sample_info
    )
    
  }
  
  # Check design matrix rank
  
  if (qr(design)$rank < ncol(design)) {
    stop(
      "Design matrix is not full rank. ",
      "Condition and covariates may be confounded."
    )
  }
  
  # Check coefficient of interest
  
  if (!"conditionTraining" %in% colnames(design)) {
    stop("Training coefficient not found in design matrix.")
  }
  
  # 7.4 Fit limma model
  
  fit <- limma::lmFit(
    abundance_matrix,
    design
  )
  
  fit <- limma::eBayes(
    fit,
    robust = TRUE
  )
  
  # 7.5 Extract differential analysis results
  
  results <- limma::topTable(
    fit,
    coef = "conditionTraining",
    number = Inf,
    sort.by = "none"
  )
  
  results <- results %>%
    rownames_to_column("protein_id") %>%
    rename(
      logFC = logFC,
      p_value = P.Value,
      FDR = adj.P.Val,
      t = t,
      B = B
    )
  
  results
  
}

# 8. Run differential analysis independently for each tissue

differential_results <- proteomics_filtered %>%
  group_by(tissue) %>%
  group_modify(
    ~ analyse_tissue(.x)
  ) %>%
  ungroup() %>%
  arrange(tissue, FDR)

print(differential_results)

# 9. Summarise differential analysis

differential_summary <- differential_results %>%
  group_by(tissue) %>%
  summarise(
    proteins_tested = n(),
    significant_proteins = sum(FDR < 0.05, na.rm = TRUE),
    upregulated = sum(FDR < 0.05 & logFC > 0, na.rm = TRUE),
    downregulated = sum(FDR < 0.05 & logFC < 0, na.rm = TRUE),
    .groups = "drop"
  )

print(differential_summary)

# 10. Create volcano plots

volcano_plots <- differential_results %>%
  mutate(
    significance = case_when(
      FDR < 0.05 & logFC > 0 ~ "Upregulated",
      FDR < 0.05 & logFC < 0 ~ "Downregulated",
      TRUE ~ "Not significant"
    ),
    neg_log10_FDR = -log10(pmax(FDR, 1e-300))
  ) %>%
  ggplot(
    aes(
      x = logFC,
      y = neg_log10_FDR,
      colour = significance
    )
  ) +
  geom_point(alpha = 0.6, size = 1) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  facet_wrap(~ tissue, scales = "free") +
  labs(
    title = "Differential protein abundance after training",
    subtitle = "Training vs Control at 8 weeks",
    x = "Log fold change",
    y = "-log10(FDR)",
    colour = "Significance"
  ) +
  theme_bw()

print(volcano_plots)

# 11. Save differential analysis results

output_dir <- here(
  "results",
  "05_pathways_analysis",
  "03_differential_analysis"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  differential_results,
  file = file.path(output_dir, "differential_results.tsv"),
  sep = "\t",
  row.names = FALSE
)

write.table(
  differential_summary,
  file = file.path(output_dir, "differential_summary.tsv"),
  sep = "\t",
  row.names = FALSE
)

ggsave(
  filename = file.path(output_dir, "volcano_plots.png"),
  plot = volcano_plots,
  width = 14,
  height = 10,
  dpi = 300
)

# 12. Save results by tissue

differential_results %>%
  group_split(tissue) %>%
  walk2(
    differential_results %>%
      distinct(tissue) %>%
      pull(tissue),
    ~ write.table(
      .x,
      file = file.path(
        output_dir,
        paste0("differential_", .y, ".tsv")
      ),
      sep = "\t",
      row.names = FALSE
    )
  )