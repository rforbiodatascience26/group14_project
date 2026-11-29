
# 1. Load packages

library(tidyverse)
library(gprofiler2)

# 2. Load differential analysis results

differential_results <- read.delim(
  "results/05_pathways_analysis/03_differential_analysis/differential_results.tsv",
  stringsAsFactors = FALSE
)

glimpse(differential_results)

# 3. Inspect protein identifiers

unique_ids <- unique(differential_results$protein_id)

cat("Total unique protein IDs:", length(unique_ids), "\n")

head(unique_ids, 20)

id_types <- tibble(protein_id = unique_ids) %>%
  mutate(
    id_type = case_when(
      str_detect(protein_id, "^NP_") ~ "RefSeq protein",
      str_detect(protein_id, "^ENSRNOT") ~ "Ensembl transcript",
      str_detect(protein_id, "^ENSRNOP") ~ "Ensembl protein",
      str_detect(protein_id, "^ENSRNOG") ~ "Ensembl gene",
      TRUE ~ "Other"
    )
  )

print(id_types %>% count(id_type))

# 4. Map protein identifiers to gene identifiers

mapping <- gprofiler2::gconvert(
  query = unique_ids,
  organism = "rnorvegicus",
  target = "ENSG",
  filter_na = FALSE
)

glimpse(mapping)
head(mapping)

# 5. Prepare annotation table

protein_annotation <- mapping %>%
  select(input, target, name, description, namespace) %>%
  rename(
    protein_id = input,
    gene_id = target,
    gene_name = name,
    gene_description = description,
    mapping_namespace = namespace
  ) %>%
  distinct(protein_id, .keep_all = TRUE)

# 6. Evaluate mapping success

mapping_summary <- tibble(protein_id = unique_ids) %>%
  left_join(protein_annotation, by = "protein_id") %>%
  summarise(
    total_ids = n(),
    mapped_ids = sum(!is.na(gene_id)),
    unmapped_ids = sum(is.na(gene_id)),
    mapping_percentage = 100 * mapped_ids / total_ids
  )

print(mapping_summary)

# 7. Merge annotation with differential results

annotated_results <- differential_results %>%
  left_join(protein_annotation, by = "protein_id")

annotation_summary <- annotated_results %>%
  group_by(tissue) %>%
  summarise(
    total_proteins = n(),
    mapped_proteins = sum(!is.na(gene_id)),
    unmapped_proteins = sum(is.na(gene_id)),
    mapping_percentage = 100 * mapped_proteins / total_proteins,
    .groups = "drop"
  )

print(annotation_summary)

# 8. Save annotation results

dir.create(
  "results/05_pathways_analysis/04_pathway_annotation",
  recursive = TRUE,
  showWarnings = FALSE
)

write.table(
  protein_annotation,
  "results/05_pathways_analysis/04_pathway_annotation/protein_annotation.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  annotated_results,
  "results/05_pathways_analysis/04_pathway_annotation/annotated_differential_results.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  annotation_summary,
  "results/05_pathways_analysis/04_pathway_annotation/annotation_summary.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  id_types,
  "results/05_pathways_analysis/04_pathway_annotation/identifier_types.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("Protein annotation completed.\n")
