
# 1. Load packages

library(tidyverse)

# 2. Load enrichment results

output_dir <- "results/05_pathways_analysis/05_pathway_enrichment"

ora_results <- read.delim(
  file.path(output_dir, "ORA_all_tissues.tsv"),
  stringsAsFactors = FALSE
)

ordered_results <- read.delim(
  file.path(output_dir, "GSEA_all_tissues.tsv"),
  stringsAsFactors = FALSE
)

# 3. Filter significant pathways

ora_significant <- ora_results %>%
  filter(significant == TRUE)

ordered_significant <- ordered_results %>%
  filter(significant == TRUE)

# 4. Count significant pathways per tissue

ora_summary <- ora_significant %>%
  group_by(tissue) %>%
  summarise(
    significant_pathways = n(),
    .groups = "drop"
  ) %>%
  mutate(analysis = "ORA")

ordered_summary <- ordered_significant %>%
  group_by(tissue) %>%
  summarise(
    significant_pathways = n(),
    .groups = "drop"
  ) %>%
  mutate(analysis = "Ordered enrichment")

pathway_summary <- bind_rows(
  ora_summary,
  ordered_summary
)

print(pathway_summary)

# 5. Save pathway summary

write.table(
  pathway_summary,
  file.path(output_dir, "pathway_summary.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# 6. Plot number of significant pathways

pathway_count_plot <- ggplot(
  pathway_summary,
  aes(
    x = tissue,
    y = significant_pathways,
    fill = analysis
  )
) +
  geom_col(position = "dodge") +
  theme_bw() +
  labs(
    title = "Significant pathway counts across tissues",
    x = "Tissue",
    y = "Number of significant pathways",
    fill = "Analysis"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

print(pathway_count_plot)

ggsave(
  file.path(output_dir, "pathway_counts.png"),
  pathway_count_plot,
  width = 12,
  height = 6,
  dpi = 300
)

# 7. Top 10 pathways per tissue for ORA

ora_top10 <- ora_significant %>%
  group_by(tissue) %>%
  slice_min(
    order_by = p_value,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()

write.table(
  ora_top10,
  file.path(output_dir, "ORA_top10_per_tissue.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# 8. Top 10 pathways per tissue for ordered enrichment

ordered_top10 <- ordered_significant %>%
  group_by(tissue) %>%
  slice_min(
    order_by = p_value,
    n = 10,
    with_ties = FALSE
  ) %>%
  ungroup()

write.table(
  ordered_top10,
  file.path(output_dir, "GSEA_top10_per_tissue.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# 9. Identify pathways shared across tissues

ora_shared <- ora_significant %>%
  group_by(term_name) %>%
  summarise(
    n_tissues = n_distinct(tissue),
    tissues = paste(
      sort(unique(tissue)),
      collapse = ";"
    ),
    .groups = "drop"
  ) %>%
  filter(n_tissues > 1) %>%
  arrange(desc(n_tissues))

ordered_shared <- ordered_significant %>%
  group_by(term_name) %>%
  summarise(
    n_tissues = n_distinct(tissue),
    tissues = paste(
      sort(unique(tissue)),
      collapse = ";"
    ),
    .groups = "drop"
  ) %>%
  filter(n_tissues > 1) %>%
  arrange(desc(n_tissues))

# 10. Save shared pathway results

write.table(
  ora_shared,
  file.path(output_dir, "ORA_shared_pathways.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  ordered_shared,
  file.path(output_dir, "GSEA_shared_pathways.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# 11. Print summaries

cat("\nORA significant pathways per tissue:\n")
print(ora_summary)

cat("\nOrdered enrichment pathways per tissue:\n")
print(ordered_summary)

cat("\nShared ORA pathways:\n")
print(ora_shared)

cat("\nShared ordered enrichment pathways:\n")
print(ordered_shared)

cat("\nPathway exploration completed.\n")
