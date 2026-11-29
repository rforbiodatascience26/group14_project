
# 1. Load libraries

library(tidyverse)
library(here)


# 2. Load data

proteomics_aug <- readRDS(
  here("data", "05_pathways_analysis", "processed", "normalized_proteomics_prepared.rds")
)

proteomics_aug <- bind_rows(
  proteomics_aug,
  .id = "tissue"
)

glimpse(proteomics_aug)


# 3. Create output directory

dir.create(
  here("results", "05_pathways_analysis", "02_exploratory_analysis"),
  recursive = TRUE,
  showWarnings = FALSE
)


# 4. Explore protein abundance


# Summary of protein abundance per tissue

abundance_summary <- proteomics_aug |>
  group_by(
    tissue
  ) |>
  summarise(
    mean_abundance = mean(abundance, na.rm = TRUE),
    median_abundance = median(abundance, na.rm = TRUE),
    sd_abundance = sd(abundance, na.rm = TRUE),
    .groups = "drop"
  )

abundance_summary


# Summary of protein abundance per tissue and experimental group

abundance_group_summary <- proteomics_aug |>
  group_by(
    tissue,
    study_group_timepoint
  ) |>
  summarise(
    mean_abundance = mean(abundance, na.rm = TRUE),
    median_abundance = median(abundance, na.rm = TRUE),
    sd_abundance = sd(abundance, na.rm = TRUE),
    .groups = "drop"
  )

abundance_group_summary


# 5. Distribution of protein abundance across tissues

p1 <- ggplot(
  proteomics_aug,
  aes(
    x = abundance
  )
) +
  geom_histogram(
    bins = 50
  ) +
  facet_wrap(
    ~ tissue,
    scales = "free"
  ) +
  theme_bw() +
  labs(
    title = "Protein abundance distribution across tissues",
    x = "Normalized protein abundance",
    y = "Frequency"
  )

p1


# 6. Protein abundance across experimental groups

p2 <- ggplot(
  proteomics_aug,
  aes(
    x = study_group_timepoint,
    y = abundance
  )
) +
  geom_boxplot(
    outlier.alpha = 0.1
  ) +
  facet_wrap(
    ~ tissue,
    scales = "free_y"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    title = "Protein abundance across experimental groups",
    x = "Experimental group",
    y = "Normalized protein abundance"
  )

p2


# 7. Protein abundance comparison across tissues

p3 <- ggplot(
  proteomics_aug,
  aes(
    x = tissue,
    y = abundance
  )
) +
  geom_boxplot(
    outlier.alpha = 0.1
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    title = "Protein abundance distributions across tissues",
    x = "Tissue",
    y = "Normalized protein abundance"
  )

p3


# 8. Protein abundance comparison across tissues (zoomed)

p6 <- ggplot(
  proteomics_aug,
  aes(
    x = tissue,
    y = abundance
  )
) +
  geom_boxplot(
    outlier.shape = NA
  ) +
  coord_cartesian(
    ylim = c(-2, 2)
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    title = "Protein abundance distributions across tissues (zoomed)",
    x = "Tissue",
    y = "Normalized protein abundance"
  )

p6


# 9. Missing values by experimental group

missing_plot_data <- proteomics_aug |>
  group_by(
    tissue,
    study_group_timepoint
  ) |>
  summarise(
    n_values = n(),
    n_missing = sum(is.na(abundance)),
    .groups = "drop"
  ) |>
  mutate(
    missing_percent = n_missing / n_values * 100
  )

missing_plot_data


# Missing values plot

p4 <- ggplot(
  missing_plot_data,
  aes(
    x = study_group_timepoint,
    y = missing_percent
  )
) +
  geom_col() +
  facet_wrap(
    ~ tissue
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    title = "Missing protein abundance values",
    x = "Experimental group",
    y = "Missing values (%)"
  )

p4


# 10. Number of proteins detected per tissue

protein_counts <- proteomics_aug |>
  filter(
    !is.na(abundance)
  ) |>
  distinct(
    tissue,
    protein_id
  ) |>
  group_by(
    tissue
  ) |>
  summarise(
    n_proteins = n(),
    .groups = "drop"
  )

protein_counts


# Protein count plot

p5 <- ggplot(
  protein_counts,
  aes(
    x = reorder(tissue, n_proteins),
    y = n_proteins
  )
) +
  geom_col() +
  coord_flip() +
  theme_bw() +
  labs(
    title = "Number of detected proteins per tissue",
    x = "Tissue",
    y = "Number of proteins"
  )

p5


# 11. Save exploratory analysis results


# Save abundance summary

write_tsv(
  abundance_summary,
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "abundance_summary.tsv")
)


# Save abundance summary by group

write_tsv(
  abundance_group_summary,
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "abundance_group_summary.tsv")
)


# Save missing values

write_tsv(
  missing_plot_data,
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "missing_values_by_group.tsv")
)


# Save protein counts

write_tsv(
  protein_counts,
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "protein_counts.tsv")
)


# Save plots

ggsave(
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "01_abundance_distribution.png"),
  p1,
  width = 12,
  height = 8
)

ggsave(
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "02_abundance_by_group.png"),
  p2,
  width = 14,
  height = 9
)

ggsave(
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "03_tissue_comparison.png"),
  p3,
  width = 10,
  height = 7
)

ggsave(
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "04_missing_values_by_group.png"),
  p4,
  width = 12,
  height = 8
)

ggsave(
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "05_protein_counts.png"),
  p5,
  width = 9,
  height = 6
)

ggsave(
  here("results", "05_pathways_analysis", "02_exploratory_analysis", "06_tissue_comparison_zoomed.png"),
  p6,
  width = 10,
  height = 7
)
