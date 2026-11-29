# Describe Data

library(tidyverse)
library(here)

# Reuse the table from 02 if it is already in the session
if (!exists("acetyl_aug")) {
  acetyl_aug <- read_tsv(
    here("data", "03_dat_acetyl_aug.tsv"),
    col_types = cols(vial_label = col_character())
  )
}

# Samples per tissue and group
sample_overview <- acetyl_aug |>
  distinct(tissue, vial_label, study_group_timepoint) |>
  count(tissue, study_group_timepoint, name = "n_samples")

sample_overview

# Proteins and acetylation sites per tissue
acetyl_overview <- acetyl_aug |>
  group_by(tissue) |>
  summarise(
    n_proteins = n_distinct(protein_id),
    n_sites = n_distinct(acetylsite_id),
    .groups = "drop"
  )

acetyl_overview

# Missing values per tissue
missing_overview <- acetyl_aug |>
  group_by(tissue) |>
  summarise(
    n_values = n(),
    n_missing = sum(is.na(acetylsite_abundance)),
    .groups = "drop"
  ) |>
  mutate(missing_percent = n_missing / n_values * 100)

missing_overview

# Missing values per tissue and group
missing_by_group <- acetyl_aug |>
  group_by(tissue, study_group_timepoint) |>
  summarise(
    n_values = n(),
    n_missing = sum(is.na(acetylsite_abundance)),
    .groups = "drop"
  ) |>
  mutate(missing_percent = n_missing / n_values * 100)

missing_by_group
