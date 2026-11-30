# Augment Data

library(tidyverse)
library(here)

# Reuse the table from 01 if it is already in the session
if (!exists("acetyl_clean")) {
  acetyl_clean <- read_tsv(
    here("data", "02_dat_acetyl_clean.tsv"),
    col_types = cols(vial_label = col_character())
  )
}

acetyl_aug <- acetyl_clean |>
  mutate(
    training_group = if_else(
      str_starts(study_group_timepoint, "Training"),
      "Training",
      "Control"
    ),
    # Unique acetylation site ID
    acetylsite_id = str_c(protein_id, ptm_id, flanking_sequence, sep = "_")
  ) |>
  # Median-centre each sample so all samples share the same baseline
  group_by(tissue, vial_label) |>
  mutate(
    acetylsite_abundance = acetylsite_abundance -
      median(acetylsite_abundance, na.rm = TRUE)
  ) |>
  ungroup()

acetyl_aug |>
  distinct(study_group_timepoint, training_group)

write_tsv(acetyl_aug, here("data", "03_dat_acetyl_aug.tsv"))
