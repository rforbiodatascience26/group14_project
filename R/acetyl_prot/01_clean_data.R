# Clean Data

library(tidyverse)
library(here)

# Reuse the table from 00 if it is already in the session
if (!exists("acetyl_loaded")) {
  acetyl_loaded <- read_tsv(
    here("data", "01_dat_acetyl_load.tsv"),
    col_types = cols(vial_label = col_character())
  )
}

acetyl_clean <- acetyl_loaded |>
  filter(!is_contaminant)

# Sample IDs without phenotype info
acetyl_clean |>
  filter(is.na(study_group_timepoint)) |>
  distinct(tissue, vial_label)

write_tsv(acetyl_clean, here("data", "02_dat_acetyl_clean.tsv"))
