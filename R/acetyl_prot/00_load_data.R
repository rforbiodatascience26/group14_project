library(tidyverse)
library(here)

# Load the acetylproteomics (prot-ac) data for all tissues, join phenotype info
# (sex, group) and TMT plex, and write one long table to
# data/01_dat_acetyl_load.tsv. If that file exists, it is read instead.

raw_dir <- "data/_raw/proteomics-untargeted"
loaded_path <- here("data", "01_dat_acetyl_load.tsv")

# Phenotype table: the Data Hub .txt if present, otherwise the table from
# the MoTrPAC data package on GitHub (no Data Hub login needed)
pheno_txt_path <- here(
  "data", "_raw", "motrpac_pass1b-06_pheno_viallabel_data_merged_v4.0.txt"
)
pheno_path <- here("data", "_raw", "PHENO.rda")
pheno_url <- "https://raw.githubusercontent.com/MoTrPAC/MotrpacRatTraining6moData/v2.1.0/data/PHENO.rda"

tissues <- c(
  "Cortex"        = "t53-cortex",
  "Gastrocnemius" = "t55-gastrocnemius",
  "Heart"         = "t58-heart",
  "Kidney"        = "t59-kidney",
  "Lung"          = "t66-lung",
  "Liver"         = "t68-liver",
  "White adipose" = "t70-white-adipose"
)

read_prot_ac <- function(tissue_code, kind) {
  here(
    raw_dir, tissue_code, "prot-ac",
    str_c("motrpac_pass1b-06_", tissue_code, "_prot-ac_", kind, "_v2.0.txt")
  ) |>
    read_tsv(show_col_types = FALSE)
}

if (file.exists(loaded_path)) {
  acetyl_loaded <- read_tsv(
    loaded_path,
    col_types = cols(vial_label = col_character()),
    show_col_types = FALSE
  )
} else {
  metadata <- map(tissues, read_prot_ac, kind = "vial-metadata")
  processed_expression <- map(tissues, read_prot_ac, kind = "ratio-results")

  acetyl_loaded <- processed_expression |>
    map(function(df) {
      pivot_longer(
        df,
        cols = matches("^\\d+$"),
        names_to = "vial_label",
        values_to = "acetylsite_abundance"
      )
    }) |>
    bind_rows(.id = "tissue")

  if (file.exists(pheno_txt_path)) {
    phenotype_selected <- read_tsv(
      pheno_txt_path,
      col_types = cols(.default = col_character()),
      col_select = c(viallabel, registration___sex, study_group_timepoint)
    ) |>
      mutate(sex = if_else(registration___sex == "1", "female", "male")) |>
      dplyr::select(vial_label = viallabel, sex, study_group_timepoint)
  } else {
    if (!file.exists(pheno_path)) {
      download.file(pheno_url, pheno_path, mode = "wb")
    }
    load(pheno_path)

    # Same group labels as the .txt ("Control - 8 weeks", ...)
    phenotype_selected <- PHENO |>
      distinct(viallabel, sex, group) |>
      mutate(
        study_group_timepoint = case_when(
          group == "control" ~ "Control - 8 weeks",
          group == "1w" ~ "Training - 1 week",
          group == "2w" ~ "Training - 2 weeks",
          group == "4w" ~ "Training - 4 weeks",
          group == "8w" ~ "Training - 8 weeks"
        )
      ) |>
      dplyr::select(vial_label = viallabel, sex, study_group_timepoint)
  }

  # TMT plex (batch) per sample, from the vial metadata
  batch <- metadata |>
    bind_rows(.id = "tissue") |>
    mutate(vial_label = as.character(vial_label)) |>
    dplyr::select(tissue, vial_label, tmt_plex)

  acetyl_loaded <- acetyl_loaded |>
    left_join(phenotype_selected, by = "vial_label") |>
    left_join(batch, by = c("tissue", "vial_label"))

  write_tsv(acetyl_loaded, loaded_path)
}
