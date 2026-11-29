# 1. Load libraries

library(tidyverse)
library(here)


# 2. Load metadata

phenotype <- read_tsv(
  here("data", "_raw", "phenotype",
       "motrpac_pass1b-06_pheno_viallabel_data_merged_v4.0.txt"),
  show_col_types = FALSE
)

glimpse(phenotype)

names(phenotype)

table(phenotype$study_group_timepoint, useNA = "ifany")

table(phenotype$registration___sex, useNA = "ifany")


# 3. Create clean metadata

clean_metadata_table <- phenotype %>%
  filter(study_group_timepoint %in%
           c("Control - 8 weeks", "Training - 8 weeks")) %>%
  select(
    viallabel,
    registration___sex,
    study_group_timepoint
  ) %>%
  mutate(
    condition = case_when(
      study_group_timepoint == "Control - 8 weeks" ~ "Control",
      study_group_timepoint == "Training - 8 weeks" ~ "Training"
    ),
    sex = registration___sex
  ) %>%
  rename(vial_ID = viallabel) %>%
  mutate(vial_ID = as.character(vial_ID)) %>%
  distinct()

glimpse(clean_metadata_table)

table(clean_metadata_table$condition)

table(clean_metadata_table$sex, useNA = "ifany")

clean_metadata_table %>%
  count(condition, sex)

sum(duplicated(clean_metadata_table$vial_ID))

head(clean_metadata_table$vial_ID)


# 4. Load normalized proteomic data

normalized_files <- list(
  cortex = here("data", "_raw", "normalized",
                "motrpac_pass1b-06_t53-cortex_prot-pr_med-mad-normalized-logratio_v2.0.txt"),
  
  gastrocnemius = here("data", "_raw", "normalized",
                       "motrpac_pass1b-06_t55-gastrocnemius_prot-pr_med-mad-normalized-logratio_v2.0.txt"),
  
  heart = here("data", "_raw", "normalized",
               "motrpac_pass1b-06_t58-heart_prot-pr_med-mad-normalized-logratio_v2.0.txt"),
  
  kidney = here("data", "_raw", "normalized",
                "motrpac_pass1b-06_t59-kidney_prot-pr_med-mad-normalized-logratio_v2.0.txt"),
  
  liver = here("data", "_raw", "normalized",
               "motrpac_pass1b-06_t68-liver_prot-pr_med-mad-normalized-logratio_v2.0.txt"),
  
  lung = here("data", "_raw", "normalized",
              "motrpac_pass1b-06_t66-lung_prot-pr_med-mad-normalized-logratio_v2.0.txt"),
  
  white_adipose = here("data", "_raw", "normalized",
                       "motrpac_pass1b-06_t70-white-adipose_prot-pr_med-mad-normalized-logratio_v2.0.txt")
)

normalized_data <- map(
  normalized_files,
  read_tsv,
  show_col_types = FALSE
)


# 5. Inspect data dimensions

map(normalized_data, dim)

map(normalized_data, ncol)

map(normalized_data, nrow)


# 6. Inspect normalized data structure

glimpse(normalized_data$cortex)

head(normalized_data$cortex)

tail(normalized_data$cortex)

names(normalized_data$cortex)

head(normalized_data$cortex$viallabel, 10)

normalized_data$cortex %>%
  filter(viallabel %in% c("pid", "bid"))


# 7. Check data quality

map(normalized_data, problems)

map(normalized_data, ~ sum(is.na(.x)))

normalized_data$cortex %>%
  summarise(across(everything(), ~ sum(is.na(.x))))

normalized_data$cortex %>%
  filter(!viallabel %in% c("pid", "bid")) %>%
  summarise(
    duplicated_ids = sum(duplicated(viallabel))
  )

map(normalized_data, ~ .x %>%
      filter(viallabel %in% c("pid", "bid")))


# 8. Extract sample information

sample_info_normalized <- map(normalized_data, function(df) {
  
  df %>%
    filter(viallabel %in% c("pid", "bid")) %>%
    pivot_longer(
      cols = -viallabel,
      names_to = "vial_ID",
      values_to = "value"
    ) %>%
    pivot_wider(
      names_from = viallabel,
      values_from = value
    )
  
})

map(sample_info_normalized, glimpse)


# 9. Prepare normalized proteomic data

normalized_long <- map2(
  normalized_data,
  sample_info_normalized,
  function(df, sample_info) {
    
    protein_data <- df %>%
      filter(!viallabel %in% c("pid", "bid")) %>%
      rename(protein_id = viallabel) %>%
      pivot_longer(
        cols = -protein_id,
        names_to = "vial_ID",
        values_to = "abundance"
      )
    
    protein_data %>%
      inner_join(
        clean_metadata_table,
        by = "vial_ID"
      ) %>%
      left_join(
        sample_info,
        by = "vial_ID"
      )
    
  }
)


# 10. Inspect prepared data

map(normalized_long, dim)

map(normalized_long, ~ n_distinct(.x$vial_ID))

map(normalized_long, ~ n_distinct(.x$protein_id))

map(normalized_long, ~ .x %>%
      distinct(vial_ID, condition, sex) %>%
      count(condition, sex))

map(normalized_long, ~ sum(is.na(.x$abundance)))

map(normalized_long, ~ .x %>%
      group_by(condition) %>%
      summarise(
        missing_values = sum(is.na(abundance)),
        total_values = n(),
        .groups = "drop"
      ))

map(normalized_long, ~ .x %>%
      group_by(condition) %>%
      summarise(
        n_proteins = n_distinct(protein_id),
        n_samples = n_distinct(vial_ID),
        .groups = "drop"
      ))


# 11. Save prepared data

dir.create(
  here("data", "05_pathways_analysis", "processed"),
  recursive = TRUE,
  showWarnings = FALSE
)

write_rds(
  normalized_long,
  here("data", "05_pathways_analysis", "processed", "normalized_proteomics_prepared.rds")
)

write_tsv(
  clean_metadata_table,
  here("data","05_pathways_analysis", "processed", "clean_metadata_table.tsv")
)