# Differential acetylation: Training vs Control (8 weeks), per tissue

library(tidyverse)
library(here)

# Reuse the table from 04 if it is already in the session
if (!exists("acetyl_corrected")) {
  acetyl_corrected <- read_tsv(
    here("data", "04_dat_acetyl_corrected.tsv"),
    col_types = cols(vial_label = col_character())
  )
}

out_dir <- "results/acetylproteomics"
dir.create(here(out_dir), recursive = TRUE, showWarnings = FALSE)

acetyl_8weeks <- acetyl_corrected |>
  filter(
    study_group_timepoint %in% c("Control - 8 weeks", "Training - 8 weeks")
  ) |>
  mutate(
    condition = factor(
      study_group_timepoint,
      levels = c("Control - 8 weeks", "Training - 8 weeks")
    ),
    sex = factor(sex),
    tmt_plex = factor(tmt_plex)
  )

# Linear model per site: abundance ~ condition + sex + tmt_plex (TMT batch).
# Values are log2 ratios, so the condition coefficient is the log2FC.
diff_acetyl_calc <- function(data) {
  data |>
    group_by(acetylsite_id) |>
    nest() |>
    mutate(
      model = map(
        data,
        possibly(
          function(site_data) {
            lm(
              acetylsite_abundance ~ condition + sex + tmt_plex,
              data = site_data
            )
          },
          otherwise = NULL
        )
      ),
      coefs = map(model, function(fit) {
        if (is.null(fit)) {
          return(c(NA_real_, NA_real_))
        }
        mat <- summary(fit)$coefficients
        idx <- grep("^condition", rownames(mat))
        if (length(idx) == 0) {
          return(c(NA_real_, NA_real_))
        }
        unname(mat[idx[1], c("Estimate", "Pr(>|t|)")])
      }),
      log2fc = map_dbl(coefs, 1),
      p_value = map_dbl(coefs, 2),
      # F-test per model term: drop the term, compare with the full model
      term_p = map(
        model,
        possibly(
          function(fit) {
            tests <- drop1(fit, test = "F")[-1, ]
            tibble(term = rownames(tests), term_p_value = tests[["Pr(>F)"]])
          },
          otherwise = NULL
        )
      )
    ) |>
    ungroup() |>
    mutate(padj = p.adjust(p_value, method = "BH")) |>
    dplyr::select(acetylsite_id, log2fc, p_value, padj, term_p)
}

# Differential analysis per tissue
diff_results_all <- acetyl_8weeks |>
  group_by(tissue) |>
  group_modify(function(data, key) {
    diff_acetyl_calc(data)
  }) |>
  ungroup()

# Significance of each model term (Training, Sex, Batch), BH per tissue and term
term_results <- diff_results_all |>
  dplyr::select(tissue, acetylsite_id, term_p) |>
  unnest(term_p) |>
  filter(!is.na(term_p_value)) |>
  mutate(
    term = case_when(
      term == "condition" ~ "Training",
      term == "sex" ~ "Sex",
      term == "tmt_plex" ~ "Batch"
    )
  ) |>
  group_by(tissue, term) |>
  mutate(term_padj = p.adjust(term_p_value, method = "BH")) |>
  ungroup()

diff_results_all <- diff_results_all |>
  dplyr::select(-term_p)

write_tsv(diff_results_all, here(out_dir, "differential_acetyl_results.tsv"))
write_tsv(term_results, here(out_dir, "model_term_results.tsv"))

# Share of tested sites where each model term is significant (FDR < 0.05)
term_summary <- term_results |>
  group_by(tissue, term) |>
  summarise(
    significant_percent = mean(term_padj < 0.05) * 100,
    .groups = "drop"
  )

plot_terms <- ggplot(
  term_summary,
  aes(x = tissue, y = significant_percent, fill = term)
) +
  geom_col(position = "dodge") +
  coord_flip() +
  theme_bw() +
  labs(
    title = "Model term significance per tissue",
    subtitle = "abundance ~ training + sex + batch; F-test per term",
    x = "Tissue",
    y = "Sites with term FDR < 0.05 (%)",
    fill = "Term"
  )

ggsave(
  here(out_dir, "model_term_significance.png"), plot_terms,
  width = 8, height = 6, dpi = 300
)

# Significant sites
significant_acetyl <- diff_results_all |>
  filter(!is.na(padj), padj < 0.05)

# Map significant sites to their proteins
site_annotation <- acetyl_8weeks |>
  distinct(tissue, acetylsite_id, protein_id, gene_symbol, entrez_id, ptm_id)

significant_proteins <- significant_acetyl |>
  left_join(site_annotation, by = c("tissue", "acetylsite_id"))

write_tsv(
  significant_proteins,
  here(out_dir, "significant_acetyl_proteins.tsv")
)

# Number of significant sites and proteins per tissue
significant_summary <- significant_proteins |>
  group_by(tissue) |>
  summarise(
    significant_sites = n(),
    increased_sites = sum(log2fc > 0),
    decreased_sites = sum(log2fc < 0),
    proteins = n_distinct(protein_id),
    .groups = "drop"
  )

significant_summary

write_tsv(significant_summary, here(out_dir, "significant_summary.tsv"))

# Volcano plots
volcano_data <- diff_results_all |>
  # NA sites dropped
  filter(!is.na(padj)) |>
  mutate(
    direction = case_when(
      padj < 0.05 & log2fc > 0 ~ "Up",
      padj < 0.05 & log2fc < 0 ~ "Down",
      .default = "Not significant"
    )
  )

volcano_plot <- ggplot(
  volcano_data,
  aes(x = log2fc, y = -log10(padj), color = direction)
) +
  geom_point(alpha = 0.6) +
  facet_wrap(~tissue) +
  scale_color_manual(
    values = c("Up" = "red", "Down" = "blue", "Not significant" = "grey")
  ) +
  theme_bw() +
  labs(
    title = "Differential acetylproteomics",
    x = "log2FC (Training vs Control)",
    y = "-log10(FDR)",
    color = "Acetylation"
  )

ggsave(
  here(out_dir, "volcano_plots.png"), volcano_plot,
  width = 12, height = 8, dpi = 300
)

# Significant sites per tissue
plot_significant <- ggplot(
  significant_summary,
  aes(x = tissue, y = significant_sites)
) +
  geom_col() +
  coord_flip() +
  labs(
    x = "Tissue",
    y = "Significant acetylation sites",
    title = "Significant acetylation sites across tissues"
  ) +
  theme_minimal()

ggsave(
  here(out_dir, "significant_acetylsites.png"), plot_significant,
  width = 8, height = 6, dpi = 300
)

# Shared vs tissue-specific proteins
shared_proteins <- significant_proteins |>
  filter(!is.na(protein_id)) |>
  distinct(tissue, protein_id, gene_symbol) |>
  group_by(protein_id, gene_symbol) |>
  summarise(
    n_tissues = n(),
    tissues = str_c(sort(tissue), collapse = ", "),
    .groups = "drop"
  ) |>
  arrange(desc(n_tissues))

write_tsv(shared_proteins, here(out_dir, "shared_proteins.tsv"))

# Proteins altered in more than one tissue
shared_proteins |>
  filter(n_tissues > 1)

plot_shared <- shared_proteins |>
  filter(n_tissues > 1) |>
  ggplot(aes(x = reorder(gene_symbol, n_tissues), y = n_tissues)) +
  geom_col() +
  coord_flip() +
  labs(
    x = "Protein",
    y = "Number of tissues",
    title = "Proteins with altered acetylation in more than one tissue"
  ) +
  theme_minimal()

ggsave(
  here(out_dir, "shared_proteins.png"), plot_shared,
  width = 8, height = 7, dpi = 300
)
