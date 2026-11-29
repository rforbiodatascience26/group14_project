# Explore acetylproteomics data, then correct the TMT plex (batch) effect

library(tidyverse)
library(here)
library(pheatmap)

# Reuse the table from 02 if it is already in the session
if (!exists("acetyl_aug")) {
  acetyl_aug <- read_tsv(
    here("data", "03_dat_acetyl_aug.tsv"),
    col_types = cols(vial_label = col_character())
  )
}

out_dir <- "results/acetylproteomics/eda"
dir.create(here(out_dir), recursive = TRUE, showWarnings = FALSE)

tissues <- unique(acetyl_aug$tissue)

# Site x sample matrix for one tissue;
# sites detected in >= min_detected of samples,
# remaining NAs imputed with the site's median
site_matrix <- function(data, tissue_name, min_detected = 0.70) {
  m <- data |>
    filter(tissue == tissue_name) |>
    dplyr::select(acetylsite_id, vial_label, acetylsite_abundance) |>
    pivot_wider(names_from = vial_label, values_from = acetylsite_abundance) |>
    column_to_rownames("acetylsite_id") |>
    as.matrix()

  m <- m[rowMeans(!is.na(m)) >= min_detected, , drop = FALSE]

  na_idx <- which(is.na(m), arr.ind = TRUE)
  m[na_idx] <- apply(m, 1, median, na.rm = TRUE)[na_idx[, "row"]]

  m[apply(m, 1, sd) > 0, , drop = FALSE]
}

# 1. Distribution of values
p_dist <- ggplot(acetyl_aug, aes(x = acetylsite_abundance)) +
  geom_histogram(bins = 50, fill = "steelblue", color = "white") +
  facet_wrap(~tissue, scales = "free") +
  theme_bw() +
  labs(
    title = "Distribution of acetylproteomics values",
    x = "Acetylation site abundance (log2 ratio)",
    y = "Frequency"
  )

ggsave(
  here(out_dir, "distribution.png"), p_dist,
  width = 12, height = 8, dpi = 300
)

# 2. Distribution by experimental group
p_group <- ggplot(
  acetyl_aug,
  aes(x = training_group, y = acetylsite_abundance, fill = training_group)
) +
  geom_boxplot(outlier.alpha = 0.2) +
  facet_wrap(~tissue, scales = "free_y") +
  theme_bw() +
  labs(
    title = "Acetylproteomics values by experimental group",
    x = "Experimental group",
    y = "Acetylation site abundance (log2 ratio)"
  )

ggsave(
  here(out_dir, "distribution_by_group.png"), p_group,
  width = 12, height = 8, dpi = 300
)

# 3. Sample variability
sample_variability <- acetyl_aug |>
  group_by(tissue, vial_label, training_group) |>
  summarise(
    median_acetyl = median(acetylsite_abundance, na.rm = TRUE),
    .groups = "drop"
  )

p_samples <- ggplot(
  sample_variability,
  aes(x = vial_label, y = median_acetyl, color = training_group)
) +
  geom_point(size = 2) +
  facet_wrap(~tissue, scales = "free") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5)) +
  labs(
    title = "Median acetylproteomics values per sample",
    x = "Sample",
    y = "Median acetylation site abundance"
  )

ggsave(
  here(out_dir, "sample_medians.png"), p_samples,
  width = 12, height = 8, dpi = 300
)

# 4. Sample structure: correlation heatmaps (with clustering) and PCA

# Annotation rows: experimental group, sex and TMT plex (batch)
sample_groups <- acetyl_aug |>
  distinct(
    vial_label,
    Group = study_group_timepoint,
    Sex = sex,
    Batch = tmt_plex
  ) |>
  column_to_rownames("vial_label")

# Greys for batch, so it doesn't clash with the default Group colours
batch_levels <- sort(unique(sample_groups$Batch))
batch_colors <- list(
  Batch = setNames(
    gray.colors(length(batch_levels), start = 0.15, end = 0.9), batch_levels
  )
)
# Brown/purple, so sex doesn't clash with the Group or Batch colours
sex_colors <- list(Sex = c(female = "#8C510A", male = "#542788"))

# Correlation heatmap and PCA per tissue; `label` goes into titles and
# file names so the plots before and after batch correction sit side by side
plot_sample_structure <- function(data, label = "") {
  suffix <- if (label == "") "" else str_c("_", label)
  title_suffix <- if (label == "") "" else str_c(" (", label, ")")

  for (tissue_name in tissues) {
    m <- site_matrix(data, tissue_name)
    file_tissue <- str_replace_all(tissue_name, " ", "_")

    pheatmap(
      cor(m, method = "pearson"),
      annotation_col = sample_groups,
      annotation_colors = c(batch_colors, sex_colors),
      annotation_names_col = FALSE, # names already shown as legend titles
      show_rownames = FALSE,
      show_colnames = FALSE,
      main = str_c("Sample correlation - ", tissue_name, title_suffix),
      filename = here(
        out_dir, str_c("correlation_", file_tissue, suffix, ".png")
      ),
      width = 9,
      height = 8
    )

    pca_result <- prcomp(t(m), center = TRUE, scale. = TRUE)
    variance <- summary(pca_result)$importance[2, ] * 100

    p_pca <- pca_result$x |>
      as.data.frame() |>
      rownames_to_column("vial_label") |>
      left_join(
        data |> distinct(vial_label, sex, study_group_timepoint),
        by = "vial_label"
      ) |>
      ggplot(
        aes(
          x = PC1, y = PC2,
          color = study_group_timepoint, shape = sex
        )
      ) +
      geom_point(size = 3) +
      # 95% normal-theory ellipse per group
      stat_ellipse(aes(group = study_group_timepoint), level = 0.95) +
      theme_bw() +
      labs(
        title = str_c("PCA - ", tissue_name, title_suffix),
        x = paste0("PC1 (", round(variance[1], 1), "%)"),
        y = paste0("PC2 (", round(variance[2], 1), "%)"),
        color = "Group",
        shape = "Sex"
      )

    ggsave(
      here(out_dir, str_c("pca_", file_tissue, suffix, ".png")),
      p_pca,
      width = 8, height = 6, dpi = 300
    )
  }
}

# Before correction: samples cluster by TMT plex
plot_sample_structure(acetyl_aug)

# 5. Batch correction
# Centre each site within each plex. Every plex holds 2 animals of every group,
# so this removes the batch shift without removing the training effect.
# The plex term in the differential model (05) absorbs exactly this shift.
acetyl_corrected <- acetyl_aug |>
  group_by(tissue, acetylsite_id, tmt_plex) |>
  mutate(
    acetylsite_abundance = acetylsite_abundance -
      mean(acetylsite_abundance, na.rm = TRUE)
  ) |>
  ungroup()

# After correction: plex clustering should be gone
plot_sample_structure(acetyl_corrected, label = "batch-corrected")

write_tsv(acetyl_corrected, here("data", "04_dat_acetyl_corrected.tsv"))
