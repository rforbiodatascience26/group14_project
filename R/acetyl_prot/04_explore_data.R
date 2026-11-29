# Explore acetylproteomics data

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
site_matrix <- function(tissue_name, min_detected = 0.70) {
  m <- acetyl_aug |>
    filter(tissue == tissue_name) |>
    select(acetylsite_id, vial_label, acetylsite_abundance) |>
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

# 4. Sample correlation with hierarchical clustering
sample_groups <- acetyl_aug |>
  distinct(vial_label, study_group_timepoint) |>
  column_to_rownames("vial_label")

for (tissue_name in tissues) {
  m <- site_matrix(tissue_name)

  pheatmap(
    cor(m, method = "pearson"),
    annotation_col = sample_groups,
    show_rownames = FALSE,
    show_colnames = FALSE,
    main = paste("Sample correlation -", tissue_name),
    filename = here(
      out_dir, str_c(
        "correlation_", str_replace_all(tissue_name, " ", "_"), ".png"
      )
    ),
    width = 9,
    height = 8
  )
}

# 5. PCA
run_tissue_pca <- function(tissue_name) {
  pca_result <- prcomp(
    t(site_matrix(tissue_name)),
    center = TRUE, scale. = TRUE
  )
  variance <- summary(pca_result)$importance[2, ] * 100

  pca_result$x |>
    as.data.frame() |>
    rownames_to_column("vial_label") |>
    left_join(
      acetyl_aug |> distinct(vial_label, training_group, study_group_timepoint),
      by = "vial_label"
    ) |>
    ggplot(
      aes(
        x = PC1, y = PC2, color = study_group_timepoint, shape = training_group
      )
    ) +
    geom_point(size = 3) +
    # 95% normal-theory ellipse per group
    stat_ellipse(aes(group = study_group_timepoint), level = 0.95) +
    theme_bw() +
    labs(
      title = paste("PCA -", tissue_name),
      x = paste0("PC1 (", round(variance[1], 1), "%)"),
      y = paste0("PC2 (", round(variance[2], 1), "%)"),
      color = "Group",
      shape = "Training"
    )
}

for (tissue_name in tissues) {
  ggsave(
    here(
      out_dir, str_c("pca_", str_replace_all(tissue_name, " ", "_"), ".png")
    ),
    run_tissue_pca(tissue_name),
    width = 8,
    height = 6,
    dpi = 300
  )
}
