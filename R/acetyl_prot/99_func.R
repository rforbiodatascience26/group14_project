# Shared functions and plot colours for the acetylproteomics scripts.

# Site x sample matrix: detection filter, median imputation, constant sites dropped
site_matrix <- function(data, tissue_name, min_detected = 0.70) {
  m <- data |>
    filter(tissue == tissue_name) |>
    dplyr::select(acetylsite_id, vial_label, acetylsite_abundance) |>
    pivot_wider(names_from = vial_label, values_from = acetylsite_abundance) |>
    column_to_rownames("acetylsite_id") |>
    as.matrix()

  detected <- !is.na(m)
  m <- m[rowSums(detected) > 0 & rowMeans(detected) >= min_detected, ,
    drop = FALSE
  ]

  na_idx <- which(is.na(m), arr.ind = TRUE)
  m[na_idx] <- apply(m, 1, median, na.rm = TRUE)[na_idx[, "row"]]

  m[apply(m, 1, sd) > 0, , drop = FALSE]
}

# Heatmap annotation: group, sex, batch
sample_annotation <- function(data) {
  data |>
    distinct(
      vial_label,
      Group = study_group_timepoint,
      Sex = as.character(sex),
      Batch = tmt_plex
    ) |>
    column_to_rownames("vial_label")
}

# ggplot default hues, shared by heatmaps and PCA
group_palette <- setNames(
  scales::hue_pal()(5),
  c(
    "Control - 8 weeks", "Training - 1 week", "Training - 2 weeks",
    "Training - 4 weeks", "Training - 8 weeks"
  )
)

sex_palette <- c(female = "#8C510A", male = "#542788")

# pheatmap annotation colours; batch in greys
annotation_palette <- function(annotation) {
  batch_levels <- sort(unique(annotation$Batch))
  list(
    Group = group_palette[names(group_palette) %in% annotation$Group],
    Sex = sex_palette,
    Batch = setNames(
      gray.colors(length(batch_levels), start = 0.15, end = 0.9), batch_levels
    )
  )
}

# Diverging scale: blue < 0 < red
heat_colors <- colorRampPalette(rev(RColorBrewer::brewer.pal(7, "RdYlBu")))(100)
heat_breaks <- function(limit) {
  seq(-limit, limit, length.out = length(heat_colors) + 1)
}
