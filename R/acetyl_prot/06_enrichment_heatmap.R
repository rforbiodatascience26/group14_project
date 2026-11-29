# Pathway enrichment and heatmaps of significant acetylation sites

bioc_packages <- c("ReactomePA", "org.Rn.eg.db", "qvalue")
bioc_missing <- bioc_packages[
  !sapply(bioc_packages, requireNamespace, quietly = TRUE)
]
if (length(bioc_missing) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  BiocManager::install(bioc_missing, update = FALSE, ask = FALSE)
}

library(ReactomePA)
library(org.Rn.eg.db)
library(pheatmap)
library(tidyverse)
library(here)


res_dir <- "results/acetylproteomics"
enrich_dir <- "results/acetylproteomics/enrichment"
heatmap_dir <- "results/acetylproteomics/heatmaps"
dir.create(here(enrich_dir), recursive = TRUE, showWarnings = FALSE)
dir.create(here(heatmap_dir), recursive = TRUE, showWarnings = FALSE)

# Reuse the tables from 05 if they are already in the session
if (!exists("significant_proteins")) {
  significant_proteins <- read_tsv(
    here(res_dir, "significant_acetyl_proteins.tsv"),
    show_col_types = FALSE
  )
}

if (!exists("acetyl_8weeks")) {
  acetyl_8weeks <- read_tsv(
    here("data", "04_dat_acetyl_corrected.tsv"),
    col_types = cols(vial_label = col_character())
  ) |>
    filter(
      study_group_timepoint %in% c("Control - 8 weeks", "Training - 8 weeks")
    )
}

file_name <- function(prefix, tissue_name, ext) {
  str_c(prefix, "_", str_replace_all(tissue_name, " ", "_"), ".", ext)
}

# Functional enrichment (Reactome) per tissue
enrichment_results <- list()

for (t in unique(significant_proteins$tissue)) {
  genes <- significant_proteins |>
    filter(tissue == t, !is.na(entrez_id)) |>
    pull(entrez_id) |>
    unique() |>
    as.character()

  enrichment_results[[t]] <- enrichPathway(
    gene = genes,
    organism = "rat",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    readable = TRUE
  )

  enrichment_table <- as.data.frame(enrichment_results[[t]])
  write_tsv(
    enrichment_table, here(enrich_dir, file_name("enrichment", t, "tsv"))
  )

  if (nrow(enrichment_table) > 0) {
    ggsave(
      here(enrich_dir, file_name("enrichment", t, "png")),
      dotplot(enrichment_results[[t]], showCategory = 15) +
        ggtitle(paste("Functional enrichment -", t)),
      width = 9,
      height = 7,
      dpi = 300
    )
  }
}

# Heatmaps of the 50 most significant sites per tissue
# Annotation rows: experimental group, sex and TMT plex (batch)
sample_groups <- acetyl_8weeks |>
  distinct(
    vial_label,
    Group = study_group_timepoint,
    Sex = as.character(sex),
    Batch = tmt_plex
  ) |>
  column_to_rownames("vial_label")

batch_levels <- sort(unique(sample_groups$Batch))
batch_colors <- list(
  Batch = setNames(
    gray.colors(length(batch_levels), start = 0.15, end = 0.9), batch_levels
  )
)
# Brown/purple, so sex doesn't clash with the Group or Batch colours
sex_colors <- list(Sex = c(female = "#8C510A", male = "#542788"))

for (t in unique(significant_proteins$tissue)) {
  top_sites <- significant_proteins |>
    filter(tissue == t) |>
    slice_min(padj, n = 50, with_ties = FALSE) |>
    pull(acetylsite_id)

  m <- acetyl_8weeks |>
    filter(tissue == t, acetylsite_id %in% top_sites) |>
    dplyr::select(acetylsite_id, vial_label, acetylsite_abundance) |>
    pivot_wider(names_from = vial_label, values_from = acetylsite_abundance) |>
    column_to_rownames("acetylsite_id") |>
    as.matrix()

  # Impute remaining NAs with the site's median, drop constant sites
  m <- m[rowSums(!is.na(m)) > 0, , drop = FALSE]
  na_idx <- which(is.na(m), arr.ind = TRUE)
  m[na_idx] <- apply(m, 1, median, na.rm = TRUE)[na_idx[, "row"]]
  m <- m[apply(m, 1, sd) > 0, , drop = FALSE]

  # pheatmap needs at least 2 rows to cluster
  if (nrow(m) < 2) next

  pheatmap(
    t(scale(t(m))),
    annotation_col = sample_groups[colnames(m), , drop = FALSE],
    annotation_colors = c(batch_colors, sex_colors),
    annotation_names_col = FALSE, # names already shown as legend titles
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_rownames = FALSE,
    main = paste("Acetylation patterns -", t),
    filename = here(heatmap_dir, file_name("heatmap", t, "png")),
    width = 10,
    height = 10
  )
}
