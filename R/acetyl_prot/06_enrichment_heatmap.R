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

source(here("R", "acetyl_prot", "99_func.R"))

res_dir <- "results/acetylproteomics"
enrich_dir <- "results/acetylproteomics/enrichment"
heatmap_dir <- "results/acetylproteomics/heatmaps"
dir.create(here(enrich_dir), recursive = TRUE, showWarnings = FALSE)
dir.create(here(heatmap_dir), recursive = TRUE, showWarnings = FALSE)

# Reuse the tables from 05 if they are already in the session
if (!exists("diff_results_all")) {
  diff_results_all <- read_tsv(
    here(res_dir, "differential_acetyl_results.tsv"),
    show_col_types = FALSE
  )
}
significant_proteins <- diff_results_all |>
  filter(!is.na(padj), padj < 0.05)

# Heatmaps use batch-corrected values
if (!exists("acetyl_corrected")) {
  acetyl_corrected <- read_tsv(
    here("data", "04_dat_acetyl_corrected.tsv"),
    col_types = cols(vial_label = col_character())
  )
}
corrected_8weeks <- acetyl_corrected |>
  filter(
    study_group_timepoint %in% c("Control - 8 weeks", "Training - 8 weeks")
  )

file_name <- function(prefix, tissue_name, ext) {
  str_c(prefix, "_", str_replace_all(tissue_name, " ", "_"), ".", ext)
}

entrez_ids <- function(sites) {
  sites |>
    filter(!is.na(entrez_id)) |>
    pull(entrez_id) |>
    unique() |>
    as.character()
}

# Reactome enrichment; background = proteins tested in that tissue
enrichment_results <- list()

for (t in unique(significant_proteins$tissue)) {
  genes <- entrez_ids(filter(significant_proteins, tissue == t))
  background <- entrez_ids(filter(diff_results_all, tissue == t, !is.na(padj)))

  enrichment_results[[t]] <- enrichPathway(
    gene = genes,
    universe = background,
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
sample_groups <- sample_annotation(corrected_8weeks)

# Fixed z-score scale, |z| > 3 capped
z_limit <- 3

for (t in unique(significant_proteins$tissue)) {
  top_sites <- significant_proteins |>
    filter(tissue == t) |>
    slice_min(padj, n = 50, with_ties = FALSE) |>
    pull(acetylsite_id)

  m <- site_matrix(
    corrected_8weeks |> filter(acetylsite_id %in% top_sites), t,
    min_detected = 0
  )

  # pheatmap needs >= 2 rows
  if (nrow(m) < 2) next

  pheatmap(
    pmin(pmax(t(scale(t(m))), -z_limit), z_limit),
    color = heat_colors,
    breaks = heat_breaks(z_limit),
    annotation_col = sample_groups[colnames(m), , drop = FALSE],
    annotation_colors = annotation_palette(sample_groups),
    annotation_names_col = FALSE,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_rownames = FALSE,
    main = paste("Acetylation patterns -", t),
    filename = here(heatmap_dir, file_name("heatmap", t, "png")),
    width = 10,
    height = 10
  )
}
