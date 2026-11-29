
# 1. Load packages

library(tidyverse)

# 2. Load pathway results

output_dir <- "results/05_pathways_analysis/05_pathway_enrichment"

ora_results <- read.delim(
  file.path(output_dir, "ORA_all_tissues.tsv"),
  stringsAsFactors = FALSE
)

ordered_results <- read.delim(
  file.path(output_dir, "GSEA_all_tissues.tsv"),
  stringsAsFactors = FALSE
)

# 3. Filter significant pathways

ora_significant <- ora_results %>%
  filter(significant == TRUE)

ordered_significant <- ordered_results %>%
  filter(significant == TRUE)

# 4. Define visualization function for top pathways

plot_top_pathways <- function(data, plot_title) {
  
  top_data <- data %>%
    group_by(tissue) %>%
    slice_min(
      order_by = p_value,
      n = 10,
      with_ties = FALSE
    ) %>%
    ungroup() %>%
    mutate(
      term_name = str_wrap(term_name, width = 45),
      term_name = factor(
        term_name,
        levels = rev(unique(term_name))
      )
    )
  
  ggplot(
    top_data,
    aes(
      x = -log10(p_value),
      y = term_name
    )
  ) +
    geom_col() +
    facet_wrap(
      ~ tissue,
      scales = "free",
      ncol = 2
    ) +
    theme_bw() +
    labs(
      title = plot_title,
      x = "-log10(adjusted p-value)",
      y = "Pathway"
    )
}

# 5. Top 10 ORA pathways per tissue

ora_top_plot <- plot_top_pathways(
  ora_significant,
  "Top significant ORA pathways across tissues"
)

print(ora_top_plot)

ggsave(
  file.path(output_dir, "ORA_top10_plot.png"),
  ora_top_plot,
  width = 16,
  height = 14,
  dpi = 300
)

# 6. Top 10 ordered enrichment pathways per tissue

ordered_top_plot <- plot_top_pathways(
  ordered_significant,
  "Top significant ordered enrichment pathways across tissues"
)

print(ordered_top_plot)

ggsave(
  file.path(output_dir, "GSEA_top10_plot.png"),
  ordered_top_plot,
  width = 16,
  height = 14,
  dpi = 300
)

# 7. Prepare pathway heatmap function

prepare_pathway_heatmap <- function(data, max_pathways = 30) {
  
  if (nrow(data) == 0) {
    return(NULL)
  }
  
  # Select pathways recurring across tissues
  # Prioritize recurrence and then statistical significance
  
  selected_pathways <- data %>%
    group_by(term_name) %>%
    summarise(
      n_tissues = n_distinct(tissue),
      best_p = min(p_value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(
      desc(n_tissues),
      best_p
    ) %>%
    slice_head(n = max_pathways) %>%
    pull(term_name)
  
  heatmap_data <- data %>%
    filter(term_name %in% selected_pathways) %>%
    mutate(
      score = -log10(p_value)
    )
  
  # Ensure only one value per pathway and tissue
  
  heatmap_data <- heatmap_data %>%
    group_by(term_name, tissue) %>%
    slice_min(
      order_by = p_value,
      n = 1,
      with_ties = FALSE
    ) %>%
    ungroup()
  
  heatmap_data
}

# 8. Plot pathway heatmap

plot_pathway_heatmap <- function(data, plot_title) {
  
  heatmap_data <- prepare_pathway_heatmap(
    data,
    max_pathways = 30
  )
  
  if (is.null(heatmap_data) || nrow(heatmap_data) == 0) {
    return(NULL)
  }
  
  # Order pathways by overall significance
  
  pathway_order <- heatmap_data %>%
    group_by(term_name) %>%
    summarise(
      mean_score = mean(score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(mean_score) %>%
    pull(term_name)
  
  heatmap_data <- heatmap_data %>%
    mutate(
      term_name = factor(
        term_name,
        levels = pathway_order
      ),
      tissue = factor(
        tissue,
        levels = tissues_order
      )
    )
  
  ggplot(
    heatmap_data,
    aes(
      x = tissue,
      y = term_name,
      fill = score
    )
  ) +
    geom_tile() +
    scale_fill_viridis_c(
      name = "-log10(p-value)",
      na.value = "grey90"
    ) +
    theme_bw() +
    labs(
      title = plot_title,
      x = "Tissue",
      y = "Pathway"
    ) +
    theme(
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )
}

# 9. Define tissue order

tissues_order <- c(
  "cortex",
  "gastrocnemius",
  "heart",
  "kidney",
  "liver",
  "lung",
  "white_adipose"
)

# 10. ORA heatmap

ora_heatmap <- plot_pathway_heatmap(
  ora_significant,
  "ORA pathway enrichment across tissues"
)

if (!is.null(ora_heatmap)) {
  
  print(ora_heatmap)
  
  ggsave(
    file.path(output_dir, "ORA_heatmap.png"),
    ora_heatmap,
    width = 12,
    height = 14,
    dpi = 300
  )
}

# 11. Ordered enrichment heatmap

ordered_heatmap <- plot_pathway_heatmap(
  ordered_significant,
  "Ordered enrichment across tissues"
)

if (!is.null(ordered_heatmap)) {
  
  print(ordered_heatmap)
  
  ggsave(
    file.path(output_dir, "GSEA_heatmap.png"),
    ordered_heatmap,
    width = 12,
    height = 14,
    dpi = 300
  )
}

# 12. Visualize shared ORA pathways

ora_shared <- ora_significant %>%
  group_by(term_name) %>%
  summarise(
    n_tissues = n_distinct(tissue),
    .groups = "drop"
  ) %>%
  filter(n_tissues > 1) %>%
  arrange(desc(n_tissues))

# 13. Visualize shared ordered enrichment pathways

ordered_shared <- ordered_significant %>%
  group_by(term_name) %>%
  summarise(
    n_tissues = n_distinct(tissue),
    .groups = "drop"
  ) %>%
  filter(n_tissues > 1) %>%
  arrange(desc(n_tissues))

# 14. Save visualization summaries

write.table(
  ora_shared,
  file.path(output_dir, "ORA_shared_visualisation_summary.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

write.table(
  ordered_shared,
  file.path(output_dir, "GSEA_shared_visualisation_summary.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("\nPathway visualisation completed.\n")
