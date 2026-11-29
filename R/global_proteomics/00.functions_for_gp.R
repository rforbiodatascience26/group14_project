

# Functions that will be needed to run the global proteomics analyisis:
library(ggplot2)
library(tidyverse)

# Function 1: processed counts dataframe cleaner:

pcdf_cleaner <- function(processed_expression_df) {
  
  clean_expression_df <- processed_expression_df |> 
    
    # Step 1: Eliminate all Contaminant proteins from the df
    filter(!str_detect(protein_id, "Contaminant")) |> 
    
    # Step 2: Select columns of interest
    select(-protein_id,                     # We will keep entrez_ID as the identifier
           - gene_symbol, 
           - redundant_ids,
           -organism_name,
           -is_contaminant,
           -num_peptides,
           -percent_coverage,
           -protein_score) |> 
    
    # Step 3: Pivot longer Based on protein - Sample
    pivot_longer(
      cols = !starts_with("entrez"),
      names_to = "vial_label",
      values_to= "expression",
      values_drop_na = TRUE) |> 
    
    # Step 4: Add information of the sample
    inner_join(clean_metadata_table, by = "vial_label") 
    # Has to be an inner join, because the processed expression has samples taken 
    # at other moments beside 8 weeks, and the metadata has all the possible samples
    # we are interested in, (control or endurance exercise at 8 weeks).
  
  return(clean_expression_df)
}


# Function 2: Differential protein expression analyzer:

diff_prot_expr_calc <- function(clean_expr_df) {
  
  diff_prot_expr_df <- clean_expr_df |> 
    group_by(entrez_id) |> 
    nest(.key = "data") |> 
    ungroup() |> 
    mutate(
      model_object = map(
        .x = data,
        .f = possibly(
          ~ lm(formula = expression ~ condition + sex + batch, data = .x),
          otherwise = NULL
        )
      ),
      coef_condition = map_dbl(
        .x = model_object,
        .f = ~ {
          if (is.null(.x)) return(NA_real_)
          cf <- coef(.x)
          idx <- grep("^condition", names(cf))
          if (length(idx) == 0) return(NA_real_)
          unname(cf[idx[1]])
        }
      ),
      p_value = map_dbl(
        .x = model_object,
        .f = ~ {
          if (is.null(.x)) return(NA_real_)
          mat <- summary(.x)$coefficients
          idx <- grep("^condition", rownames(mat))
          if (length(idx) == 0) return(NA_real_)
          unname(mat[idx[1], "Pr(>|t|)"])
        }
      ),
      padj = p.adjust(p_value, method = "BH")
    ) |> 
    select(entrez_id, coef_condition, p_value, padj)
  
  return(diff_prot_expr_df)
}

# Function 3: to represent volcano plots:

volcano_plot_gen <- function(diffexpr_table){
  
  diffexpr_table <- diffexpr_table |> 
    mutate(diffexpressed = case_when(
      coef_condition >= 0.2 & padj < 0.05 ~ "UP",
      coef_condition <= -0.2 & padj < 0.05 ~ "DOWN",
      padj>0.05 ~ "NOT SIGNIFICANT",
      TRUE ~ "EQUAL")) |> 
    filter(padj!='NA') # eliminated rows with NA as padj
  
  volcano <- ggplot(data=diffexpr_table, aes(x=coef_condition, 
                                             y= -log10(padj),
                                             color= diffexpressed )) + 
    geom_point(alpha = 0.5) + 
    geom_hline(yintercept = -log10(0.05), col = "black", linetype = "dashed") +
    geom_vline(xintercept = -0.2, col = "lightsteelblue4", linetype = "dashed") +
    geom_vline(xintercept = 0.2, col = "lightsteelblue4", linetype = "dashed") +
    coord_cartesian(xlim = c(-1.5, 1.5), ylim=c(0,4)) + 
    
    labs(color = "Expression significance") + 
    xlab("Log2FC")+
    
    theme_classic() +
    
    theme(
      legend.text = element_text(size = 9),
      legend.title = element_text(size = 9),
      legend.key.size = unit(0.6, "lines")) +
    
    scale_color_manual(values = c(
      "UP" = "green",          
      "DOWN" = "salmon",       
      "NOT SIGNIFICANT" = "grey",
      "EQUAL" = "purple"), 
      
      labels= c("UP" = "Upregulation", 
                 "DOWN" = "Downregulation",  
                 "NOT SIGNIFICANT" = "not significant", 
                 "EQUAL" = "too small change"))
  return(volcano)
}







