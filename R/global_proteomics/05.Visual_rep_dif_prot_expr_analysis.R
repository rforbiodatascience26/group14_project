
# On this script, we will generate volcano plots of the DEP expressed on the diffenent tissues:

# Volcano plots:

volcano_plot_gen(DEP_cortex_results) +
  labs(title = "Cortex - Endurance training vs. control")

volcano_plot_gen(DEP_gastronemius_results) +
  labs(title = "Gastronemius - Endurance training vs. control")

volcano_plot_gen(DEP_heart_results) +
  labs(title = "Heart - Endurance training vs. control")

volcano_plot_gen(DEP_kidney_results) +
  labs(title = "Kidney - Endurance training vs. control")

volcano_plot_gen(DEP_lung_results) +
  labs(title = "Lungs - Endurance training vs. control") 

volcano_plot_gen(DEP_white.a_results)+
  labs(title = "White adipose - Endurance training vs. control")



