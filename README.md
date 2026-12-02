
# Project Contributors

| Student ID | Name | GitHub username |
|---|---|---|
| s263518 | Marta Taboada Ramírez | [s263518] |
| s263503 | Lukas Beržinis | [TheBrch] |
| s263508 | Amanda Espinas Novau | [mandy-sat] |
| s263509 | Mireia Rivas Bermúdez | [Mire1403] |
| s251157 | Carla Ruedas | [carlaruedas] |

# Multi-tissue Proteomic Adaptations to Endurance Exercise Training

## Project Overview

This project investigates the molecular adaptations associated with endurance exercise training across multiple tissues, using proteomics data from the Molecular Transducers of Physical Activity Consortium (MoTrPAC).

The study compares control and endurance-training groups after eight weeks of training in seven rat tissues: cortex, gastrocnemius, heart, kidney, liver, lung and white adipose tissue.

Three complementary proteomic datasets are analysed:

- **Global proteomics:** to investigate changes in protein abundance.
- **Phosphoproteomics:** to identify changes in protein phosphorylation.
- **Acetylproteomics:** to investigate changes in protein acetylation.

By integrating these three molecular layers, the project aims to characterize both shared and tissue-specific molecular responses to endurance exercise.

## Research Question

How does endurance exercise training affect protein abundance and post-translational modifications across different tissues, and to what extent are these molecular responses shared or tissue-specific?

## Data Description and Retrieval

The data used in this project were obtained from the [MoTrPAC Data Hub](https://motrpac-data.org/).

To retrieve the datasets used in this analysis, the following selection criteria were applied:

- **Study:** Endurance Training in Young Adult Rats
- **Collection:** Rn7 Quant-ID c2.0 & Phenotype c4.0
- **Tissues:** Cortex, gastrocnemius, heart, kidney, lung, liver and white adipose tissue.
- **Omics:** Proteomics Untargeted
- **Assay:** Global Proteomics, Acetylproteomics and Phosphoproteomics

The selected datasets include proteomic measurements from control and endurance-training animals across the seven tissues.

Raw data are not included in this GitHub repository. They must be downloaded from the MoTrPAC Data Hub using the selection criteria described above.

## Project Organisation

The repository is organised into the following directories:

- `data/`: Contains the data used in the project, including processed datasets. Raw data are not stored in the repository.
- `R/`: Contains the R scripts and Quarto documents used for data preparation, statistical analysis and visualisation.
- `results/`: Contains the outputs generated throughout the analysis, including figures and tables.
- `doc/`: Contains the project documentation and final presentation.

## Reproducibility

All data processing, statistical analyses and visualisations were performed using R.

The main R packages used include:

- `tidyverse`
- `here`
- `gprofiler2`

To reproduce the project:

1. Clone this GitHub repository.
2. Download the required raw datasets from the MoTrPAC Data Hub.
3. Place the downloaded files in the appropriate directories.
4. Open the project in RStudio using the `.Rproj` file.
5. Run the analysis documents and scripts in the intended order.

## Presentation

The final presentation follows the IMRAD structure, covering the project background, materials and methods, results and discussion.

[(https://raw.githack.com/rforbiodatascience26/group14_project/main/doc/presentation.html)]

## Declaration of AI Use

ChatGPT (OpenAI) was used as a supplementary tool for conceptual clarification, coding troubleshooting and language improvement during the project.

AI suggestions were reviewed by the group, which remained responsible for the analyses and interpretation of the results.
