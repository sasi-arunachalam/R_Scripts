# Spatial proteomics analysis in R

This portfolio example uses 120 fictional patients to show how image-derived immune cell counts can be linked to clinical outcomes. All rows were simulated from scratch. The data include example associations to demonstrate the workflow and support no clinical conclusions.

## Run the analysis

From the repository root, install the packages once in R.

```r
install.packages(c("tidyverse", "glmmTMB", "survival"))
```

Open `analysis.Rmd` in RStudio to read or run the analysis section by section. To knit it to HTML, also install `rmarkdown`. To run the same analysis as a script, use the following command from the project folder.

```sh
Rscript analysis.R
```

The script saves `results/phenotype_results.csv` with beta-binomial odds ratios, Wald 95% confidence intervals, and OS and RFS log-rank p-values for all 12 phenotypes. It applies Benjamini–Hochberg correction across phenotypes separately for each contrast and survival endpoint and saves one two-panel Kaplan–Meier PNG per phenotype.

## Input files

| File | Columns and interpretation |
| --- | --- |
| `data/mock_clinical_master.csv` | One row per patient. Includes a synthetic ID, sex, age at diagnosis, localized or metastatic presentation, and days from diagnosis to first recurrence, death, and last follow-up. Death and recurrence status are coded 1 for observed and 0 otherwise. Unobserved events have blank times. |
| `data/mock_immune_abundance.csv` | One row per patient and phenotype. Includes the same ID, phenotype label, phenotype-positive count, and total scored cells across tumor regions. |

## Analysis choices

- **Immune abundance** compares each phenotype's positive count with the remaining scored cells in a beta-binomial regression. The model reports primary (localized) versus metastatic presentation and male versus female. Both estimates come from the same model with presentation, age, and sex. In this synthetic cohort, primary is the display label for localized presentation at diagnosis. The beta-binomial accounts for extra variability in patient-level proportions.
- **Overall survival** uses death from any cause as the event and last follow-up for censoring.
- **Recurrence-free survival** uses the first observed recurrence or death as the event and last follow-up for censoring. Recurrence and death times are recorded only when observed during follow-up.
- Both survival analyses use Kaplan–Meier curves and an unadjusted log-rank test. The high group is at or above the cohort median for that phenotype's fraction. The split is an illustrative grouping. A continuous fraction in a Cox model would preserve more information for an inferential analysis.

## Phenotype panel

The 12 labels are listed below. Broad gates can include their subtypes, so positive counts should not be summed across rows. Each model uses the total scored cell count for its own denominator.

- T cell (CD3e+)
- Helper T (CD3e+CD4+CD8-)
- Cytotoxic T (CD3e+CD8+)
- Regulatory T (CD3e+CD4+FOXP3+CD39+)
- NK cell (CD3e-CD56+)
- B cell (CD20+)
- Dendritic cell (CD11c+HLA-DR+CD3e-CD20-CD68low)
- Neutrophil (CD66+MPO+)
- M-MDSC (CD11b+CD14+HLA-DRlow)
- M1 macrophage (CD68+iNOS+CD163low)
- M2 macrophage (CD68+CD163+CD206+)
- Pan-macrophage (CD68+)

## Figures

| Output | What it shows |
| --- | --- |
| `abundance_heatmap.png` | Clustered observed percentages, with phenotypes in rows, patients in columns, and a presentation/sex annotation. |
| `spearman_correlation.png` | Pairwise rank correlations across patients. Broad gates can overlap their subtypes, which can contribute to correlation. |
| `immune_landscape.png` | Abundance distributions across patients. |
| `disease_abundance.png`, `sex_abundance.png` | Observed percentages by presentation and sex for all 12 phenotypes. |
| `mmdsc_primary_metastatic.png` | Focused boxplot and individual patient points for M-MDSCs. |
| `beta_binomial_forest.png` | Estimated odds ratios and Wald intervals for both contrasts. |
| `*_kaplan_meier.png` | Overall and recurrence-free survival curves for each phenotype. |

The included example outputs were generated on the synthetic inputs using Python numerical and plotting libraries. Running `Rscript analysis.R` regenerates the same analyses with R graphics and may give slightly different results from numerical optimization.
