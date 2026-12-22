# Single-cell RNA-seq analysis of human PBMCs

**Sasi Arunachalam, PhD**

An exploratory analysis of the public 10x Genomics PBMC3K dataset using R and Seurat. The objective is to identify immune cell populations from single-cell expression profiles and characterize a predefined cytotoxic transcriptional program.

## Dataset and workflow

The input contains 32,738 genes and 2,700 cell barcodes from a single donor. Following feature and cell filtering, 2,638 cells (97.7%) and 13,714 genes were retained.

| Step | Approach |
| --- | --- |
| Quality control | Detected genes, UMI counts and mitochondrial fraction; retain cells with >200 and <2,500 detected genes and <5% mitochondrial counts |
| Normalization | LogNormalize, scale factor 10,000 |
| Feature selection | 2,000 highly variable genes (VST) |
| Dimensionality reduction | Scaling and PCA; first 10 PCs |
| Clustering | Neighbor graph and graph-based clustering, resolution 0.5 |
| Visualization | UMAP |
| Marker discovery | Wilcoxon-based cluster-versus-rest comparisons; top 10 positive markers per cluster by log2 fold change |
| Annotation | Canonical immune markers and cluster-enriched genes |
| Signature scoring | AddModuleScore using NKG7, GNLY, GZMB and PRF1 |

## Results

Nine transcriptional clusters were identified. Marker expression supported the following provisional annotations:

| Cluster | Cell identity | Representative markers |
| --- | --- | --- |
| 0 | Naive-like CD4 T | CCR7, TCF7 |
| 1 | CD14+ monocytes | CD14, S100A8 |
| 2 | Memory-like CD4 T | IL7R, CD40LG |
| 3 | B cells | MS4A1, CD79A |
| 4 | CD8 T | CD8A, GZMK |
| 5 | FCGR3A+ monocytes | FCGR3A, MS4A7 |
| 6 | NK cells | GNLY, GZMB |
| 7 | Dendritic cells | FCER1A, CD1C |
| 8 | Platelets | PPBP, GP9 |

![Annotated UMAP](results/12_UMAP_annotated.png)

### Cytotoxic transcriptional program

NK cells showed the highest cytotoxic module scores, while CD8 T cells displayed substantial heterogeneity. Most other populations showed lower scores. This illustrates functional transcriptional variation within and across cell types; the score is not a direct measurement of cytotoxic activity or a validated state classifier.

![Cytotoxic signature scores](results/15_Cytotoxic_by_cell_type.png)

Additional QC plots, marker visualizations and the [top cluster marker table](results/08_top_cluster_markers.csv) are available in `results/`. The [six-slide presentation](PBMC3K_Six_Slide_Final.pptx) summarizes the analysis.

## Reproducing the analysis

The recorded environment used R 4.4.2 and Seurat 5.3.0, with dplyr, ggplot2 and patchwork. Run the included `PBMC3K_Seurat_Analysis.R` from this directory in RStudio or with `Rscript PBMC3K_Seurat_Analysis.R`. The script was reconstructed from the recorded analysis commands and has not been rerun here. It downloads the public count matrix and writes results locally. Review marker evidence before accepting cluster labels in a new run; cluster numbering can change.

## Limitations and future directions

This is a single-donor exploratory tutorial analysis. Dedicated doublet detection, multi-donor integration, formal cell-state classification, donor-aware differential expression, de novo signature discovery and independent cohort validation remain future work. Cell-level marker tests do not establish donor-level reproducibility.

## References

- [Seurat PBMC3K tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial)
- [10x Genomics public count matrix](https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz)
