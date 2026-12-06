# Spatial transcriptomics with synthetic CosMx data

This R portfolio project demonstrates spatial niche analysis on two simulated CosMx-style fields of view (FOVs). Each FOV contains 400 cells profiled across 60 genes. Counts, cell centroids, cell-type labels, and immunotherapy (IO) exposure labels are simulated. The simulation creates spatial expression patches so the workflow can be inspected visually.

The demo analyzes **eight immune marker sets** in both FOVs. The example map focuses on one marker set, the **interferon-gamma response (`IFNG_RESPONSE`)**. The results table covers all eight.

[View the interferon-gamma spatial map (PDF)](Rplots.pdf)

## Run the demo

From the project folder in Terminal, run:

```sh
Rscript run_all.R
```

In RStudio, set the working directory to the project folder and enter `source("run_all.R")` in the R console. The runner creates `data/` and `results/` if needed, regenerates the synthetic inputs, and runs the analysis in order. A rerun replaces generated files with matching names.

## What the demo does

| Step | Analysis | Output |
| --- | --- | --- |
| 00 | Simulate gene counts, cell centroids, and metadata for two FOVs | Expression and metadata CSVs in `data/` |
| 01 | Assign fictional IO exposure labels | `results/01_io_design.csv` |
| 02 | Add annotations and summarize tumor and stroma composition by FOV | `results/02_fov_design.csv` and annotated cell tables |
| 03 | Match counts and centroids by cell ID and log-normalize counts | One RDS file containing an R list per FOV |
| 04 | Score eight marker sets, calculate local Moran statistics using six nearest neighbors, and cluster the local Moran Z values | One spatial results CSV per FOV |
| 05 | Join the spatial results to the cell metadata and plot the interferon-gamma response | `results/05_all_cells_Zi.csv` and the spatial map |

The local run saved its plot as `Rplots.pdf` in the project root. The supplied plotting script targets `results/05_ifng_spatial_maps.svg` when its SVG device is available.

### Methods used for the included results

The base R workflow averages gene-wise standardized log-normalized expression across the six genes in each marker set. It computes local Moran statistics using six equally weighted nearest neighbors **within each FOV** and uses **k-means** to form three clusters per marker set and FOV. Positive local Moran Z can reflect similar high or similar low scores in neighboring cells. Read the underlying marker-set score alongside the Z value to distinguish those patterns.

### Optional GSVA and mclust mode

With GSVA (Bioconductor), spdep and mclust (CRAN) installed, run:

```sh
STNICHE_BACKEND=packages Rscript run_all.R
```

This mode uses `GSVA::gsva()`, `spdep::localmoran()`, and `mclust::Mclust()` with two to six candidate clusters. It requires a GSVA version that provides `gsvaParam()`. The included results were generated with the base R workflow. The optional mode still needs an end-to-end run.

## Extension to real CosMx data

The proposed extension uses **RCC4 FOV 7 (IO-exposed)** and **RCC3 FOV 9 (IO-naïve)** from the [public CosMx dataset](https://doi.org/10.5281/zenodo.12730227).

1. **Create or load a Seurat object.** The public dataset supplies `seurat_object.Rds`. When starting from flat CosMx exports, assign unique cell IDs across slides and FOVs, assemble a genes-by-cells count matrix, and align metadata and centroid coordinates to the same IDs.
2. **Select and annotate the FOVs.** Match the design table to the Seurat metadata by slide ID and FOV number to identify the two tumor FOVs and attach their IO labels.
3. **Build one spatialGE STlist per FOV.** Extract raw counts and centroids, verify their cell IDs align, and store the matched data in an STlist. Prepare SCTransform expression for pathway scoring.
4. **Run GSVA, local Moran's Z, and mclust.** Score the selected Hallmark pathways with GSVA. Use a separate six-nearest-neighbor graph for each FOV, compute local Moran's Z, and fit mclust to group cells with similar spatial statistics.
5. **Map and export the results.** Join the spatial statistics and cluster assignments to the cell annotations by cell ID. Plot the values at the original centroids and identify simulated cell-type labels if used.

The two-FOV comparison is descriptive. Estimating an immunotherapy effect would require replication across independent tumors.

## Data and results

- `data/FOV##_exprMat.csv` contains gene counts, with one row per cell.
- `data/FOV##_metadata.csv` contains cell IDs, centroid coordinates in micrometers, tissue compartments, and simulated cell types.
- `data/pathway_markers.csv` defines the eight demo marker sets.
- `results/05_all_cells_Zi.csv` contains 6,400 rows, one per cell and marker set, with the score, local Moran's I and Z, and cluster label.
