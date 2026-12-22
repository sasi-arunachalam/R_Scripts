# 0. SETUP ---------------------------------------------------------------
# Install these packages once if they are missing.
packages <- c("Seurat", "dplyr", "ggplot2", "patchwork")
missing <- packages[!vapply(packages, requireNamespace, logical(1),
                            quietly = TRUE)]
if (length(missing)) install.packages(missing)
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
getwd()
set.seed(42)
print(packageVersion("Seurat"))
# All data, plots and results will be saved in this folder.
# Set the working directory

# All data, plots and results will be saved in this folder
project_dir <- getwd()
dir.create(project_dir, recursive = TRUE, showWarnings = FALSE)
# Create the output directory for figures and analysis results
out <- file.path(project_dir, "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# Verify directory paths
print(project_dir)
print(out)
# 1. DOWNLOAD AND LOAD THE PUBLIC DATA -----------------------------------
# This archive contains a sparse gene-by-cell UMI count matrix,
# gene names and cell barcodes from the 10x Cell Ranger workflow.
url <- paste0("https://cf.10xgenomics.com/samples/cell/pbmc3k/",
              "pbmc3k_filtered_gene_bc_matrices.tar.gz")
archive <- file.path(project_dir, "pbmc3k_filtered_gene_bc_matrices.tar.gz")
matrix_dir <- file.path(project_dir, "filtered_gene_bc_matrices", "hg19")
if (!file.exists(file.path(matrix_dir, "matrix.mtx"))) {
  if (!file.exists(archive)) {
    options(timeout = max(300, getOption("timeout")))
    download.file(url, destfile = archive, mode = "wb")
  }
  untar(archive, exdir = project_dir)
}
stopifnot(dir.exists(matrix_dir))
# Read10X returns the sparse raw UMI counts: genes = rows, cells = columns.
counts <- Read10X(data.dir = matrix_dir)
dim(counts)
print(counts[c("CD3D", "TCL1A", "MS4A1"), 1:10])
# A Seurat object combines the expression matrix with cell metadata,
# QC measurements, reductions, graphs, cluster labels and other results.
# Keep genes detected in >=3 cells and cells with >=200 detected genes.
pbmc <- CreateSeuratObject(counts = counts, project = "PBMC3K",
                           min.cells = 3, min.features = 200)
print(pbmc)
# The official tutorial reports 13,714 retained genes and 2,700 cells.
# Sparse matrices store nonzero values efficiently; no need to densify.
print(object.size(counts))
# 2. QUALITY CONTROL ----------------------------------------------------
# nFeature_RNA: number of genes detected in each cell.
# nCount_RNA: total UMI counts per cell.
# percent.mt: fraction of detected counts from mitochondrial genes (percent).
# Human mitochondrial gene symbols typically start with MT-.
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
head(pbmc[[]])
# Violin plots reveal distributions and unusually low/high measurements.
p_qc <- VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                ncol = 3)
print(p_qc)
ggsave(file.path(out, "01_QC_before.png"), p_qc, width = 10, height = 4)
# Inspect relationships between sequencing depth and gene counts / mt counts.
p_scatter <- FeatureScatter(pbmc, "nCount_RNA", "percent.mt") +
             FeatureScatter(pbmc, "nCount_RNA", "nFeature_RNA")
print(p_scatter)
ggsave(file.path(out, "02_QC_scatter.png"), p_scatter, width = 10, height = 4)
# 3. FILTER LOW-QUALITY CELLS ---------------------------------------------
# Few genes can suggest low RNA capture; very high counts may be doublets.
# High mitochondrial fraction may suggest damaged/stressed cells.
# These cutoffs are specific to this teaching dataset, not universal rules.
n_before <- ncol(pbmc)
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 &
                            nFeature_RNA < 2500 & percent.mt < 5)
cat("Cells before:", n_before, "after:", ncol(pbmc), "\n")
# Tutorial example: 2,638 cells remain after filtering.
p_after <- VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                   ncol = 3)
print(p_after)
ggsave(file.path(out, "03_QC_after.png"), p_after, width = 10, height = 4)
# 4. NORMALIZE EXPRESSION -------------------------------------------------
# Divide each gene count by the cell's total count, multiply by 10,000,
# then apply log1p. This adjusts for differences in library size.
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize",
                      scale.factor = 10000)
# 5. SELECT HIGHLY VARIABLE GENES ----------------------------------------
# Identify genes with unexpectedly high variability relative to mean
# expression. These genes help capture meaningful differences among cells.
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
top_var <- head(VariableFeatures(pbmc), 10)
print(top_var)
p_var <- VariableFeaturePlot(pbmc)
p_var <- LabelPoints(p_var, points = top_var, repel = TRUE)
print(p_var)
ggsave(file.path(out, "04_variable_genes.png"), p_var, width = 8, height = 5)
# 6. SCALE EXPRESSION ----------------------------------------------------
# Center and standardize each gene across cells before PCA.
# Scale all retained genes here because the dataset is small and we will
# later display marker heatmaps. For very large datasets, scale only HVGs
# initially and add marker genes if needed.
pbmc <- ScaleData(pbmc, features = rownames(pbmc))
# 7. PRINCIPAL COMPONENT ANALYSIS ----------------------------------------
# PCA compresses the 2,000 variable genes into a low-dimensional space.
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc), seed.use = 42)
print(pbmc[["pca"]], dims = 1:5, nfeatures = 5)
print(VizDimLoadings(pbmc, dims = 1:2, reduction = "pca"))
print(DimPlot(pbmc, reduction = "pca") + NoLegend())
DimHeatmap(pbmc, dims = 1, cells = 500, balanced = TRUE)
# 8. CHOOSE THE NUMBER OF PRINCIPAL COMPONENTS ---------------------------
# Look for where the incremental variance explained begins leveling off.
# This PBMC example uses 10 PCs; other datasets may require more.
p_elbow <- ElbowPlot(pbmc, ndims = 30)
print(p_elbow)
ggsave(file.path(out, "05_PCA_elbow.png"), p_elbow, width = 6, height = 4)
pcs <- 1:10
# 9. CONSTRUCT THE GRAPH AND CLUSTER CELLS --------------------------------
# FindNeighbors constructs a graph of similar cells in PCA space.
# FindClusters partitions the graph; resolution controls granularity.
pbmc <- FindNeighbors(pbmc, dims = pcs)
pbmc <- FindClusters(pbmc, resolution = 0.5, random.seed = 42)
print(table(Idents(pbmc)))
# Keep numeric IDs before assigning biological labels later.
pbmc$cluster_id <- as.character(Idents(pbmc))
# 10. UMAP VISUALIZATION -------------------------------------------------
# UMAP is a 2D visualization of transcriptional similarities.
# It is not the clustering algorithm and cannot establish lineage alone.
pbmc <- RunUMAP(pbmc, dims = pcs, seed.use = 42)
p_umap <- DimPlot(pbmc, reduction = "umap", label = TRUE)
print(p_umap)
ggsave(file.path(out, "06_UMAP_clusters.png"), p_umap, width = 7, height = 5)
saveRDS(pbmc, file.path(out, "pbmc_clustered.rds"))
# 11. DISCOVER CLUSTER MARKERS --------------------------------------------
# Compare the expression of one numerical cluster against the remainder.
# This example selects the first available cluster rather than assuming
# that numeric IDs always match the tutorial.
first_cluster <- levels(Idents(pbmc))[1]
one_cluster <- FindMarkers(pbmc, ident.1 = first_cluster)
head(one_cluster)
write.csv(one_cluster, file.path(out, "markers_example_cluster.csv"))
# Optional pairwise comparison matching the tutorial (if clusters exist):
if (all(c("0", "3", "5") %in% levels(Idents(pbmc)))) {
  cmp <- FindMarkers(pbmc, ident.1 = "5", ident.2 = c("0", "3"))
  print(head(cmp))
}
# Find positive markers for every cluster versus all other cells.
# These are exploratory cell-level tests, not independent donor tests.
markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25,
                          logfc.threshold = 0.25)
write.csv(markers, file.path(out, "07_all_cluster_markers.csv"),
          row.names = FALSE)
# avg_log2FC: expression change; pct.1/pct.2: fraction of expressing cells;
# p_val_adj: adjusted p-value. Consider all of these when choosing markers.
# Select the top 10 positive markers by effect size for each cluster.
top_markers <- markers %>%
  filter(avg_log2FC > 1) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>%
  ungroup()
print(top_markers)
write.csv(top_markers, file.path(out, "08_top_cluster_markers.csv"),
          row.names = FALSE)
# 12. VISUALIZE CANONICAL IMMUNE MARKERS ----------------------------------
# The same gene may be expressed in several cell types; interpret panels
# collectively, along with the newly identified cluster-specific markers.
panel <- c("CD3D", "CD3E", "IL7R", "CCR7", "S100A4", "CD8A",
           "MS4A1", "CD79A", "CD14", "LYZ", "FCGR3A", "MS4A7",
           "GNLY", "NKG7", "FCER1A", "CST3", "PPBP")
panel <- intersect(panel, rownames(pbmc))
p_dot <- DotPlot(pbmc, features = panel) + RotatedAxis()
print(p_dot)
ggsave(file.path(out, "09_marker_dotplot.png"), p_dot, width = 12, height = 6)
# FeaturePlot overlays expression of individual genes on the UMAP.
p_features <- FeaturePlot(pbmc, features = c("MS4A1", "GNLY", "CD3E",
    "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A"), ncol = 3)
print(p_features)
ggsave(file.path(out, "10_marker_featureplots.png"), p_features,
       width = 12, height = 11)
# Violin plots compare gene expression across the identified clusters.
print(VlnPlot(pbmc, features = c("MS4A1", "CD79A")))
print(VlnPlot(pbmc, features = c("NKG7", "PF4"), layer = "counts",
              log = TRUE))
# Heatmap of the most informative discovered markers.
if (nrow(top_markers) > 0) {
  p_heat <- DoHeatmap(pbmc, features = unique(top_markers$gene)) + NoLegend()
  ggsave(file.path(out, "11_marker_heatmap.png"), p_heat,
         width = 12, height = 12)
  print(p_heat)
}
# 13. ASSIGN BIOLOGICAL CELL IDENTITIES -----------------------------------
# The tutorial reports the following labels for its particular run.
# IMPORTANT: numeric cluster IDs can change with Seurat version, seed and
# parameters. Review the dot plot and the marker table BEFORE accepting
# or editing this mapping. Matching cluster numbers alone proves nothing.
tutorial_labels <- c(
  "0" = "Naive CD4 T", "1" = "CD14+ Mono", "2" = "Memory CD4 T",
  "3" = "B", "4" = "CD8 T", "5" = "FCGR3A+ Mono", "6" = "NK",
  "7" = "DC", "8" = "Platelet"
)
print(tutorial_labels)
# Set to TRUE only after checking the marker expression in your run.
annotation_verified <- TRUE
# If numbers differ, edit the named mapping above first.
if (annotation_verified) {
  stopifnot(setequal(levels(Idents(pbmc)), names(tutorial_labels)))
  pbmc <- RenameIdents(pbmc, tutorial_labels)
  pbmc$cell_type <- as.character(Idents(pbmc))
  p_annot <- DimPlot(pbmc, reduction = "umap", label = TRUE, pt.size = 0.5)
  print(p_annot)
  ggsave(file.path(out, "12_UMAP_annotated.png"), p_annot,
         width = 10, height = 6)
  print(table(pbmc$cell_type))
}
# 14. OPTIONAL EXTENSION: GENE SIGNATURE SCORING --------------------------
# This is an extra exercise for Dan's project, beyond the PBMC tutorial.
# Example cytotoxic program: not uniquely specific to a cell type.
cyto <- intersect(c("NKG7", "GNLY", "GZMB", "PRF1"), rownames(pbmc))
if (length(cyto) >= 2) {
  pbmc <- AddModuleScore(pbmc, features = list(cyto),
                         name = "Cytotoxic", seed = 42)
  p_score <- FeaturePlot(pbmc, features = "Cytotoxic1")
  print(p_score)
  print(VlnPlot(pbmc, features = "Cytotoxic1"))
  ggsave(file.path(out, "13_cytotoxic_signature.png"), p_score,
         width = 7, height = 5)
}
# 15. SAVE RESULTS AND SOFTWARE VERSIONS ----------------------------------
# Save the final object, per-cell metadata and exact software environment.
saveRDS(pbmc, file.path(out, "pbmc_final.rds"))
write.csv(pbmc[[]], file.path(out, "14_cell_metadata.csv"))
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
cat("Results saved in:", out, "\n")

# Compare the predefined cytotoxic score across annotated cell types.
if ("cell_type" %in% colnames(pbmc[[]]) && "Cytotoxic1" %in% colnames(pbmc[[]])) {
  p <- VlnPlot(pbmc, features = "Cytotoxic1", group.by = "cell_type", pt.size = 0) +
    NoLegend() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(out, "15_Cytotoxic_by_cell_type.png"), p, width = 11, height = 6, dpi = 300, bg = "white")
}
