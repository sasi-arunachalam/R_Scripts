fov_design <- read.csv("results/02_fov_design.csv")
markers <- read.csv("data/pathway_markers.csv")
pathways <- split(markers$gene, markers$pathway)

# Set STNICHE_BACKEND=packages to use GSVA, spdep and mclust.
backend <- Sys.getenv("STNICHE_BACKEND", "base")
stopifnot(backend %in% c("base", "packages"))
if (backend == "packages") {
  stopifnot(requireNamespace("GSVA", quietly = TRUE),
            requireNamespace("spdep", quietly = TRUE),
            requireNamespace("mclust", quietly = TRUE))
}

for (fov in fov_design$fov[fov_design$majority == "Tumor"]) {
  fov_data <- readRDS(paste0("results/03_", fov, ".rds"))
  cells <- fov_data$cells
  xy <- as.matrix(cells[, c("x_um", "y_um")])
  distances <- as.matrix(dist(xy))
  diag(distances) <- Inf
  neighbors <- apply(distances, 1, order)[1:6, , drop = FALSE]
  expression <- fov_data$normalized

  if (backend == "packages") {
    parameters <- GSVA::gsvaParam(expression, pathways)
    scores <- GSVA::gsva(parameters, verbose = FALSE)
    knn <- spdep::knn2nb(spdep::knearneigh(xy, k = 6))
    weights <- spdep::nb2listw(knn, style = "W")
  } else {
    # Average standardized expression across each pathway's marker genes.
    standardized <- t(scale(t(expression)))
    scores <- t(vapply(pathways, function(genes) {
      colMeans(standardized[genes, , drop = FALSE])
    }, numeric(nrow(cells))))
  }
  stopifnot(identical(colnames(expression), cells$cell_id))
  if (backend == "packages") stopifnot(identical(colnames(scores), cells$cell_id))
  spatial_results <- list()
  for (pathway in names(pathways)) {
    score <- scores[pathway, ]
    if (backend == "packages") {
      local <- spdep::localmoran(score, weights)
      moran_i <- local[, "Ii"]
      moran_z <- local[, "Z.Ii"]
      niche <- mclust::Mclust(matrix(moran_z, ncol = 1), G = 2:6,
                               verbose = FALSE)$classification
    } else {
      # Conditional null for six equally weighted nearest neighbors.
      centered <- score - mean(score)
      n <- length(score)
      lag <- colMeans(matrix(centered[neighbors], nrow = 6))
      population_mean <- -centered / (n - 1)
      population_variance <- (sum(centered^2) - centered^2) / (n - 1) -
        population_mean^2
      lag_sd <- sqrt(population_variance * (n - 7) / (6 * (n - 2)))
      moran_i <- centered * lag / mean(centered^2)
      moran_z <- sign(centered) * (lag - population_mean) / lag_sd
      # Three groups keep the package-free example easy to reproduce.
      fit <- kmeans(matrix(moran_z, ncol = 1), centers = 3, nstart = 20)
      niche <- match(fit$cluster, order(as.vector(fit$centers)))
    }
    spatial_results[[pathway]] <- data.frame(
      cell_id = cells$cell_id, pathway, score, moran_i, moran_z, niche,
      backend, row.names = NULL
    )
  }
  write.csv(do.call(rbind, spatial_results),
            paste0("results/04_", fov, "_spatial.csv"), row.names = FALSE)
}
