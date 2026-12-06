fov_design <- read.csv("results/02_fov_design.csv")
for (fov in fov_design$fov[fov_design$majority == "Tumor"]) {
  cells <- read.csv(paste0("results/02_", fov, "_annotated.csv"))
  expression <- read.csv(paste0("data/", fov, "_exprMat.csv"))
  stopifnot(all(expression$fov == fov), !anyDuplicated(expression$cell_id),
            setequal(expression$cell_id, cells$cell_id))
  # Align both tables by ID before making a genes-by-cells matrix.
  expression <- expression[match(cells$cell_id, expression$cell_id), ]
  counts <- t(as.matrix(expression[, -(1:2)]))
  colnames(counts) <- cells$cell_id
  stopifnot(all(colSums(counts) > 0), all(is.finite(cells$x_um)),
            all(is.finite(cells$y_um)))
  normalized <- log1p(sweep(counts, 2, colSums(counts), "/") * 10000)
  saveRDS(list(cells = cells, counts = counts, normalized = normalized),
          paste0("results/03_", fov, ".rds"))
}
