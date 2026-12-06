# Create CosMx-style teaching inputs without reading any study files.
set.seed(481)
fovs <- sprintf("FOV%02d", 1:2)
markers <- list(
  COMPLEMENT = c("C1QA", "C1QB", "C1QC", "C3", "CFB", "C5AR1"),
  IFNA_RESPONSE = c("IFI6", "IFIT1", "IFIT3", "ISG15", "MX1", "OAS1"),
  IFNG_RESPONSE = c("CXCL9", "CXCL10", "GBP1", "GBP5", "IRF1", "STAT1"),
  IL2_STAT5 = c("IL2RA", "SOCS2", "CISH", "BCL2", "PIM1", "IL2RB"),
  IL6_JAK_STAT3 = c("IL6ST", "STAT3", "SOCS3", "OSMR", "JAK1", "IL6R"),
  INFLAMMATORY_RESPONSE = c("IL1B", "CCL2", "CXCL8", "NFKB1", "ICAM1", "IL1R1"),
  TGF_BETA = c("TGFB1", "TGFBR1", "SMAD3", "SMAD7", "SERPINE1", "TGFBI"),
  TNFA_NFKB = c("NFKBIA", "TNFAIP3", "RELB", "JUNB", "TRAF1", "BIRC3")
)
background <- c("ACTB", "GAPDH", "RPLP0", "PPIA", "B2M", "HPRT1",
                "EPCAM", "KRT8", "CD3D", "CD8A", "CD68", "COL1A1")
genes <- c(unlist(markers, use.names = FALSE), background)
gene_sets <- stack(markers)
names(gene_sets) <- c("gene", "pathway")
write.csv(gene_sets, "data/pathway_markers.csv", row.names = FALSE)

for (field in seq_along(fovs)) {
  fov <- fovs[field]
  grid <- expand.grid(x = seq(0, 475, by = 25), y = seq(0, 475, by = 25))
  n <- nrow(grid)
  x <- grid$x + runif(n, -5, 5)
  y <- grid$y + runif(n, -5, 5)
  # Smooth expression patches at different locations in each FOV.
  center_x <- c(100, 125, 345, 330, 240, 130, 290, 365)
  center_y <- c(110, 335, 315, 110, 245, 200, 360, 180)
  if (field == 2) center_x <- 475 - center_x
  distance <- sqrt((x - center_x[3])^2 + (y - center_y[3])^2)
  cell_type <- sample(c("Tumor", "CD8 T", "Macrophage", "Fibroblast"), n, TRUE,
                      c(.53, .18, .17, .12))
  cell_type[distance < 100 & runif(n) < .65] <- "CD8 T"
  compartment <- ifelse(x < 350 + 8 * sin(y / 65), "Tumor", "Stroma")
  cell_id <- sprintf("%s_C%03d", fov, seq_len(n))
  depth <- rlnorm(n, 0, .3)
  mu <- outer(depth, runif(length(genes), .7, 7))
  for (j in seq_along(markers)) {
    patch <- exp(-((x - center_x[j])^2 + (y - center_y[j])^2) / (2 * 65^2))
    cols <- match(markers[[j]], genes)
    mu[, cols] <- mu[, cols] * (1 + (3 + field / 2) * patch)
  }
  for (pair in list(c("Tumor", "EPCAM"), c("CD8 T", "CD8A"),
                    c("Macrophage", "CD68"), c("Fibroblast", "COL1A1"))) {
    mu[cell_type == pair[1], pair[2] == genes] <-
      5 * mu[cell_type == pair[1], pair[2] == genes]
  }
  counts <- matrix(rnbinom(length(mu), mu = as.vector(mu), size = 7), nrow = n)
  colnames(counts) <- genes
  cells <- data.frame(fov, cell_id, x_um = x, y_um = y, compartment, cell_type)
  write.csv(cells, paste0("data/", fov, "_metadata.csv"), row.names = FALSE)
  write.csv(data.frame(fov, cell_id, counts), paste0("data/", fov, "_exprMat.csv"),
            row.names = FALSE)
}
