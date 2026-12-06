fov_design <- read.csv("results/02_fov_design.csv")
all_cells <- list()
for (fov in fov_design$fov[fov_design$majority == "Tumor"]) {
  cells <- read.csv(paste0("results/02_", fov, "_annotated.csv"))
  spatial <- read.csv(paste0("results/04_", fov, "_spatial.csv"))
  positions <- match(spatial$cell_id, cells$cell_id)
  stopifnot(!anyNA(positions), !anyDuplicated(spatial[c("cell_id", "pathway")]))
  all_cells[[fov]] <- cbind(cells[positions, ], spatial[setdiff(names(spatial), "cell_id")])
}
result <- do.call(rbind, all_cells)
write.csv(result, "results/05_all_cells_Zi.csv", row.names = FALSE)

# Compare IFN-gamma patterns between the two synthetic fields.
selected <- result[result$pathway == "IFNG_RESPONSE", ]
plot_fields <- unique(selected$fov)
palette <- hcl.colors(101, "Blue-Red 3")
breaks <- seq(-max(abs(selected$moran_z)), max(abs(selected$moran_z)), length.out = 102)
grDevices::svg("results/05_ifng_spatial_maps.svg", width = 9, height = 5)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1), oma = c(2, 0, 0, 0))
for (fov in plot_fields) {
  field <- selected[selected$fov == fov, ]
  color_index <- cut(field$moran_z, breaks, include.lowest = TRUE, labels = FALSE)
  plot(field$x_um, field$y_um, pch = 16, col = palette[color_index], asp = 1,
       xlab = "X (µm)", ylab = "Y (µm)", main = paste(fov, unique(field$io_status)))
}
mtext("IFN-gamma local Moran Z | blue: negative | gray: near zero | red: positive",
      side = 1, outer = TRUE, line = 0.2, cex = .85)
dev.off()
