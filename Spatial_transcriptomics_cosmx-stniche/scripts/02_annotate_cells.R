io_design <- read.csv("results/01_io_design.csv")
fov_design <- io_design
fov_design$tumor_fraction <- NA_real_
fov_design$majority <- NA_character_
for (i in seq_len(nrow(io_design))) {
  fov <- io_design$fov[i]
  cells <- read.csv(paste0("data/", fov, "_metadata.csv"))
  stopifnot(all(cells$fov == fov), !anyDuplicated(cells$cell_id))
  fov_design$tumor_fraction[i] <- mean(cells$compartment == "Tumor")
  fov_design$majority[i] <- ifelse(fov_design$tumor_fraction[i] > .5, "Tumor", "Stroma")
  cells$io_status <- io_design$io_status[i]
  cells$fov_majority <- fov_design$majority[i]
  write.csv(cells, paste0("results/02_", fov, "_annotated.csv"), row.names = FALSE)
}
write.csv(fov_design, "results/02_fov_design.csv", row.names = FALSE)
