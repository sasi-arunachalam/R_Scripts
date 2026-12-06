# Treatment labels identify the two fictional FOVs.
io_design <- data.frame(fov = c("FOV01", "FOV02"),
                        io_status = c("IO-naive", "IO-exposed"))
write.csv(io_design, "results/01_io_design.csv", row.names = FALSE)
