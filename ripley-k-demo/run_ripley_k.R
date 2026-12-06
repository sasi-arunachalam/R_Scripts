# Run from this folder. Install spatstat.geom and spatstat.explore first.
library(spatstat.geom)
library(spatstat.explore)

cells <- read.csv("synthetic_cells.csv")
cd8 <- "CD8 T cell"
m2 <- "M2 macrophage (CD163)"
window <- owin(xrange = c(0, 1000), yrange = c(0, 1000))
points <- ppp(x = cells$x, y = cells$y, window = window,
              marks = factor(cells$lasso_final))

set.seed(123)
cross_k <- envelope(
  points, fun = Kcross, i = cd8, j = m2,
  correction = "border", r = seq(0, 250, by = 5),
  nsim = 199, nrank = 5, simulate = expression(rlabel(points)),
  global = FALSE, verbose = FALSE
)

png("ripley_k.png", width = 1440, height = 864, res = 180)
curves <- as.data.frame(cross_k)
plot(curves$r, curves$obs, type = "n",
     ylim = c(0, max(curves$hi)), main = "CD8 T cells and M2 macrophages",
     xlab = "Distance (µm)", ylab = "Cross-K (µm²)")
polygon(c(curves$r, rev(curves$r)), c(curves$lo, rev(curves$hi)),
        col = "#cedbe6", border = NA)
lines(curves$r, curves$obs, lty = 3, lwd = 3, col = "#993d31")
legend("topleft", c("Observed cross-K", "95% pointwise random-label envelope"),
       lty = c(3, 1), lwd = c(3, 8), col = c("#993d31", "#cedbe6"), bty = "n")
dev.off()
