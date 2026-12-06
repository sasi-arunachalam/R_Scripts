# Ripley's cross-K on synthetic cell coordinates

This example follows the border-corrected cross-K and random-labeling approach in `simplerripleyK.R`. The two labels are `CD8 T cell` and `M2 macrophage (CD163)`. There are 200 synthetic cells of each type in a 1,000 × 1,000 µm observation window. Each region is enriched for one cell type and contains some cells of the other type.

![Cross-K for CD8 T cells and M2 macrophages](ripley_k.png)

The envelope is pointwise and comes from 199 permutations of cell labels at fixed locations. The dotted observed curve falls below the lower envelope from 25 to 250 µm in the included plot, reflecting the separation built into the simulation. This comparison is descriptive and illustrates spatial separation relative to random labeling.

The included plot was generated in Python using the same border correction and permutation design. To regenerate it with spatstat, install `spatstat.geom` and `spatstat.explore` and run `Rscript run_ripley_k.R` from this folder. Permutations will differ across implementations.
