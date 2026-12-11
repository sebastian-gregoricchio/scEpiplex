# Min-cells curves

The medians of
[`sepi_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_min_cells.md)
against the number of cells, per mark and group. On the reproducibility
plot, the dashed horizontal line is `r_min` and the dashed vertical
lines are the suggested minimum per group.

## Usage

``` r
sepi_plot_min_cells(
  object,
  metrics = c("reproducibility", "recall", "coverage")
)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_min_cells.md).

- metrics:

  Any of `"reproducibility"`, `"recall"`, `"coverage"`.

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object, one plot per metric.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sim[, sim$true_type == "cell"]
sim <- sepi_min_cells(sim, group_by = "sample", marks = c("H3K4me3", "H3K27me3"),
                      n_grid = c(5, 10, 20, 40), n_pairs = 5, verbose = FALSE)
sepi_plot_min_cells(sim)
#> Ignoring unknown labels:
#> • linetype : "bin size"
#> Ignoring unknown labels:
#> • linetype : "bin size"
#> Ignoring unknown labels:
#> • linetype : "bin size"
```
