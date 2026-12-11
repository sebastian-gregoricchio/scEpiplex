# Weight of each mark per cluster

The per-cell weights of
[`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md):
how much each mark contributes to a cell's neighbours, per cluster.

## Usage

``` r
sepi_plot_mark_weights(object, group_by = NULL)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md).

- group_by:

  Metadata column with the clusters; `NULL` takes the first cluster
  column of
  [`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md).

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object with one plot.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
sim <- sim[, sim$qc_pass]
sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
sim <- sepi_wnn(sim, verbose = FALSE)
sepi_plot_mark_weights(sim)
```
