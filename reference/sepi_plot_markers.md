# Dot plot of the top markers per cluster

For the top `top_n` region x mark pairs of each cluster from
[`sepi_find_markers()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_find_markers.md):
the share of cells with counts (dot size) and the scaled mean TF-IDF
signal (colour) in every cluster.

## Usage

``` r
sepi_plot_markers(
  object,
  markers,
  top_n = 5,
  direction = c("gain", "loss", "both")
)
```

## Arguments

- object:

  The Seurat object the markers were computed on.

- markers:

  The result of
  [`sepi_find_markers()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_find_markers.md).

- top_n:

  Number of pairs per cluster.

- direction:

  `"gain"`, `"loss"` or `"both"`.

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object with one plot.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
sim <- sim[, sim$qc_pass & sim$true_type == "cell"]
sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
mk <- sepi_find_markers(sim, group_by = "true_state", marks = c("H3K27ac", "H3K4me3"),
                        verbose = FALSE)
sepi_plot_markers(sim, mk, top_n = 3)
```
