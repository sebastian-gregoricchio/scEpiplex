# UMAP plots

One plot per reduction and metadata column, with short axis arrows
instead of numbered axes. Discrete columns use fixed colours (samples,
depth groups); numeric columns a viridis scale.

## Usage

``` r
sepi_plot_umap(
  object,
  reduction = "wnn.umap",
  group_by = "sample",
  pt_size = 0.5,
  label = FALSE,
  shuffle = TRUE,
  seed = 1
)
```

## Arguments

- object:

  A Seurat object with UMAP reductions.

- reduction:

  One or more reductions: `"wnn.umap"` (see
  [`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md))
  or `"umap_<mark>"` (see
  [`sepi_umap_marks()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_umap_marks.md)).

- group_by:

  One or more metadata columns for the colours.

- pt_size:

  Point size.

- label:

  Write the group names at their centres (discrete columns).

- shuffle:

  Draw the cells in random order, so no group hides another.

- seed:

  Seed of the shuffle.

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object named `<reduction>__<column>`.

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
sepi_plot_umap(sim, group_by = c("sample", "true_state", "wnn_res.0.5"))
```
