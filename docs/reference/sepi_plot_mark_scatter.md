# Counts of two marks per barcode

Scatter plot of two marks' counts per barcode (log scales). Barcodes low
in every mark lie on the diagonal; a cloud off the diagonal points to
cells with a different mark composition.

## Usage

``` r
sepi_plot_mark_scatter(
  object,
  x = NULL,
  y = NULL,
  colour_by = "sample",
  pt_size = 0.4
)
```

## Arguments

- object:

  A Seurat object.

- x, y:

  Marks on the x and y axes; `NULL` takes the first and last mark.

- colour_by:

  Metadata column for the colours.

- pt_size:

  Point size.

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object with one plot.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sepi_plot_mark_scatter(sim, x = "H3K27ac", y = "H3K9me3")
```
