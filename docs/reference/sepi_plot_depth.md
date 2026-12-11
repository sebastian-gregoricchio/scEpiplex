# Counts per barcode, with depth groups and cuts

One histogram per sample of the counts summed over marks (log scale),
coloured by depth group. Suggested cuts from
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
are dashed lines, cuts applied by
[`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md)
solid lines.

## Usage

``` r
sepi_plot_depth(object, bins = 80)
```

## Arguments

- object:

  A Seurat object (after
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
  for groups and cuts).

- bins:

  Number of histogram bins.

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object, one plot per sample.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sepi_plot_depth(sim)
```
