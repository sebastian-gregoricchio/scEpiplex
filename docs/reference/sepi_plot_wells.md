# Depth groups per well

Share of each depth group in each well, per sample. Particular wells
holding most of a low-depth group point to a technical cause.

## Usage

``` r
sepi_plot_wells(object)
```

## Arguments

- object:

  A Seurat object with a `well` column (from
  `sepi_load_epidex(stats = TRUE)`) after
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object with one plot.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sepi_plot_wells(sim)
```
