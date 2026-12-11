# Per-cell statistics from the pipeline

Blacklisted fraction per mark, duplication rate and homotone fraction
(see
[`sepi_load_epidex()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_load_epidex.md)),
per depth group and sample. Diagnostics only: they are not part of the
suggestion of
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).

## Usage

``` r
sepi_plot_cell_stats(object)
```

## Arguments

- object:

  A Seurat object loaded with `stats = TRUE`.

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object with the plots for the statistics present.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sepi_plot_cell_stats(sim)
```
