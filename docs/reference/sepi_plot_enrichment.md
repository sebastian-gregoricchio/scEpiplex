# Signal enrichment per depth group

For each mark, the share of each barcode's counts in the reference bins
(see
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)),
per depth group and sample. Groups of real cells sit close to the top
group; background sits low.

## Usage

``` r
sepi_plot_enrichment(object)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object, one plot per mark.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sepi_plot_enrichment(sim)
```
