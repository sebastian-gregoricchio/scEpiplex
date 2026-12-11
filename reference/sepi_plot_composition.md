# Mark composition per depth group

Share of each barcode's counts in each mark, per depth group and sample.
Groups that are smaller copies of the top group (same composition)
behave like whole nuclei with less DNA; differences between samples that
hold in every group are properties of the samples.

## Usage

``` r
sepi_plot_composition(object)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object with one plot.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sepi_plot_composition(sim)
```
