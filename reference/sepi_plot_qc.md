# All quality-control plots

Depth histograms, mark composition, enrichment per mark, per-cell
statistics and depth groups per well, as far as they are available.

## Usage

``` r
sepi_plot_qc(object, ncol = 2)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).

- ncol:

  Number of columns of the combined layout.

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
p <- sepi_plot_qc(sim)
names(p)
#>  [1] "depth_S1"            "depth_S2"            "depth_S3"           
#>  [4] "composition"         "enrichment_H3K27ac"  "enrichment_H3K27me3"
#>  [7] "enrichment_H3K36me3" "enrichment_H3K4me1"  "enrichment_H3K4me3" 
#> [10] "enrichment_H3K9me3"  "blacklisted"         "dup_rate"           
#> [13] "homotone_frac"       "wells"              
```
