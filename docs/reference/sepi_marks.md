# Marks of an object

The marks are the assays of class `ChromatinAssay`, in the order they
were loaded.

## Usage

``` r
sepi_marks(object)
```

## Arguments

- object:

  A Seurat object with one Signac `ChromatinAssay` per mark.

## Value

Character vector of mark (assay) names.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 300, verbose = FALSE)
sepi_marks(sim)
#> [1] "H3K27ac"  "H3K27me3" "H3K36me3" "H3K4me1"  "H3K4me3"  "H3K9me3" 
```
