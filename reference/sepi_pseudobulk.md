# Pseudobulk counts per group of cells

Sums the bin counts of the cells of each group, per mark.

## Usage

``` r
sepi_pseudobulk(object, group_by, marks = NULL, layer = "counts")
```

## Arguments

- object:

  A Seurat object with one ChromatinAssay per mark.

- group_by:

  Metadata column defining the groups (cells with `NA` are left out).

- marks:

  Marks to sum; `NULL` for all.

- layer:

  Assay layer to sum (`"counts"`).

## Value

A named list, one sparse matrix per mark (bins x groups). Attribute
`groups`: a data.frame with each group's number of cells and total
counts per mark; attribute `group_by`: the column used.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 300, verbose = FALSE)
pb <- sepi_pseudobulk(sim, group_by = "sample")
attr(pb, "groups")
#>   group n_cells total_H3K27ac total_H3K27me3 total_H3K36me3 total_H3K4me1
#> 1    S1      86         23076          23801          23145         11884
#> 2    S2      82         20169          24275          15789         15015
#> 3    S3      82         35217          38535          17942         16689
#>   total_H3K4me3 total_H3K9me3
#> 1         16704         30178
#> 2          7044         27327
#> 3         11917         33727
```
