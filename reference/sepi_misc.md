# Results stored by scEpiplex in a Seurat object

Thresholds, suggestions, chosen dimensions, min-cells curves and the
like are stored in the object, next to the metadata columns the
functions add.

## Usage

``` r
sepi_misc(object, what = NULL)
```

## Arguments

- object:

  A Seurat object.

- what:

  Name of one stored element: `"epidex"` (where the data were read
  from), `"qc"`, `"lsi"`, `"wnn"`, `"min_cells"`, `"marks"`. `NULL`
  returns everything.

## Value

A list (or `NULL` when `what` was not stored yet).

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 300, verbose = FALSE)
names(sepi_misc(sim))
#> [1] "version" "marks"   "epidex" 
```
