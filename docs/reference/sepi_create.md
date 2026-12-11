# Build a scEpiplex object from count matrices

Builds one Seurat object with one Signac `ChromatinAssay` per mark from
a list of bins x cells count matrices.
[`sepi_load_epidex()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_load_epidex.md)
and
[`sepi_simulate()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_simulate.md)
both use it, and it is the way in for data from other assays (MulTI-Tag,
nano-CUT&Tag, multi-CUT&Tag and the like).

## Usage

``` r
sepi_create(
  counts,
  sample = NULL,
  metadata = NULL,
  fragments = NULL,
  project = "scEpiplex",
  drop_contigs = "_",
  verbose = TRUE
)
```

## Arguments

- counts:

  Named list of count matrices, one per mark (the names become the assay
  names). Rows are bins named `chrom:start-end` (0-based start, as in
  AnnData files) or `chrom-start-end` (1-based start, as in Signac);
  columns are cells. Any matrix class that converts to a sparse matrix
  works.

- sample:

  Sample of each cell: a vector named by cell, an unnamed vector in the
  order of the union of the cell names, or one value for all cells.
  `NULL` takes the second field of cell names of the form
  `<experiment>|<sample>|<barcode>`.

- metadata:

  Optional data.frame of extra cell metadata, with cell names as row
  names.

- fragments:

  Optional named list, mark -\> paths of fragment files (bgzipped and
  tabix-indexed; a missing `.tbi` index is written). The cell barcodes
  in the files must be the cell names of the object.

- project:

  Project name of the Seurat object.

- drop_contigs:

  Regular expression; bins on contigs whose name matches are dropped.
  The default `"_"` drops contigs such as `chrUn_KI270302v1`, whose
  underscores Seurat would rewrite. `NULL` keeps every contig.

- verbose:

  Report progress.

## Value

A Seurat object, with the marks recorded in
`sepi_misc(object, "marks")`.

## Details

Every assay gets the same cells in the same order (zero counts where a
cell has none for a mark). Bins without counts in any cell are dropped,
which also removes blacklisted bins.

## Examples

``` r
set.seed(1)
bins <- paste0("chr1:", seq(0, 99e4, by = 1e4), "-", seq(1e4, 1e6, by = 1e4))
cells <- paste0("EXP|S", rep(1:2, each = 20), "|", 1:40)
mk <- function() {
  Matrix::rsparsematrix(length(bins), length(cells), density = 0.2,
                        rand.x = function(n) rpois(n, 3) + 1,
                        dimnames = list(bins, cells))
}
obj <- sepi_create(list(H3K27ac = mk(), H3K27me3 = mk()))
#>   H3K27ac
#> Error: unexpected region names, e.g. 'chr1:90000-1e+05' (expected 'chrom:start-end' or 'chrom-start-end').
table(obj$sample)
#> Error: object 'obj' not found
```
