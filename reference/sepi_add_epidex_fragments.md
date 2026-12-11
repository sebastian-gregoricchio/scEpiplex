# Attach epidex fragment files to the marks' assays

Attaches each mark's fragment files to its assay, one Signac `Fragment`
object per file. Works with `split_outputs: true` (one file per sample
and mark, `<experiment>__<sample>__<mark>__<mode>.fragments.tsv.gz`) and
`false` (one file per mark,
`<experiment>__<mark>__<mode>.fragments.tsv.gz`). Calling it again
replaces the files instead of adding them twice.

## Usage

``` r
sepi_add_epidex_fragments(
  object,
  outdir = NULL,
  genome = NULL,
  experiment = NULL,
  mode = NULL,
  marks = NULL,
  make_index = FALSE,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object made by
  [`sepi_load_epidex()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_load_epidex.md).

- outdir:

  The output folder holding `outs/<genome>/fragments/`. `NULL` uses the
  original output folder found at loading: for a folder moved by
  `move_results.sh` that is the folder named in `MOVED.txt`, since the
  fragment files are not moved.

- genome, experiment, mode:

  As in the pipeline's configuration; `NULL` takes the values used at
  loading.

- marks:

  Marks to attach; `NULL` for all.

- make_index:

  Write missing `.tbi` indexes with
  [`Rsamtools::indexTabix()`](https://rdrr.io/pkg/Rsamtools/man/indexTabix.html).

- verbose:

  Report progress.

## Value

The object with fragment files attached.

## Details

Signac needs a `.tbi` index next to each file; epidex writes `.csi`
unless `fragment_index` is `tbi`. `make_index = TRUE` writes the missing
`.tbi` files.

## Examples

``` r
dir <- file.path(tempdir(), "sim_frag")
sim <- sepi_simulate(n_barcodes = 300, outdir = dir, verbose = FALSE)
sim <- sepi_add_epidex_fragments(sim)
#>   H3K27ac: 1 fragment file(s)
#>   H3K27me3: 1 fragment file(s)
#>   H3K36me3: 1 fragment file(s)
#>   H3K4me1: 1 fragment file(s)
#>   H3K4me3: 1 fragment file(s)
#>   H3K9me3: 1 fragment file(s)
length(Signac::Fragments(sim[["H3K27ac"]]))
#> [1] 1
```
