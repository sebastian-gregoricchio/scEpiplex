# Normalised coverage tracks per group of cells

Writes one bigWig file per group and mark from the fragment files
attached to the marks' assays (see
[`sepi_add_epidex_fragments()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_add_epidex_fragments.md)
or the `fragments` argument of
[`sepi_create()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_create.md)).
The signal is the pile-up of whole fragments, averaged in bins of
`bin_size` bp; the files are read one chromosome at a time through their
tabix index, so memory stays bounded. Only cells in the object are used:
subset it after quality control first.

## Usage

``` r
sepi_export_bigwigs(
  object,
  group_by,
  outdir,
  marks = NULL,
  bin_size = 50,
  normalization = c("cpm_mark", "cpm_all", "per_cell"),
  chrom_sizes = NULL,
  blacklist = NULL,
  min_cells = NULL,
  n_cores = 1,
  BPPARAM = NULL,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object with fragment files attached.

- group_by:

  Metadata column with the groups (clusters, samples...).

- outdir:

  Folder for the files; they are written to
  `<outdir>/<group_by>/<group>__<mark>.bw`.

- marks:

  Marks to export; `NULL` for all with fragment files.

- bin_size:

  Bin size of the tracks in bp.

- normalization:

  `"cpm_mark"`, `"cpm_all"` or `"per_cell"`.

- chrom_sizes:

  Chromosome lengths: a two-column file (chromosome, length) or a named
  vector. `NULL` uses the last fragment end of each chromosome, with a
  warning.

- blacklist:

  Regions set to zero: a GRanges object or a BED file, e.g.
  [`Signac::blacklist_hg38_unified`](https://stuartlab.org/signac/reference/blacklist_hg38_unified.html).

- min_cells:

  Groups with fewer cells are skipped. `NULL` uses the largest per-group
  minimum from
  [`sepi_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_min_cells.md)
  when it was run on the same column, otherwise 50.

- n_cores:

  Number of marks written in parallel (forked processes).

- BPPARAM:

  A BiocParallel parameter object; overrides `n_cores`.

- verbose:

  Report progress.

## Value

Invisibly, a data.frame of the files written (group, mark, file, cells,
fragments, scale factor).

## Details

Normalisations:

- `"cpm_mark"`: divided by the group's fragments in that mark, x 1e6;

- `"cpm_all"`: divided by the group's fragments in all marks together, x
  1e6. This keeps differences in mark composition between groups (e.g. a
  cluster with a larger share of H3K27ac). The fragment files are read
  twice;

- `"per_cell"`: divided by the number of cells: the average signal per
  cell.

Writing bigWig files relies on rtracklayer, whose bigWig support does
not work on Windows; use Linux or macOS for this step.

Fragments are counted once per line. Chromosome names of the fragment
files, `chrom_sizes` and `blacklist` are converted to the object's style
(`chr1` or `1`) when they differ.

## Examples

``` r
# rtracklayer's bigWig support does not work on Windows
if (.Platform$OS.type != "windows") {
  dir <- file.path(tempdir(), "sim_bw")
  sim <- sepi_simulate(n_barcodes = 300, outdir = dir, verbose = FALSE)
  sim <- sepi_add_epidex_fragments(sim, verbose = FALSE)
  files <- sepi_export_bigwigs(sim[, sim$true_type == "cell"], group_by = "sample",
                               outdir = file.path(tempdir(), "tracks"), marks = "H3K27ac",
                               bin_size = 1000, min_cells = 5,
                               chrom_sizes = c(chr1 = 20e6, chr2 = 20e6, chr3 = 20e6))
  files
}
#> Writing 3 group(s) x 1 mark(s) to /tmp/RtmpDAyYDp/tracks/sample
#> Warning: replacing previous import ‘BiocGenerics::detail’ by ‘Biostrings::detail’ when loading ‘GenomicAlignments’
#> Warning: replacing previous import ‘BiocGenerics::detail’ by ‘Biostrings::detail’ when loading ‘cigarillo’
#>   group    mark                                         file n_cells
#> 1    S1 H3K27ac /tmp/RtmpDAyYDp/tracks/sample/S1__H3K27ac.bw      50
#> 2    S2 H3K27ac /tmp/RtmpDAyYDp/tracks/sample/S2__H3K27ac.bw      48
#> 3    S3 H3K27ac /tmp/RtmpDAyYDp/tracks/sample/S3__H3K27ac.bw      53
#>   n_fragments    scale
#> 1       17164 58.26148
#> 2       17488 57.18207
#> 3       24241 41.25242
```
