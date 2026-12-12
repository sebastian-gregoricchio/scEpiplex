# Load epidex output into a Seurat object

Reads the pipeline's h5mu file (all marks, all samples) and the cell
whitelist with rhdf5, without Python, and returns one Seurat object with
one Signac `ChromatinAssay` per mark. With `stats = TRUE` it also adds
per-cell statistics from epidex's statistics files.

## Usage

``` r
sepi_load_epidex(
  outdir,
  genome,
  experiment,
  mode = "all",
  marks = NULL,
  cells = "whitelist",
  min_counts = NULL,
  exclude_samples = NULL,
  drop_contigs = "_",
  stats = TRUE,
  source_dir = NULL,
  readstats = NULL,
  n_cores = 1,
  BPPARAM = NULL,
  verbose = TRUE
)
```

## Arguments

- outdir:

  The pipeline's output folder, or the destination of `move_results.sh`.

- genome:

  `genome.name` in the pipeline's configuration (e.g. `"hg38"`).

- experiment:

  The experiment name (e.g. `"SCMID-Zwart001"`).

- mode:

  `"all"` or `"homotone"`, as in the file names.

- marks:

  Marks to load; `NULL` for all marks in the h5mu.

- cells:

  `"whitelist"` (the pipeline's cell call), `"all"` (every barcode,
  large) or a character vector of cell names.

- min_counts:

  With `cells = "all"`: keep the barcodes whose counts summed over the
  loaded marks reach this number. Barcodes are chosen from the
  `cell_counts` table when present, before the matrices are read. Useful
  to see the whole background peak below the whitelist cutoff.

- exclude_samples:

  Samples whose cells are dropped before the matrices are read (e.g.
  `"toRemove"`).

- drop_contigs:

  Regular expression; bins on matching contigs are dropped (see
  [`sepi_create()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_create.md)).
  `NULL` keeps every contig.

- stats:

  Add the per-cell statistics described above.

- source_dir:

  The original output folder, holding `statistics/*.readstats.csv` and
  the fragment files. `NULL`: from `MOVED.txt`, otherwise `outdir`.

- readstats:

  Path of the `readstats.csv` file; overrides the lookup.

- n_cores:

  Number of marks read in parallel (forked processes; each holds one
  mark's matrix in memory).

- BPPARAM:

  A BiocParallel parameter object; overrides `n_cores`.

- verbose:

  Report progress.

## Value

A Seurat object with `sample` and `experiment` metadata columns, and the
folders, genome, experiment, mode, bin size and marks in
`sepi_misc(object, "epidex")`.

## Details

**Folders moved by `move_results.sh`.** That script moves the bin-size
dependent outputs (matrices, whitelist, `statistics/cells/`, ...) and
leaves `statistics/*.readstats.csv`, the BAMs and the fragment files in
the original folder. It writes `MOVED.txt` with a `from:` line naming
that folder. When `outdir` holds `MOVED.txt`, the read statistics are
looked up in the folder it names, which is also stored for
[`sepi_add_epidex_fragments()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_add_epidex_fragments.md).
`readstats` and `source_dir` override it (needed when the original
folder was renamed or moved again).

**Statistics added with `stats = TRUE`**, as metadata columns:

- `frac_blacklisted_<mark>`: share of the cell's reads of that mark that
  fell in blacklisted regions
  (`statistics/cells/<genome>/*.cell_counts.tsv.gz`).

- `dup_rate`: 1 - unique / valid reads, summed over the cell's rows of
  `statistics/*.readstats.csv`.

- `homotone_frac`: share of valid reads whose two ends carry the same
  mark.

- `well`: the cell's well (`"mixed"` if it has several).

## Examples

``` r
dir <- file.path(tempdir(), "sim_load")
sim <- sepi_simulate(n_barcodes = 300, outdir = dir, verbose = FALSE)
obj <- sepi_load_epidex(dir, genome = "toy", experiment = "SIM001")
#> Cell counts from /tmp/RtmpDrL3jO/sim_load/statistics/cells/toy
#> 250 cells, 6 marks
#>   H3K27ac
#>   H3K27me3
#>   H3K36me3
#>   H3K4me1
#>   H3K4me3
#>   H3K9me3
#> Read statistics from /tmp/RtmpDrL3jO/sim_load/statistics/SIM001__gDNA__toy.readstats.csv
#> Bin size 10000; fragments from /tmp/RtmpDrL3jO/sim_load
head(obj[[]])
#>                     orig.ident nCount_H3K27ac nFeature_H3K27ac nCount_H3K27me3
#> SIM001|S1|408328743     SIM001            152              142             136
#> SIM001|S1|536173970     SIM001           1562              966            1593
#> SIM001|S1|661015543     SIM001            479              388             525
#> SIM001|S1|135452250     SIM001             86               83              74
#> SIM001|S1|232334057     SIM001            538              411             563
#> SIM001|S1|588390175     SIM001            238              203             268
#>                     nFeature_H3K27me3 nCount_H3K36me3 nFeature_H3K36me3
#> SIM001|S1|408328743               132             152               149
#> SIM001|S1|536173970              1291            1599              1341
#> SIM001|S1|661015543               485             469               440
#> SIM001|S1|135452250                72              86                86
#> SIM001|S1|232334057               520             571               519
#> SIM001|S1|588390175               261             267               258
#>                     nCount_H3K4me1 nFeature_H3K4me1 nCount_H3K4me3
#> SIM001|S1|408328743             90               87             96
#> SIM001|S1|536173970            777              639           1112
#> SIM001|S1|661015543            254              234            368
#> SIM001|S1|135452250             40               40             61
#> SIM001|S1|232334057            300              271            411
#> SIM001|S1|588390175            102               94            182
#>                     nFeature_H3K4me3 nCount_H3K9me3 nFeature_H3K9me3 sample
#> SIM001|S1|408328743               86            178              173     S1
#> SIM001|S1|536173970              756           1972             1471     S1
#> SIM001|S1|661015543              293            597              552     S1
#> SIM001|S1|135452250               57             99               99     S1
#> SIM001|S1|232334057              335            703              633     S1
#> SIM001|S1|588390175              156            314              295     S1
#>                     experiment frac_blacklisted_H3K27ac
#> SIM001|S1|408328743     SIM001              0.019354839
#> SIM001|S1|536173970     SIM001              0.010766308
#> SIM001|S1|661015543     SIM001              0.010330579
#> SIM001|S1|135452250     SIM001              0.000000000
#> SIM001|S1|232334057     SIM001              0.009208103
#> SIM001|S1|588390175     SIM001              0.004184100
#>                     frac_blacklisted_H3K27me3 frac_blacklisted_H3K36me3
#> SIM001|S1|408328743               0.021582734               0.006535948
#> SIM001|S1|536173970               0.010559006               0.008064516
#> SIM001|S1|661015543               0.013157895               0.016771488
#> SIM001|S1|135452250               0.013333333               0.011494253
#> SIM001|S1|232334057               0.008802817               0.008680556
#> SIM001|S1|588390175               0.007407407               0.007434944
#>                     frac_blacklisted_H3K4me1 frac_blacklisted_H3K4me3
#> SIM001|S1|408328743              0.010989011              0.010309278
#> SIM001|S1|536173970              0.006393862              0.007142857
#> SIM001|S1|661015543              0.007812500              0.005405405
#> SIM001|S1|135452250              0.047619048              0.000000000
#> SIM001|S1|232334057              0.000000000              0.012019231
#> SIM001|S1|588390175              0.009708738              0.010869565
#>                     frac_blacklisted_H3K9me3  dup_rate homotone_frac well
#> SIM001|S1|408328743              0.011111111 0.2617080     0.7961433   D1
#> SIM001|S1|536173970              0.009542943 0.2042306     0.8103639   F1
#> SIM001|S1|661015543              0.014851485 0.1285206     0.8520557   B1
#> SIM001|S1|135452250              0.010000000 0.1026157     0.9034205   H1
#> SIM001|S1|232334057              0.012640449 0.3373416     0.8990767   D1
#> SIM001|S1|588390175              0.006329114 0.2267343     0.4207558   D1
```
