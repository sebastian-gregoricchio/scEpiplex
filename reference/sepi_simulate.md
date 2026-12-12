# Simulate multiplexed histone mark data with a known truth

Simulates single-cell data with several histone marks per cell, as a
Seurat object and, with `outdir`, as an epidex output folder (h5mu,
whitelist, fragment files, `cell_counts` and `readstats` tables) that
[`sepi_load_epidex()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_load_epidex.md)
reads like real output.

## Usage

``` r
sepi_simulate(
  n_samples = 3,
  n_states = 3,
  marks = c("H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3"),
  n_barcodes = 3000,
  chroms = 3,
  chrom_length = 2e+07,
  bin_size = 10000,
  tier_fractions = c(background = 0.4, mid = 0.2, high = 0.4),
  tier_depths = c(background = 120, mid = 500, high = 2500),
  mid_tier = c("cells", "background"),
  doublet_frac = 0.05,
  whitelist_min = 100,
  experiment = "SIM001",
  genome = "toy",
  outdir = NULL,
  seed = 1,
  verbose = TRUE
)
```

## Arguments

- n_samples:

  Number of samples (`S1`, `S2`, ...).

- n_states:

  Number of cell states (`state1`, ...).

- marks:

  Mark names.

- n_barcodes:

  Number of barcodes over all samples.

- chroms:

  Number of chromosomes.

- chrom_length:

  Chromosome length in bp.

- bin_size:

  Bin size in bp.

- tier_fractions:

  Shares of background, mid and high barcodes (doublets are taken from
  the high share).

- tier_depths:

  Typical counts per barcode (all marks) of the three tiers.

- mid_tier:

  `"cells"` or `"background"`: what the mid tier is.

- doublet_frac:

  Share of doublets.

- whitelist_min:

  Barcodes with at least this many counts form the whitelist and the
  returned object (the pipeline's `min_gdna_counts_per_cell`).

- experiment, genome:

  Experiment and genome names used in the files.

- outdir:

  If given, the epidex-style output folder to write.

- seed:

  Random seed.

- verbose:

  Report progress.

## Value

A Seurat object with the whitelist barcodes, the truth columns
`true_tier`, `true_type` (`"background"`, `"cell"`, `"doublet"`) and
`true_state`, the columns `well`, `dup_rate`, `homotone_frac` and
`frac_blacklisted_<mark>`, and (with `outdir`) the folder recorded for
[`sepi_add_epidex_fragments()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_add_epidex_fragments.md).

## Details

**Genome and marks.** `chroms` chromosomes (`chr1`, ...) of
`chrom_length` bp in bins of `bin_size`. Genes (promoter plus body),
enhancers and heterochromatin domains are placed at random. Each cell
state has its own active genes and enhancers, and each mark follows its
usual pattern: H3K4me3 at active promoters; H3K27ac at active promoters
and enhancers; H3K4me1 at enhancers; H3K36me3 over active gene bodies;
H3K27me3 in domains over inactive genes (so it is anti-correlated with
H3K27ac); H3K9me3 in large heterochromatin domains. Other mark names get
random sharp sites.

**Barcodes.** In each sample, barcodes are background (flat profile, few
counts), mid-depth, high-depth, or doublets of two cells.
`mid_tier = "cells"` makes the mid tier real cells with less DNA (the
SCMID-Zwart001 situation); `"background"` makes it background, so the
suggestion should drop it. Each sample has its own mark composition and
mostly one cell state.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600)
#> Simulating 3 cell states x 6 marks over 6000 bins
#> 519 of 600 barcodes with at least 100 counts
table(sim$sample, sim$true_type)
#>     
#>      background cell doublet
#>   S1         62   98       6
#>   S2         48  110      14
#>   S3         62  108      11

dir <- file.path(tempdir(), "sim_example")
sim <- sepi_simulate(n_barcodes = 600, mid_tier = "background", outdir = dir)
#> Simulating 3 cell states x 6 marks over 6000 bins
#> 519 of 600 barcodes with at least 100 counts
#> Writing an epidex-style folder to /tmp/RtmpDrL3jO/sim_example
list.files(dir, recursive = TRUE)
#>  [1] "outs/toy/cells/SIM001.epi.cells.txt"                          
#>  [2] "outs/toy/fragments/SIM001__H3K27ac__all.fragments.tsv.gz"     
#>  [3] "outs/toy/fragments/SIM001__H3K27ac__all.fragments.tsv.gz.tbi" 
#>  [4] "outs/toy/fragments/SIM001__H3K27me3__all.fragments.tsv.gz"    
#>  [5] "outs/toy/fragments/SIM001__H3K27me3__all.fragments.tsv.gz.tbi"
#>  [6] "outs/toy/fragments/SIM001__H3K36me3__all.fragments.tsv.gz"    
#>  [7] "outs/toy/fragments/SIM001__H3K36me3__all.fragments.tsv.gz.tbi"
#>  [8] "outs/toy/fragments/SIM001__H3K4me1__all.fragments.tsv.gz"     
#>  [9] "outs/toy/fragments/SIM001__H3K4me1__all.fragments.tsv.gz.tbi" 
#> [10] "outs/toy/fragments/SIM001__H3K4me3__all.fragments.tsv.gz"     
#> [11] "outs/toy/fragments/SIM001__H3K4me3__all.fragments.tsv.gz.tbi" 
#> [12] "outs/toy/fragments/SIM001__H3K9me3__all.fragments.tsv.gz"     
#> [13] "outs/toy/fragments/SIM001__H3K9me3__all.fragments.tsv.gz.tbi" 
#> [14] "outs/toy/h5mu/SIM001__all.h5mu"                               
#> [15] "statistics/SIM001__gDNA__toy.readstats.csv"                   
#> [16] "statistics/cells/toy/SIM001.cell_counts.tsv.gz"               
```
