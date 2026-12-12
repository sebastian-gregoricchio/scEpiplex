# Quality control: depth groups and a suggested cell call

Finds the depth groups of each sample and suggests which ones hold
cells. It never removes barcodes: it adds metadata columns and stores a
suggestion that you accept or change with
[`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md).

## Usage

``` r
sepi_qc(
  object,
  group_by = "sample",
  method = c("density", "gmm"),
  min_mode_frac = 0.02,
  bw_adjust = 0.6,
  valley_ratio = 0.9,
  top_frac = 0.05,
  mad_k = 3,
  marks = NULL,
  seed = 1,
  n_cores = 1,
  BPPARAM = NULL,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object with one ChromatinAssay per mark.

- group_by:

  Metadata column whose values get their own thresholds (normally
  `"sample"`).

- method:

  `"density"` or `"gmm"` (needs the mclust package).

- min_mode_frac:

  Smallest share of a sample's barcodes a depth group may hold.

- bw_adjust:

  Bandwidth multiplier of the density estimate (`method = "density"`).
  Below 1 the density follows the data more closely, so close peaks
  (background and shallow cells) are separated; a peak split in two is
  harmless, since both halves get the same enrichment and the same
  suggestion.

- valley_ratio:

  A valley separates two groups only when its density is at most this
  fraction of the lower neighbouring peak (`method = "density"`). Higher
  values accept shallower valleys (0.9: the valley must be at least a
  tenth below the lower peak).

- top_frac:

  Share of bins used as the reference for the enrichment.

- mad_k:

  Number of MADs above the median for the `tail` cut.

- marks:

  Marks to use; `NULL` for all.

- seed:

  Seed for the random halves of the top group.

- n_cores:

  Number of marks scored in parallel (forked processes).

- BPPARAM:

  A BiocParallel parameter object; overrides `n_cores`.

- verbose:

  Print the suggestion.

## Value

The object with the metadata columns `nCount_total`, `qc_depth_group`,
`qc_suggested`, `qc_frac_<mark>` (share of the cell's counts) and
`qc_enrich_<mark>`. The cuts (log10), tail cuts, enrichment table and
the suggestion with its reasons are in `sepi_misc(object, "qc")`. With
`method = "density"` it also holds `valleys` (one row per valley:
sample, counts, ratio, kept, reason) and `density` (per sample, the
density curve, its peaks and valleys, used by
[`sepi_plot_depth()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_depth.md)).

## Details

**Depth groups.** Per value of `group_by` (sample), on log10 of the
counts summed over marks:

- `method = "density"`: cuts at the minima of a kernel density estimate
  between its peaks (the valleys). A valley becomes a cut when its
  density is at most `valley_ratio` times the lower of its two
  neighbouring peaks and each side holds at least `min_mode_frac` of the
  barcodes. Otherwise it is dropped and the two groups are merged;
  valleys are dropped one at a time, the shallowest first. Every valley,
  with its counts, ratio and whether (and why) it was dropped, is
  printed and stored, and
  [`sepi_plot_depth()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_depth.md)
  draws them on the density curve. A dropped valley between two clear
  peaks (e.g. a background peak cut short by the pipeline's whitelist)
  can be used as a manual cut in
  [`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md),
  or `valley_ratio` raised.

- `method = "gmm"`: a Gaussian mixture (mclust, 1 to 5 components chosen
  by BIC); cuts where the most probable component changes.

Groups are named by rank, `d1` (lowest) to `dK`. Barcodes above median +
`mad_k` x MAD of log10 counts of the highest suggested depth group form
the group `tail` (clumps, and doublets with the most counts). The cut is
computed on one depth group: over several groups the spread would put it
far above the cells. Doublets within the spread of single cells are not
found by depth.

**Enrichment.** For each mark, a barcode's share of counts in the top
`top_frac` bins of the pseudobulk of the sample's highest-depth group. A
real cell, even a shallow one, puts a large share of its reads in those
bins; a background barcode spreads them. The reference bins are
cross-fitted: the top group is split into random halves, bins defined on
one half score the other half, so the top group does not score itself.

**Suggestion.** Per sample, group and mark, the median enrichment is
scaled from 0 (lowest group) to 1 (highest group). A group is suggested
when its scaled enrichment is at least 0.5 in the majority of marks.
With one depth group only, everything is suggested, with a warning.

## See also

[`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md),
[`sepi_plot_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_qc.md)

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim)
#> Scoring enrichment for 6 marks
#> Valleys of the depth density (counts summed over marks). ratio = density at the valley / lower neighbouring peak; a valley is a cut when ratio <= valley_ratio (0.9) and both sides hold >= min_mode_frac (0.02) of the barcodes:
#>  group counts ratio      reason
#>     S1    355  0.90        kept
#>     S1    954  0.74        kept
#>     S2    379  0.98 too shallow
#>     S2   1053  0.60        kept
#>     S3    243  0.85        kept
#>     S3    870  0.38        kept
#> Depth groups, barcodes, suggestion and scaled enrichment per mark:
#>  group depth_group  n suggested H3K27ac H3K27me3 H3K36me3 H3K4me1 H3K4me3
#>     S1          d1 71     FALSE    0.00     0.00     0.00    0.00    0.00
#>     S1          d2 28      TRUE    0.97     0.93     1.14    0.99    0.95
#>     S1          d3 67      TRUE    1.00     1.00     1.00    1.00    1.00
#>     S2          d1 91     FALSE    0.00     0.00     0.00    0.00    0.00
#>     S2          d2 81      TRUE    1.00     1.00     1.00    1.00    1.00
#>     S3          d1 53     FALSE    0.00     0.00     0.00    0.00    0.00
#>     S3          d2 50      TRUE    0.93     0.93     0.77    0.85    0.92
#>     S3          d3 78      TRUE    1.00     1.00     1.00    1.00    1.00
#>  H3K9me3
#>     0.00
#>     0.93
#>     1.00
#>     0.00
#>     1.00
#>     0.00
#>     0.95
#>     1.00
#> Next: sepi_select_cells(object, keep = ...), e.g. keep = "suggested" or keep = c("d2", "d3").
table(sim$qc_depth_group, sim$true_type)
#>       
#>        background cell doublet
#>   d1          162   53       0
#>   d2           10  135      14
#>   d3            0  128      17
#>   tail          0    0       0
```
