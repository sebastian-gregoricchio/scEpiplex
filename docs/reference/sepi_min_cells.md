# How many cells does a pseudobulk need?

Asks whether two independent sets of n cells from the same group give
the same profile, for growing n. For each group, mark, bin size and n
(up to half the group), `n_pairs` pairs of non-overlapping n-cell sets
are drawn and summed into pseudobulks, and three metrics are computed:

- **reproducibility**: Pearson correlation between the two pseudobulks
  of log1p(counts / mean counts per bin), over the bins with counts in
  the whole group;

- **recall**: share of the whole group's top `top_frac` bins that are
  also in the top `top_frac` of an n-cell pseudobulk;

- **coverage**: share of bins with at least one count. Shown as context
  only: it measures depth rather than representativeness. Background
  reads raise it for every mark, and a sharp mark such as H3K4me3 never
  covers most of the genome however well it is captured.

## Usage

``` r
sepi_min_cells(
  object,
  group_by,
  marks = NULL,
  n_grid = c(10, 20, 50, 100, 200, 500, 1000, 2000),
  n_pairs = 10,
  bin_sizes = NULL,
  r_min = 0.9,
  top_frac = 0.05,
  seed = 1,
  n_cores = 1,
  BPPARAM = NULL,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object (normally subset to the cells you kept).

- group_by:

  Metadata column with the groups (clusters).

- marks:

  Marks to test; `NULL` for all.

- n_grid:

  Numbers of cells tested.

- n_pairs:

  Pairs drawn per n.

- bin_sizes:

  Extra (coarser) bin sizes in bp, multiples of the native one.

- r_min:

  Median reproducibility a pseudobulk must reach.

- top_frac:

  Share of bins used for the recall.

- seed:

  Seed of the draws (results do not depend on `n_cores`).

- n_cores:

  Number of group x mark x bin size jobs run in parallel (forked
  processes).

- BPPARAM:

  A BiocParallel parameter object; overrides `n_cores`.

- verbose:

  Report the suggestion.

## Value

The object; the draws, the medians, the minimum per mark and per group
are in `sepi_misc(object, "min_cells")`.

## Details

The suggested minimum is the smallest n whose median reproducibility
reaches `r_min`, per mark; for a group, the mark that needs most cells
decides. The answer depends on the bin size, so `bin_sizes` sums bins
into coarser ones and reports each. A group can only be tested up to
half its size: small groups show only the start of the curve.

## See also

[`sepi_plot_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_min_cells.md),
[`sepi_export_bigwigs()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_export_bigwigs.md)

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sim[, sim$true_type == "cell"]
sim <- sepi_min_cells(sim, group_by = "sample", marks = c("H3K4me3", "H3K27me3"),
                      n_grid = c(5, 10, 20, 40), n_pairs = 5)
#> Drawing pseudobulks: 6 group x mark x bin size combinations
#> Smallest number of cells reaching median reproducibility >= 0.9:
#>  group bin_size min_cells    limiting_mark
#>     S1    10000        NA H3K27me3,H3K4me3
#>     S2    10000        NA H3K27me3,H3K4me3
#>     S3    10000        NA H3K27me3,H3K4me3
#>                                    note
#>  not reached within the cells available
#>  not reached within the cells available
#>  not reached within the cells available
sepi_misc(sim, "min_cells")$per_group
#>   group bin_size min_cells    limiting_mark
#> 1    S1    10000        NA H3K27me3,H3K4me3
#> 2    S2    10000        NA H3K27me3,H3K4me3
#> 3    S3    10000        NA H3K27me3,H3K4me3
#>                                     note
#> 1 not reached within the cells available
#> 2 not reached within the cells available
#> 3 not reached within the cells available
```
