# The region and mark combinations that define each cluster

Runs
[`Seurat::FindMarkers()`](https://satijalab.org/seurat/reference/FindMarkers.html)
on each mark's assay (TF-IDF data from
[`sepi_lsi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_lsi.md)):
each cluster against all other cells, or `ident_1` against `ident_2`.
The results of all marks are ranked together per cluster, so the table
answers "which regions, in which mark, set this cluster apart".

## Usage

``` r
sepi_find_markers(
  object,
  group_by = NULL,
  ident_1 = NULL,
  ident_2 = NULL,
  marks = NULL,
  test = c("wilcox", "LR"),
  min_pct = 0.05,
  logfc_threshold = 0.25,
  n_cores = 1,
  BPPARAM = NULL,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_lsi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_lsi.md).

- group_by:

  Metadata column with the clusters; `NULL` takes the first cluster
  column of
  [`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md).

- ident_1:

  Cluster(s) to test; `NULL` tests every cluster.

- ident_2:

  Cluster(s) to compare with; `NULL` compares with all other cells.

- marks:

  Marks to test; `NULL` for all marks of the LSI.

- test:

  `"wilcox"` (fast; faster still with the presto package) or `"LR"`
  (logistic regression with the mark's depth as a latent variable, as
  Signac recommends for sparse chromatin data; much slower).

- min_pct:

  Only test regions with counts in at least this share of cells in
  either group.

- logfc_threshold:

  Only test regions with at least this \|log2 fold change\|.

- n_cores:

  Number of marks tested in parallel (forked processes).

- BPPARAM:

  A BiocParallel parameter object; overrides `n_cores`.

- verbose:

  Report progress.

## Value

A list with `markers` (group, mark, region, log2FC, pct_in, pct_out,
p_val, p_adj, direction `"gain"`/`"loss"`, rank within the group) and
`weights` (mean WNN weight of each mark per cluster, when
[`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md)
was run). The column and test are stored as attributes.

## Details

Gains and losses are both kept: losing H3K27me3 can define a cluster as
much as gaining H3K27ac. p-values are adjusted with Benjamini-Hochberg
across all marks and regions of a cluster, so the ranks compare across
marks.

This is a cell-level marker search. It does not replace a
replicate-aware comparison of pseudobulks between conditions.

## See also

[`sepi_plot_markers()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_markers.md)

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
sim <- sim[, sim$qc_pass & sim$true_type == "cell"]
sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
mk <- sepi_find_markers(sim, group_by = "true_state", marks = c("H3K27ac", "H3K4me3"))
#> Testing 3 group(s) in 2 marks
#> For a (much!) faster implementation of the Wilcoxon Rank Sum Test,
#> (default method for FindMarkers) please install the presto package
#> --------------------------------------------
#> install.packages('devtools')
#> devtools::install_github('immunogenomics/presto')
#> --------------------------------------------
#> After installation of presto, Seurat will automatically use the more 
#> efficient implementation (no further action necessary).
#> This message will be shown once per session
head(mk$markers)
#>    group    mark                 region    log2FC pct_in pct_out p_val p_adj
#> 1 state1 H3K4me3 chr1-10720001-10730000 14.709890  0.532   0.000     0     0
#> 2 state1 H3K4me3 chr3-12600001-12610000  6.829570  0.661   0.007     0     0
#> 3 state1 H3K27ac   chr2-6630001-6640000  6.790275  0.774   0.007     0     0
#> 4 state1 H3K4me3 chr2-17460001-17470000  6.582043  0.597   0.007     0     0
#> 5 state1 H3K27ac   chr3-2540001-2550000  5.914286  0.629   0.015     0     0
#> 6 state1 H3K27ac   chr3-1040001-1050000  5.644904  0.565   0.015     0     0
#>   direction rank
#> 1      gain    1
#> 2      gain    2
#> 3      gain    3
#> 4      gain    4
#> 5      gain    5
#> 6      gain    6
```
