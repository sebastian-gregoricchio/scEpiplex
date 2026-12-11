# Does depth still drive the clusters?

After clustering, a cluster made mostly of cells from the lower depth
groups of their sample points to a depth signal left in the embedding
(an LSI component that follows depth, or a depth group that is not cells
after all).

## Usage

``` r
sepi_check_mixing(
  object,
  cluster_col,
  depth_col = "qc_depth_group",
  group_by = NULL,
  max_frac = 0.8,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
  and clustering.

- cluster_col:

  Metadata column with the clusters (e.g. `"wnn_res.0.5"`).

- depth_col:

  Metadata column with the depth groups.

- group_by:

  Column the depth groups were computed in; `NULL` takes the one given
  to
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).

- max_frac:

  Flag clusters in which more than this share of cells is not from the
  top depth group of its sample.

- verbose:

  Report the flagged clusters.

## Value

A list: `summary` (cells per cluster, share not from the top depth
group, flag) and `proportions` (cluster x depth group shares).

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sepi_check_mixing(sim, cluster_col = "true_type")$summary
#> Cluster(s) made mostly of lower-depth cells: background. Depth may still drive the embedding: check sepi_plot_depth_cor() and the kept groups.
#>      cluster   n frac_not_top flagged
#> 1 background 172        1.000    TRUE
#> 2       cell 316        0.383   FALSE
#> 3    doublet  31        0.000   FALSE
```
