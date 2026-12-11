# Depth groups per cluster

Stacked shares of the depth groups in each cluster, with a dashed line
at `max_frac`: a cluster made mostly of lower-depth cells points to
depth left in the embedding (see
[`sepi_check_mixing()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_check_mixing.md)).

## Usage

``` r
sepi_plot_mixing(
  object,
  cluster_col,
  depth_col = "qc_depth_group",
  max_frac = 0.8
)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
  and clustering.

- cluster_col:

  Metadata column with the clusters.

- depth_col:

  Metadata column with the depth groups.

- max_frac:

  Position of the dashed line.

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object with one plot.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sepi_plot_mixing(sim, cluster_col = "true_type")
```
