# Joint embedding of all marks (weighted nearest neighbours)

Combines the marks with Seurat's weighted nearest neighbours: each cell
weights the marks by how informative they are for it. Then a UMAP of the
joint graph (reduction `wnn.umap`) and clusters at one or more
resolutions.

## Usage

``` r
sepi_wnn(
  object,
  marks = NULL,
  k = 20,
  resolution = 0.5,
  algorithm = 3,
  seed = 42,
  n_cores = 1,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_lsi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_lsi.md).

- marks:

  Marks to combine (at least two); `NULL` for all marks of the LSI.

- k:

  Number of neighbours (`k.nn` of
  [`Seurat::FindMultiModalNeighbors()`](https://satijalab.org/seurat/reference/FindMultiModalNeighbors.html)).

- resolution:

  One or more clustering resolutions; each gets its own metadata column
  `wnn_res.<resolution>`.

- algorithm:

  Clustering algorithm of
  [`Seurat::FindClusters()`](https://satijalab.org/seurat/reference/FindClusters.html)
  (3 = SLM).

- seed:

  Seed of the UMAP and the clustering.

- n_cores:

  Workers for Seurat's own parallel steps (a temporary
  `future::plan(multicore)`; your plan is restored afterwards).

- verbose:

  Report progress.

## Value

The object with the graphs `wknn` and `wsnn`, the neighbours
`weighted.nn`, the reduction `wnn.umap`, the cluster columns
`wnn_res.<resolution>` and the mark weights `<mark>.weight`.

## See also

[`sepi_plot_umap()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_umap.md),
[`sepi_plot_mark_weights()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_mark_weights.md),
[`sepi_check_mixing()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_check_mixing.md)

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
sim <- sim[, sim$qc_pass]
sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
sim <- sepi_wnn(sim, resolution = c(0.3, 0.8))
#> Weighted nearest neighbours of 6 marks
#>   wnn_res.0.3: 3 clusters
#>   wnn_res.0.8: 4 clusters
table(sim$wnn_res.0.3, sim$true_state)
#>    
#>     state1 state1+state2 state1+state3 state2 state2+state1 state2+state3
#>   0     90             3             2      0             5             0
#>   1      0             0             3      0             0             2
#>   2      0             0             0     77             4             1
#>    
#>     state3 state3+state1 state3+state2
#>   0      0             1             1
#>   1     96             4             2
#>   2      0             0             3
```
