# Per-mark LSI with automatic choice of dimensions

For each mark: TF-IDF normalisation, top features and truncated SVD
(latent semantic indexing), stored as the reduction `lsi_<mark>`. Then
each of the first `depth_cor_n` components is correlated with log10 of
that mark's own counts per cell; components with \|r\| above
`depth_cor_max` follow sequencing depth and are left out of the
dimensions used downstream. The first component usually is one of them.

## Usage

``` r
sepi_lsi(
  object,
  marks = NULL,
  n = 50,
  min_cutoff = "q5",
  depth_cor_n = 10,
  depth_cor_max = 0.5,
  max_dims = 30,
  dims = NULL,
  n_cores = 1,
  BPPARAM = NULL,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object, subset to the cells you kept (no cell may have zero
  counts in a mark).

- marks:

  Marks to process; `NULL` for all.

- n:

  Number of SVD components.

- min_cutoff:

  `min.cutoff` of
  [`Signac::FindTopFeatures()`](https://stuartlab.org/signac/reference/FindTopFeatures.html)
  (`"q5"`: bins above the 5th percentile of counts).

- depth_cor_n:

  Number of leading components tested against depth.

- depth_cor_max:

  Components with \|r\| above this are dropped.

- max_dims:

  Dimensions considered: `1:max_dims`, minus the dropped ones.

- dims:

  Optional named list (mark -\> dimensions) overriding the automatic
  choice for those marks.

- n_cores:

  Number of marks processed in parallel (forked processes; each works on
  one mark, so memory grows with the number of workers).

- BPPARAM:

  A BiocParallel parameter object; overrides `n_cores`.

- verbose:

  Report progress and the dropped components.

## Value

The object with the reductions `lsi_<mark>`, TF-IDF data in each mark's
`data` layer, and the correlations and chosen dimensions in
`sepi_misc(object, "lsi")`.

## See also

[`sepi_plot_depth_cor()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_depth_cor.md),
[`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md),
[`sepi_umap_marks()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_umap_marks.md)

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
sim <- sim[, sim$qc_pass]
sim <- sepi_lsi(sim, n = 20, max_dims = 15)
#> TF-IDF, top features and SVD for 6 marks
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#> Warning: Some features contain 0 total counts
#>   H3K27ac: dropped component(s) 1; using 14 dimensions
#>   H3K27me3: dropped component(s) 1; using 14 dimensions
#>   H3K36me3: dropped component(s) 1; using 14 dimensions
#>   H3K4me1: dropped component(s) 1; using 14 dimensions
#>   H3K4me3: dropped component(s) 1; using 14 dimensions
#>   H3K9me3: dropped component(s) 1; using 14 dimensions
sepi_misc(sim, "lsi")$dims
#> $H3K27ac
#>  [1]  2  3  4  5  6  7  8  9 10 11 12 13 14 15
#> 
#> $H3K27me3
#>  [1]  2  3  4  5  6  7  8  9 10 11 12 13 14 15
#> 
#> $H3K36me3
#>  [1]  2  3  4  5  6  7  8  9 10 11 12 13 14 15
#> 
#> $H3K4me1
#>  [1]  2  3  4  5  6  7  8  9 10 11 12 13 14 15
#> 
#> $H3K4me3
#>  [1]  2  3  4  5  6  7  8  9 10 11 12 13 14 15
#> 
#> $H3K9me3
#>  [1]  2  3  4  5  6  7  8  9 10 11 12 13 14 15
#> 
```
