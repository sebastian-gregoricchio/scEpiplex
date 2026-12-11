# UMAP of each mark on its own

Runs UMAP on each mark's LSI with the dimensions chosen by
[`sepi_lsi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_lsi.md),
stored as the reductions `umap_<mark>`. It shows what each mark
separates by itself.

## Usage

``` r
sepi_umap_marks(
  object,
  marks = NULL,
  seed = 42,
  n_cores = 1,
  BPPARAM = NULL,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_lsi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_lsi.md).

- marks:

  Marks to process; `NULL` for all marks of the LSI.

- seed:

  Seed of the UMAP.

- n_cores:

  Number of marks processed in parallel (forked processes).

- BPPARAM:

  A BiocParallel parameter object; overrides `n_cores`.

- verbose:

  Report progress.

## Value

The object with the reductions `umap_<mark>`.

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
sim <- sepi_umap_marks(sim, marks = c("H3K27ac", "H3K27me3"))
#> UMAP for 2 marks
sepi_plot_umap(sim, reduction = c("umap_H3K27ac", "umap_H3K27me3"), group_by = "true_state")
```
