# scEpiplex

R package for single-cell data in which several histone marks are
measured in the same cells (**sc** multiplexed **epi**genetic marks),
such as ChromaPlex data processed by
[epidex](https://github.com/scellgendev/epidex).

## Introduction

The data live in one Seurat object with one Signac chromatin assay per
mark. `scEpiplex` covers:

- **loading** epidex output (h5mu, cell whitelist, per-cell statistics,
  fragment files), also from folders moved aside by `move_results.sh`,
  or any list of count matrices for other assays;
- **quality control**: the depth groups of each sample and a suggestion
  of which ones are cells, from how much of their signal falls in the
  bins that carry each mark’s signal. Nothing is removed until you say
  so;
- **embedding**: LSI per mark, leaving out the components that follow
  sequencing depth, UMAP per mark, and a joint embedding of all marks
  with weighted nearest neighbours;
- **cluster markers**: the region and mark combinations that set each
  cluster apart, gains and losses ranked together;
- **pseudobulks**: how many cells a pseudobulk needs to be reproducible,
  and normalised bigWig tracks per cluster;
- **a simulator** with a known truth, used by the tutorials and the
  tests.

## Installation

``` r

install.packages(c("remotes", "BiocManager"))
remotes::install_github("sebastian-gregoricchio/scEpiplex",
                        repos = BiocManager::repositories())
```

`rhdf5`, `Rsamtools` and `rtracklayer` come from Bioconductor, hence the
`repos` argument. `mclust` (optional) enables `sepi_qc(method = "gmm")`.

## Quick start

``` r

library(scEpiplex)

obj <- sepi_load_epidex("/path/to/results", genome = "hg38", experiment = "SCMID-Zwart001",
                        exclude_samples = "toRemove")

obj <- sepi_qc(obj)                       # depth groups and a suggested cell call
sepi_plot_qc(obj)
obj <- sepi_select_cells(obj, keep = "suggested")
obj <- obj[, obj$qc_pass]

obj <- sepi_lsi(obj)                      # per mark, depth components dropped
obj <- sepi_wnn(obj, resolution = 0.5)    # all marks together
sepi_plot_umap(obj, group_by = c("sample", "wnn_res.0.5"))

markers <- sepi_find_markers(obj)         # what defines each cluster
obj <- sepi_min_cells(obj, group_by = "wnn_res.0.5")
obj <- sepi_add_epidex_fragments(obj, make_index = TRUE)
sepi_export_bigwigs(obj, group_by = "wnn_res.0.5", outdir = "tracks",
                    blacklist = Signac::blacklist_hg38_unified)
```

Every plot function returns a `sepi_plots` object: printing it draws all
plots, `p[[1]]` or `p$name` gives one ggplot to modify, and
`p & theme(...)` changes all of them. Functions that loop over marks or
groups take `n_cores` (forked processes) or a BiocParallel `BPPARAM`.

The [website](https://sebastian-gregoricchio.github.io/scEpiplex/) has
the reference and two tutorials: the full workflow, and how to choose
the quality-control criteria.

## Functions

| Step | Functions |
|----|----|
| Loading | [`sepi_load_epidex()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_load_epidex.md), [`sepi_add_epidex_fragments()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_add_epidex_fragments.md), [`sepi_create()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_create.md), [`sepi_read_epidex_matrix()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_read_epidex_matrix.md) |
| Quality control | [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md), [`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md), [`sepi_check_mixing()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_check_mixing.md) |
| Embedding and markers | [`sepi_lsi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_lsi.md), [`sepi_umap_marks()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_umap_marks.md), [`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md), [`sepi_find_markers()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_find_markers.md) |
| Pseudobulk and tracks | [`sepi_pseudobulk()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_pseudobulk.md), [`sepi_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_min_cells.md), [`sepi_export_bigwigs()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_export_bigwigs.md) |
| Plots | [`sepi_plot_depth()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_depth.md), [`sepi_plot_mark_scatter()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_mark_scatter.md), [`sepi_plot_enrichment()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_enrichment.md), [`sepi_plot_composition()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_composition.md), [`sepi_plot_cell_stats()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_cell_stats.md), [`sepi_plot_wells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_wells.md), [`sepi_plot_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_qc.md), [`sepi_plot_mixing()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_mixing.md), [`sepi_plot_depth_cor()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_depth_cor.md), [`sepi_plot_umap()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_umap.md), [`sepi_plot_mark_weights()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_mark_weights.md), [`sepi_plot_markers()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_markers.md), [`sepi_plot_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_min_cells.md), [`theme_sepi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/theme_sepi.md), [`as_patchwork()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/as_patchwork.md) |
| Simulation and helpers | [`sepi_simulate()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_simulate.md), [`sepi_marks()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_marks.md), [`sepi_misc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_misc.md) |

## Development

`NAMESPACE` and `man/` are generated: run
[`roxygen2::roxygenise()`](https://roxygen2.r-lib.org/reference/roxygenize.html)
after changing the documentation, then
[`devtools::check()`](https://devtools.r-lib.org/reference/check.html).
The website is built by `pkgdown`
([`pkgdown::build_site()`](https://pkgdown.r-lib.org/reference/build_site.html))
and deployed by the GitHub workflow.

## Citation

If you use `scEpiplex`, please cite the software as given in
`citation.cff`.

## License

MIT, see
[LICENSE.md](https://sebastian-gregoricchio.github.io/scEpiplex/LICENSE.md).
