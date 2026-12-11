# Package index

## Loading

- [`sepi_load_epidex()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_load_epidex.md)
  : Load epidex output into a Seurat object
- [`sepi_add_epidex_fragments()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_add_epidex_fragments.md)
  : Attach epidex fragment files to the marks' assays
- [`sepi_create()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_create.md)
  : Build a scEpiplex object from count matrices
- [`sepi_read_epidex_matrix()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_read_epidex_matrix.md)
  : Read one count matrix of an AnnData or MuData file

## Quality control

- [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
  : Quality control: depth groups and a suggested cell call
- [`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md)
  : Choose the cells to keep
- [`sepi_check_mixing()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_check_mixing.md)
  : Does depth still drive the clusters?

## Embedding and markers

- [`sepi_lsi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_lsi.md)
  : Per-mark LSI with automatic choice of dimensions
- [`sepi_umap_marks()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_umap_marks.md)
  : UMAP of each mark on its own
- [`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md)
  : Joint embedding of all marks (weighted nearest neighbours)
- [`sepi_find_markers()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_find_markers.md)
  : The region and mark combinations that define each cluster

## Pseudobulk and tracks

- [`sepi_pseudobulk()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_pseudobulk.md)
  : Pseudobulk counts per group of cells
- [`sepi_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_min_cells.md)
  : How many cells does a pseudobulk need?
- [`sepi_export_bigwigs()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_export_bigwigs.md)
  : Normalised coverage tracks per group of cells

## Plotting

- [`sepi_plot_cell_stats()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_cell_stats.md)
  : Per-cell statistics from the pipeline
- [`sepi_plot_composition()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_composition.md)
  : Mark composition per depth group
- [`sepi_plot_depth()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_depth.md)
  : Counts per barcode, with depth groups and cuts
- [`sepi_plot_depth_cor()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_depth_cor.md)
  : Correlation of LSI components with depth
- [`sepi_plot_enrichment()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_enrichment.md)
  : Signal enrichment per depth group
- [`sepi_plot_mark_scatter()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_mark_scatter.md)
  : Counts of two marks per barcode
- [`sepi_plot_mark_weights()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_mark_weights.md)
  : Weight of each mark per cluster
- [`sepi_plot_markers()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_markers.md)
  : Dot plot of the top markers per cluster
- [`sepi_plot_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_min_cells.md)
  : Min-cells curves
- [`sepi_plot_mixing()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_mixing.md)
  : Depth groups per cluster
- [`sepi_plot_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_qc.md)
  : All quality-control plots
- [`sepi_plot_umap()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_umap.md)
  : UMAP plots
- [`sepi_plot_wells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_wells.md)
  : Depth groups per well
- [`show(`*`<sepi_plots>`*`)`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
  [`` `[[`( ``*`<sepi_plots>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
  [`` `$`( ``*`<sepi_plots>`*`)`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
  [`` `[`( ``*`<sepi_plots>`*`,`*`<ANY>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
  [`length(`*`<sepi_plots>`*`)`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
  [`names(`*`<sepi_plots>`*`)`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
  [`` `&`( ``*`<sepi_plots>`*`,`*`<ANY>`*`)`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
  : Collections of plots
- [`as_patchwork()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/as_patchwork.md)
  : Combine a sepi_plots object into one patchwork
- [`theme_sepi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/theme_sepi.md)
  : The scEpiplex ggplot2 theme

## Simulation

- [`sepi_simulate()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_simulate.md)
  : Simulate multiplexed histone mark data with a known truth

## Helpers

- [`sepi_marks()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_marks.md)
  : Marks of an object
- [`sepi_misc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_misc.md)
  : Results stored by scEpiplex in a Seurat object
