# Changelog

## scEpiplex v0.1.0

First version.

- Loading:
  [`sepi_load_epidex()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_load_epidex.md)
  reads epidex output (h5mu, cell whitelist, per-cell statistics), also
  from folders moved by `move_results.sh`;
  [`sepi_create()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_create.md)
  builds the same object from any list of count matrices;
  [`sepi_add_epidex_fragments()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_add_epidex_fragments.md)
  attaches the fragment files.
- Quality control:
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
  finds the depth groups of each sample and suggests which ones are
  cells from their signal enrichment;
  [`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md)
  applies your choice;
  [`sepi_check_mixing()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_check_mixing.md)
  tests whether depth still drives the clusters.
- Embedding:
  [`sepi_lsi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_lsi.md)
  (TF-IDF and SVD per mark, dropping the components that follow depth),
  [`sepi_umap_marks()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_umap_marks.md),
  [`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md)
  (joint neighbours, UMAP and clusters).
- [`sepi_find_markers()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_find_markers.md):
  the region and mark combinations that define each cluster.
- Pseudobulk:
  [`sepi_pseudobulk()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_pseudobulk.md),
  [`sepi_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_min_cells.md)
  (how many cells a pseudobulk needs),
  [`sepi_export_bigwigs()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_export_bigwigs.md)
  (normalised tracks per group).
- [`sepi_simulate()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_simulate.md):
  data with a known truth, written as an epidex output folder.
- Plots: every `sepi_plot_*()` function returns a `sepi_plots` object.
