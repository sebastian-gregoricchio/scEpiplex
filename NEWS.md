---
title: "changeLog"
---

# scEpiplex v0.1.0

First version.

- Loading: `sepi_load_epidex()` reads epidex output (h5mu, cell whitelist, per-cell statistics), also from folders moved by `move_results.sh`; `sepi_create()` builds the same object from any list of count matrices; `sepi_add_epidex_fragments()` attaches the fragment files.
- Quality control: `sepi_qc()` finds the depth groups of each sample and suggests which ones are cells from their signal enrichment; `sepi_select_cells()` applies your choice; `sepi_check_mixing()` tests whether depth still drives the clusters.
- Embedding: `sepi_lsi()` (TF-IDF and SVD per mark, dropping the components that follow depth), `sepi_umap_marks()`, `sepi_wnn()` (joint neighbours, UMAP and clusters).
- `sepi_find_markers()`: the region and mark combinations that define each cluster.
- Pseudobulk: `sepi_pseudobulk()`, `sepi_min_cells()` (how many cells a pseudobulk needs), `sepi_export_bigwigs()` (normalised tracks per group).
- `sepi_simulate()`: data with a known truth, written as an epidex output folder.
- Plots: every `sepi_plot_*()` function returns a `sepi_plots` object.
