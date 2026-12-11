# scEpiplex: single-cell multiplexed histone mark analysis

Quality control, embedding, cluster markers, pseudobulk sizing and
coverage tracks for single-cell data in which several histone marks are
measured in the same cells. The data live in a Seurat object with one
Signac `ChromatinAssay` per mark (the assay is named after the mark) and
a `sample` metadata column.

## Details

A typical session:

    obj <- sepi_load_epidex(outdir, genome = "hg38", experiment = "SCMID-Zwart001",
                            exclude_samples = "toRemove")
    obj <- sepi_qc(obj)
    sepi_plot_qc(obj)
    obj <- sepi_select_cells(obj, keep = "suggested")
    obj <- obj[, obj$qc_pass]
    obj <- sepi_lsi(obj)
    obj <- sepi_wnn(obj)
    sepi_plot_umap(obj, group_by = c("sample", "wnn_res.0.5"))

Results that are not metadata columns (thresholds, suggestions, chosen
dimensions, min-cells curves) are stored in the object and returned by
[`sepi_misc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_misc.md).

## See also

Useful links:

- <https://sebastian-gregoricchio.github.io/scEpiplex/>

- <https://github.com/sebastian-gregoricchio/scEpiplex/>

- Report bugs at
  <https://github.com/sebastian-gregoricchio/scEpiplex/issues>

## Author

**Maintainer**: Sebastian Gregoricchio <s.gregoricchio@nki.nl>
([ORCID](https://orcid.org/0000-0001-9209-5403))

Authors:

- Sebastian Gregoricchio <s.gregoricchio@nki.nl>
  ([ORCID](https://orcid.org/0000-0001-9209-5403))
