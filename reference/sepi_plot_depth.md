# Counts per barcode, with depth groups and cuts

One histogram per sample of the counts summed over marks (log scale),
coloured by depth group. Suggested cuts from
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
are dashed lines, cuts applied by
[`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md)
solid lines.

## Usage

``` r
sepi_plot_depth(
  object,
  bins = 80,
  density = TRUE,
  label_valleys = FALSE,
  min_height = 0.02
)
```

## Arguments

- object:

  A Seurat object (after
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
  for groups and cuts).

- bins:

  Number of histogram bins.

- density:

  Draw the density curve with its peaks and valleys, when
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
  stored them (`method = "density"`).

- label_valleys:

  Write the counts of each valley below its dot.

- min_height:

  Peaks and dropped valleys lower than this fraction of the highest peak
  are not drawn.

## Value

A
[sepi_plots](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plots-class.md)
object, one plot per sample.

## Details

With `method = "density"` in
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md),
the density curve the depth groups were cut from is drawn over the
histogram (scaled to its counts), with its peaks as red dots and the
valleys between neighbouring peaks as blue dots: filled when the valley
became a cut, empty when it was dropped (too shallow for `valley_ratio`,
or leaving a group below `min_mode_frac`). The ratio and reason of each
valley are in `sepi_misc(object, "qc")$valleys`. A dropped valley
between two clear peaks is a candidate for a manual cut in
[`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md);
`label_valleys = TRUE` writes its counts below it. Peaks and dropped
valleys lower than `min_height` times the highest peak (made by a few
outlier barcodes) are not drawn; kept valleys always are.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sepi_plot_depth(sim, label_valleys = TRUE)
```
