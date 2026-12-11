# Combine a sepi_plots object into one patchwork

Combine a sepi_plots object into one patchwork

## Usage

``` r
as_patchwork(x, ncol = NULL, guides = NULL)
```

## Arguments

- x:

  A `sepi_plots` object.

- ncol:

  Number of columns; `NULL` keeps the object's layout.

- guides:

  `"collect"` or `"keep"`; `NULL` keeps the object's setting.

## Value

A patchwork object, e.g. for
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html).

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
pw <- as_patchwork(sepi_plot_depth(sim), ncol = 1)
ggplot2::ggsave(file.path(tempdir(), "depth.pdf"), pw, width = 6, height = 8)
```
