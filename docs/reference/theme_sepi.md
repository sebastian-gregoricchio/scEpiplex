# The scEpiplex ggplot2 theme

A classic theme with black axes and text, bold centred titles and plain
facet labels, close to
[`ggpubr::theme_pubr()`](https://rpkgs.datanovia.com/ggpubr/reference/theme_pubr.html).
Every `sepi_plot_*()` function uses it; change it on a whole
`sepi_plots` object with `p & theme(...)`.

## Usage

``` r
theme_sepi(base_size = 11, base_family = "")
```

## Arguments

- base_size:

  Base font size.

- base_family:

  Base font family.

## Value

A ggplot2 theme.

## Details

Colours: each mark keeps one colour in every plot, and samples get a
fixed palette. Set your own with
`options(scEpiplex.mark_colours = c(H3K27ac = "#E69F00", ...))` and
`options(scEpiplex.sample_colours = c(LNCaP = "...", ...))`.

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_sepi()
```
