# Collections of plots

Every `sepi_plot_*()` function returns a `sepi_plots` object: a named
list of ggplot objects, drawn as one patchwork when printed, with each
plot still reachable for changes.

## Usage

``` r
# S4 method for class 'sepi_plots'
show(object)

# S4 method for class 'sepi_plots,ANY,ANY'
x[[i, j, ...]]

# S4 method for class 'sepi_plots'
x$name

# S4 method for class 'sepi_plots,ANY,ANY,ANY'
x[i, j, ..., drop = TRUE]

# S4 method for class 'sepi_plots'
length(x)

# S4 method for class 'sepi_plots'
names(x)

# S4 method for class 'sepi_plots,ANY'
e1 & e2
```

## Arguments

- x, object, e1:

  A `sepi_plots` object.

- i:

  Index or name of the plot(s).

- j, drop, ...:

  Unused.

- name:

  Name of one plot.

- e2:

  A ggplot component (theme, scale, labs, ...).

## Details

- `p` (printing) draws all plots together;

- `p[["name"]]`, `p$name` or `p[[1]]` give one ggplot; `$` completes the
  names;

- `p[c(1, 3)]` gives a smaller `sepi_plots`;

- `p & theme(...)` or `p & scale_colour_manual(...)` adds a ggplot
  component to every plot;

- [`as_patchwork()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/as_patchwork.md)
  gives the patchwork, e.g. for
  [`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html);

- `names(p)`, `length(p)`.

## Slots

- `.Data`:

  The plots.

- `names`:

  Their names.

- `ncol`:

  Number of columns of the combined layout (`NULL`: automatic).

- `guides`:

  How legends are combined by patchwork: `"collect"` or `"keep"`.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
p <- sepi_plot_depth(sim)
names(p)
#> [1] "depth_S1" "depth_S2" "depth_S3"
p[[1]]

p & ggplot2::theme(legend.position = "bottom")
```
