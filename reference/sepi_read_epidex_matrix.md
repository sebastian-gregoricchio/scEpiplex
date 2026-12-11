# Read one count matrix of an AnnData or MuData file

Reads one `.h5ad` file, or one modality of an `.h5mu` file, with rhdf5
(no Python needed).

## Usage

``` r
sepi_read_epidex_matrix(file, path = "")
```

## Arguments

- file:

  Path of the `.h5ad` or `.h5mu` file.

- path:

  `""` for an `.h5ad` file; `"mod/<mark>"` for one modality of an
  `.h5mu` file.

## Value

A list: `counts` (bins x cells `dgCMatrix`), `obs` (cell table) and
`var` (bin table), with the AnnData indexes as names.

## Examples

``` r
dir <- file.path(tempdir(), "sim_read")
sim <- sepi_simulate(n_barcodes = 300, outdir = dir, verbose = FALSE)
h5mu <- file.path(dir, "outs", "toy", "h5mu", "SIM001__all.h5mu")
x <- sepi_read_epidex_matrix(h5mu, "mod/H3K27ac")
dim(x$counts)
#> [1] 6000  300
```
