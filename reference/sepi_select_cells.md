# Choose the cells to keep

Applies your choice after
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
and writes it to the metadata column `qc_pass`. It does not remove
anything: subset afterwards with `object <- object[, object$qc_pass]`.

## Usage

``` r
sepi_select_cells(object, keep, cuts = NULL, mad_k = NULL, verbose = TRUE)
```

## Arguments

- object:

  A Seurat object after
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).

- keep:

  `"suggested"`, a character vector of depth groups kept in every sample
  (e.g. `c("d2", "d3")`), or a named list giving the groups per sample
  (e.g. `list(LNCaP = c("d2", "d3"), MCF7 = "d3")`). Ignored when `cuts`
  is given.

- cuts:

  Your own thresholds on the counts summed over marks (linear scale):
  one number (lower cut for every sample), a named vector (lower cut per
  sample), or a named list of `c(lower, upper)` per sample. Without an
  upper cut, the tail cut is recomputed on the cells above the lower
  one.

- mad_k:

  Number of MADs for the tail cut; `NULL` uses the value given to
  [`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).

- verbose:

  Report the cells kept per sample.

## Value

The object with the metadata columns `qc_pass` (logical) and `qc_reason`
(`"pass"`, `"group_not_kept"`, `"below_cut"`, `"tail"`,
`"zero_counts"`). The applied cuts are stored in
`sepi_misc(object, "qc")$applied`.

## Details

`keep` has no default, so the choice is always stated: name the depth
groups to keep, give your own cuts, or write `keep = "suggested"` to
accept the suggestion of
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).
The `tail` cut (median + `mad_k` x MAD of log10 counts) is recomputed
for each sample on the highest depth group among the kept barcodes (with
`cuts`: above the lower cut). Barcodes with zero counts in any mark are
always excluded, because the per-mark LSI cannot use them.

## Examples

``` r
sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
sim <- sepi_qc(sim, verbose = FALSE)
sim <- sepi_select_cells(sim, keep = "suggested")
#> Cells kept (suggested); 0 barcode(s) with zero counts in a mark excluded:
#>  group   n n_pass
#>     S1 166     95
#>     S2 172     81
#>     S3 181    128
#> Subset with: object <- object[, object$qc_pass]
table(sim$qc_reason, sim$true_type)
#>                 
#>                  background cell doublet
#>   group_not_kept        162   53       0
#>   pass                   10  263      31
```
