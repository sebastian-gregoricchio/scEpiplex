# \*scEpiplex\*: choosing QC criteria

In combinatorial-indexing data, the counts per barcode often form
several peaks, not two. Background barcodes sit low; cells sit high; and
in between there can be a middle peak that may be real cells with less
DNA, or background. This tutorial shows what each quality-control metric
measures, how to read each plot, and when to override the suggestion of
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md).
Two simulations with a known truth serve as examples: one where the
middle tier is cells, one where it is background.

``` r

library(scEpiplex)
library(ggplot2)

cells_mid <- sepi_simulate(n_barcodes = 2000, mid_tier = "cells", seed = 2, verbose = FALSE)
bg_mid <- sepi_simulate(n_barcodes = 2000, mid_tier = "background", seed = 2, verbose = FALSE)
```

## Depth: where the groups are

The counts summed over all marks, on a log scale, per sample.
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
cuts at the minima of the density between peaks (dashed lines). Two
settings decide what counts as a peak:

- `min_mode_frac` (default 2%): a group must hold at least this share of
  the sample’s barcodes;
- `valley_ratio` (default 0.9): the minimum between two peaks must be
  lower than this fraction of the smaller peak, otherwise the two are
  one group.

The density is smoothed less than R’s default (`bw_adjust = 0.6`),
because close peaks (background and shallow cells) merge otherwise. A
peak split in two does no harm: both halves get the same enrichment and
the same suggestion. If two peaks still merge, lower `bw_adjust`; if a
peak splits into many, raise it; or try `method = "gmm"` (Gaussian
mixture, needs mclust).

``` r

a <- sepi_qc(cells_mid, verbose = FALSE)
b <- sepi_qc(bg_mid, verbose = FALSE)
sepi_plot_depth(a)
```

![](qc-criteria_files/figure-html/depth-1.png)

Each colour is a depth group, and the dashed lines are the cuts between
them.

## What `d1`, `d2`, … and `tail` mean

[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
puts every barcode in a depth group, stored in the metadata column
`qc_depth_group`:

- **`d1`, `d2`, `d3`, …** are the peaks found in the sample’s depth
  distribution, numbered from the lowest depth upwards: `d1` holds the
  barcodes with the fewest counts. The group with the highest number is
  the sample’s **top group**, which serves as the reference for the
  enrichment (next section).
- **`tail`** holds the barcodes above the tail cut: median + 3 x MAD
  (`mad_k`) of log10 counts of the highest depth group suggested as
  cells. These barcodes have far more reads than the cells of that
  group, as clumps of nuclei and the deepest doublets do, and they are
  never suggested. The cut is computed on one group because several
  groups together spread over a wide range and would put it far above
  the cells. Doublets whose counts lie within the spread of single cells
  cannot be found from depth.

A group’s number says only where it sits on the depth axis, not what it
is. Whether a group is made of cells is decided by its enrichment, not
by its rank. The groups are found in each sample separately, so two
samples can have a different number of groups, and `d2` of one sample
need not be the same kind of group as `d2` of another. The metadata
column `qc_suggested` is `TRUE` for the barcodes of the groups suggested
as cells.

How many barcodes fell in each group, per sample, and which simulated
tier each group’s barcodes come from:

``` r

table(a$sample, a$qc_depth_group)
#>     
#>       d1  d2  d3 tail
#>   S1 176 132 285    0
#>   S2 175 124 274    1
#>   S3 156 136 285    1
table(depth_group = a$qc_depth_group, simulated = a$true_tier)
#>            simulated
#> depth_group background doublet high mid
#>        d1          491       0    0  16
#>        d2           26       0   12 354
#>        d3            0     100  720  24
#>        tail          0       0    2   0
```

With real data there is no truth column: the enrichment, composition and
per-cell statistics below are what tell the groups apart.

## Enrichment: is a group made of cells?

A real cell, even a shallow one, puts a large share of its reads in the
bins that carry each mark’s signal; a background barcode spreads its
reads. For each mark,
[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
takes the top 5% bins of the top group’s pseudobulk (defined on one half
of the top group and scored on the other, so the top group does not
score itself) and measures each barcode’s share of counts in them.

``` r

sepi_plot_enrichment(a)[c("enrichment_H3K4me3", "enrichment_H3K27me3")]
```

![](qc-criteria_files/figure-html/enrichment-cells-1.png)

When the middle tier is cells, it scores like the top tier in every
mark. When it is background, it scores like the lowest group:

``` r

sepi_plot_enrichment(b)[c("enrichment_H3K4me3", "enrichment_H3K27me3")]
```

![](qc-criteria_files/figure-html/enrichment-bg-1.png)

The suggestion scales each group’s median between the lowest (0) and the
top group (1) and keeps the groups at 0.5 or more in the majority of
marks:

``` r

sepi_misc(a, "qc")$suggestion
#>   group depth_group   n suggested                                   reason
#> 1    S1          d1 176     FALSE scaled enrichment >= 0.5 in 0 of 6 marks
#> 2    S1          d2 132      TRUE scaled enrichment >= 0.5 in 6 of 6 marks
#> 3    S1          d3 285      TRUE scaled enrichment >= 0.5 in 6 of 6 marks
#> 4    S2          d1 175     FALSE scaled enrichment >= 0.5 in 0 of 6 marks
#> 5    S2          d2 124      TRUE scaled enrichment >= 0.5 in 6 of 6 marks
#> 6    S2          d3 275      TRUE scaled enrichment >= 0.5 in 6 of 6 marks
#> 7    S3          d1 156     FALSE scaled enrichment >= 0.5 in 0 of 6 marks
#> 8    S3          d2 136      TRUE scaled enrichment >= 0.5 in 6 of 6 marks
#> 9    S3          d3 286      TRUE scaled enrichment >= 0.5 in 6 of 6 marks
sepi_misc(b, "qc")$suggestion
#>   group depth_group   n suggested                                   reason
#> 1    S1          d1 176     FALSE scaled enrichment >= 0.5 in 0 of 6 marks
#> 2    S1          d2 132     FALSE scaled enrichment >= 0.5 in 0 of 6 marks
#> 3    S1          d3 285      TRUE scaled enrichment >= 0.5 in 6 of 6 marks
#> 4    S2          d1 175     FALSE scaled enrichment >= 0.5 in 0 of 6 marks
#> 5    S2          d2 124     FALSE scaled enrichment >= 0.5 in 0 of 6 marks
#> 6    S2          d3 275      TRUE scaled enrichment >= 0.5 in 6 of 6 marks
#> 7    S3          d1 156     FALSE scaled enrichment >= 0.5 in 0 of 6 marks
#> 8    S3          d2 136     FALSE scaled enrichment >= 0.5 in 0 of 6 marks
#> 9    S3          d3 286      TRUE scaled enrichment >= 0.5 in 6 of 6 marks
```

Sharp marks (H3K4me3, H3K27ac) separate the groups most clearly; broad
marks (H3K27me3, H3K9me3) less. If the sharp marks disagree with the
broad ones, look at the plots before accepting.

## Composition: whole nuclei or fragments?

The share of each barcode’s counts in each mark. A group of whole nuclei
with less DNA has the same composition as the top group, only noisier.
Pieces of nuclei or ambient DNA tend to be skewed. Differences between
samples that hold in every group are properties of the samples, not of
depth.

``` r

sepi_plot_composition(a)
```

![](qc-criteria_files/figure-html/composition-1.png)

## Per-cell statistics from the pipeline

Blacklisted fraction, duplication rate, homotone fraction (reads whose
two ends carry the same mark) and wells. They are diagnostics, not part
of the suggestion: a group with a much higher blacklisted fraction or
duplication rate deserves a look, and depth groups concentrated in a few
wells point to a technical cause.

``` r

sepi_plot_cell_stats(a)
```

![](qc-criteria_files/figure-html/stats-1.png)

``` r

sepi_plot_wells(a)
```

![](qc-criteria_files/figure-html/stats-2.png)

## Deciding

Accept the suggestion, or state your own choice.
[`sepi_select_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_select_cells.md)
writes the choice to `qc_pass` (keep or not) and the reason to
`qc_reason`:

- `pass`: kept;
- `group_not_kept`: in a depth group you did not keep;
- `below_cut`: under your own lower cut (with `cuts =`);
- `tail`: above the tail cut, recomputed on the highest of the groups
  you kept;
- `zero_counts`: no counts in at least one mark. These are always
  removed, because the per-mark LSI needs counts in every mark.

``` r

a <- sepi_select_cells(a, keep = "suggested")
#>  group   n n_pass
#>     S1 593    417
#>     S2 574    398
#>     S3 578    421
table(a$qc_reason, a$true_type)
#>                 
#>                  background cell doublet
#>   group_not_kept        491   16       0
#>   pass                   26 1110     100
#>   tail                    0    2       0

b <- sepi_select_cells(b, keep = "suggested")
#>  group   n n_pass
#>     S1 593    285
#>     S2 574    274
#>     S3 578    285
table(b$qc_reason, b$true_type)
#>                 
#>                  background cell doublet
#>   group_not_kept        887   12       0
#>   pass                   24  720     100
#>   tail                    0    2       0

# your own groups, per sample if needed (here only d3 in every sample)
b2 <- sepi_select_cells(b, keep = list(S1 = "d3", S2 = "d3", S3 = "d3"), verbose = FALSE)
# or your own cuts on the counts
b3 <- sepi_select_cells(b, cuts = list(S1 = c(1500, 20000), S2 = 1500, S3 = 1500), verbose = FALSE)
```

[`sepi_plot_depth()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_depth.md)
now shows the applied cuts as solid lines next to the suggested dashed
ones.

``` r

sepi_plot_depth(a)
```

![](qc-criteria_files/figure-html/applied-1.png)

## After clustering: did depth leak into the embedding?

If a kept group is not cells after all, or an LSI component still
follows depth, cells cluster by depth.
[`sepi_check_mixing()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_check_mixing.md)
flags clusters made mostly of lower-depth cells, and
[`sepi_plot_depth_cor()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_plot_depth_cor.md)
shows which components were left out.

``` r

a <- a[, a$qc_pass]
a <- sepi_lsi(a, n = 30, max_dims = 20, verbose = FALSE)
a <- sepi_wnn(a, resolution = 0.5, verbose = FALSE)
sepi_check_mixing(a, cluster_col = "wnn_res.0.5")$summary
#>   cluster   n frac_not_top flagged
#> 1       0 409        0.313   FALSE
#> 2       1 399        0.311   FALSE
#> 3       2 376        0.303   FALSE
#> 4       3  52        0.500   FALSE
sepi_plot_mixing(a, cluster_col = "wnn_res.0.5")
```

![](qc-criteria_files/figure-html/mixing-1.png)

If a cluster is flagged: check the depth-correlation plot (a second
component above the threshold can be dropped with
`sepi_lsi(..., dims = list(<mark> = 3:30))`), or drop the lower group.

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] ggplot2_4.0.5   scEpiplex_0.1.0
#> 
#> loaded via a namespace (and not attached):
#>   [1] bitops_1.1-0             pbapply_1.7-5            gridExtra_2.3.1         
#>   [4] rlang_1.3.0              magrittr_2.0.5           RcppAnnoy_0.0.23        
#>   [7] otel_0.3.0               matrixStats_1.5.0        ggridges_0.5.7          
#>  [10] compiler_4.6.2           reshape2_1.4.5           png_0.1-9               
#>  [13] systemfonts_1.3.6        vctrs_0.7.4              stringr_1.6.0           
#>  [16] pkgconfig_2.0.3          crayon_1.5.3             fastmap_1.2.0           
#>  [19] XVector_0.52.0           labeling_0.4.3           Rsamtools_2.28.0        
#>  [22] rmarkdown_2.32           UCSC.utils_1.8.0         ragg_1.6.0              
#>  [25] purrr_1.2.2              xfun_0.63                cachem_1.1.0            
#>  [28] Signac_1.17.1            GenomeInfoDb_1.48.0      jsonlite_2.0.0          
#>  [31] BiocParallel_1.46.0      irlba_2.4.1              parallel_4.6.2          
#>  [34] cluster_2.1.8.3          R6_2.6.1                 ica_1.0-3               
#>  [37] bslib_0.12.0             stringi_1.8.9            RColorBrewer_1.1-3      
#>  [40] parallelly_1.50.0        GenomicRanges_1.64.0     jquerylib_0.1.4         
#>  [43] scattermore_1.2          Rcpp_1.1.2               Seqinfo_1.2.0           
#>  [46] RcppRoll_0.4.0           knitr_1.52               future.apply_1.21.0     
#>  [49] IRanges_2.46.0           sctransform_0.4.3        Matrix_1.7-6            
#>  [52] igraph_2.3.4             tidyselect_1.2.1         yaml_2.3.12             
#>  [55] codetools_0.2-20         listenv_1.1.0            plyr_1.8.9              
#>  [58] lattice_0.23-1           tibble_3.3.1             withr_3.0.3             
#>  [61] S7_1.0.1                 evaluate_1.0.5           Rtsne_0.17              
#>  [64] future_1.83.0            fastDummies_1.7.6        desc_1.4.3              
#>  [67] Biostrings_2.80.2        pillar_1.11.1            MatrixGenerics_1.24.0   
#>  [70] Seurat_6.0.1             KernSmooth_2.23-27       stats4_4.6.2            
#>  [73] generics_0.1.4           RcppHNSW_0.7.0           sp_2.2-4                
#>  [76] S4Vectors_0.50.3         sparseMatrixStats_1.24.0 scales_1.4.0            
#>  [79] globals_0.20.0           glue_1.8.1               tools_4.6.2             
#>  [82] data.table_1.18.6.1      RSpectra_0.16-2          RANN_2.6.3              
#>  [85] fs_2.1.0                 dotCall64_1.2            fastmatch_1.1-8         
#>  [88] cowplot_1.2.0            grid_4.6.2               tidyr_1.3.2             
#>  [91] patchwork_1.3.2          cli_3.6.6                textshaping_1.1.0       
#>  [94] spam_2.11-4              dplyr_1.2.1              uwot_0.2.5              
#>  [97] gtable_0.3.6             pls_2.9-0                sass_0.5.0              
#> [100] digest_0.6.39            progressr_1.1.0          BiocGenerics_0.58.1     
#> [103] ggrepel_0.9.8            SeuratObject_5.4.0       farver_2.1.2            
#> [106] htmltools_0.5.9          pkgdown_2.2.1            lifecycle_1.0.5         
#> [109] prettydoc_0.4.1          httr_1.4.9               MASS_7.3-66
```
