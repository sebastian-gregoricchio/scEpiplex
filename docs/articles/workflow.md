# \*scEpiplex\*: full workflow

This tutorial goes through the whole analysis on simulated data:
loading, quality control, the per-mark and joint embeddings, clusters
and their markers, how many cells a pseudobulk needs, and normalised
tracks per cluster. The simulation has three samples, three cell states
and six marks, with a known truth for every barcode, so each step can be
checked.

For real data, replace the simulation by the pipeline’s output folder;
every other line stays the same.

## Data

``` r

library(scEpiplex)
library(ggplot2)

dir <- file.path(tempdir(), "workflow")
sim <- sepi_simulate(n_barcodes = 3000, outdir = dir, seed = 1, verbose = FALSE)
truth <- sim[[]][, c("true_tier", "true_type", "true_state")]
table(sim$sample, sim$true_tier)
#>     
#>      background doublet high mid
#>   S1        278      51  332 208
#>   S2        281      60  301 208
#>   S3        233      49  367 223
```

Each sample has background barcodes, a mid-depth tier of real cells with
less DNA, a high-depth tier and some doublets. Each sample is mostly one
cell state.

## Loading

``` r

obj <- sepi_load_epidex(dir, genome = "toy", experiment = "SIM001")
```

What the loader does with real epidex output:

- reads the h5mu (all marks) and the whitelist with rhdf5, no Python
  needed;
- `cells = "all", min_counts = 20` loads barcodes below the pipeline’s
  whitelist too, to see the whole background peak;
- `exclude_samples = "toRemove"` drops samples before reading;
- with `stats = TRUE` (default) it adds each cell’s blacklisted fraction
  per mark, duplication rate, homotone fraction and well;
- for a folder moved by `move_results.sh`, it follows `MOVED.txt` to the
  original folder for the read statistics and the fragment files (or
  give `readstats =` and `source_dir =`).

Data from other assays enter through
[`sepi_create()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_create.md),
from a named list of bins x cells matrices.

## Quality control

``` r

obj <- sepi_qc(obj)
#>  group depth_group   n suggested H3K27ac H3K27me3 H3K36me3 H3K4me1 H3K4me3
#>     S1          d1 498     FALSE       0        0        0       0       0
#>     S1          d2 371      TRUE       1        1        1       1       1
#>     S2          d1 497     FALSE       0        0        0       0       0
#>     S2          d2 353      TRUE       1        1        1       1       1
#>     S3          d1 454     FALSE       0        0        0       0       0
#>     S3          d2 418      TRUE       1        1        1       1       1
#>  H3K9me3
#>        0
#>        1
#>        0
#>        1
#>        0
#>        1
```

The table lists, per sample, the depth groups found (`d1` lowest), the
barcodes in each, the suggestion and the scaled enrichment per mark (0 =
like the lowest group, 1 = like the top group). The tutorial *Choosing
QC criteria* explains how to read each plot.

``` r

p <- sepi_plot_qc(obj)
names(p)
#>  [1] "depth_S1"            "depth_S2"            "depth_S3"           
#>  [4] "composition"         "enrichment_H3K27ac"  "enrichment_H3K27me3"
#>  [7] "enrichment_H3K36me3" "enrichment_H3K4me1"  "enrichment_H3K4me3" 
#> [10] "enrichment_H3K9me3"  "blacklisted"         "dup_rate"           
#> [13] "homotone_frac"       "wells"
p[c("depth_S1", "depth_S2", "depth_S3", "composition")]
```

![](workflow_files/figure-html/qc-plots-1.png)

``` r

sepi_plot_enrichment(obj)[c("enrichment_H3K4me3", "enrichment_H3K27ac")]
```

![](workflow_files/figure-html/enrichment-1.png)

Here the mid tier scores like the top tier: these are cells. We keep the
suggestion and compare with the truth.

``` r

obj <- sepi_select_cells(obj, keep = "suggested")
#>  group   n n_pass
#>     S1 869    371
#>     S2 850    353
#>     S3 872    418
table(obj$qc_reason, truth[colnames(obj), "true_type"])
#>                 
#>                  background cell doublet
#>   group_not_kept        792  657       0
#>   pass                    0  982     160
obj <- obj[, obj$qc_pass]
```

## Per-mark embedding

``` r

obj <- sepi_lsi(obj, n = 30, max_dims = 20)
sepi_plot_depth_cor(obj)
```

![](workflow_files/figure-html/lsi-1.png)

``` r

obj <- sepi_umap_marks(obj)
obj$true_state <- truth[colnames(obj), "true_state"]
sepi_plot_umap(obj, reduction = paste0("umap_", sepi_marks(obj)), group_by = "true_state",
               pt_size = 0.3)
```

![](workflow_files/figure-html/umap-marks-1.png)

## Joint embedding and clusters

``` r

obj <- sepi_wnn(obj, resolution = c(0.3, 0.8))
sepi_plot_umap(obj, group_by = c("sample", "true_state", "wnn_res.0.3"))
```

![](workflow_files/figure-html/wnn-1.png)

``` r

sepi_check_mixing(obj, cluster_col = "wnn_res.0.3")$summary
#>   cluster   n frac_not_top flagged
#> 1       0 424            0   FALSE
#> 2       1 363            0   FALSE
#> 3       2 355            0   FALSE
sepi_plot_mark_weights(obj, group_by = "wnn_res.0.3")
```

![](workflow_files/figure-html/mixing-1.png)

No cluster is made mostly of mid-depth cells, so depth does not drive
the embedding.

## What defines each cluster

``` r

mk <- sepi_find_markers(obj, group_by = "wnn_res.0.3")
head(mk$markers[, c("group", "mark", "region", "log2FC", "pct_in", "pct_out", "p_adj", "direction")])
#>   group    mark                 region   log2FC pct_in pct_out         p_adj
#> 1     0 H3K27ac chr1-19650001-19660000 2.970290  0.785   0.114 1.328515e-116
#> 2     0 H3K27ac chr3-10830001-10840000 3.008698  0.733   0.109 2.737408e-109
#> 3     0 H3K27ac chr2-16810001-16820000 3.016610  0.741   0.106 6.676154e-109
#> 4     0 H3K27ac chr3-17490001-17500000 3.230742  0.708   0.086 6.352412e-108
#> 5     0 H3K27ac   chr1-4840001-4850000 2.907236  0.745   0.116 6.352412e-108
#> 6     0 H3K27ac   chr1-9190001-9200000 3.099635  0.722   0.096 1.712103e-106
#>   direction
#> 1      gain
#> 2      gain
#> 3      gain
#> 4      gain
#> 5      gain
#> 6      gain
mk$weights
#>   group   H3K27ac  H3K27me3  H3K36me3   H3K4me1   H3K4me3   H3K9me3
#> 1     0 0.1692525 0.1662215 0.1643419 0.1681276 0.1676168 0.1644397
#> 2     1 0.1660081 0.1669686 0.1672487 0.1669305 0.1641906 0.1686535
#> 3     2 0.1678582 0.1659954 0.1660788 0.1645491 0.1701638 0.1653548
sepi_plot_markers(obj, mk, top_n = 4, direction = "both")
```

![](workflow_files/figure-html/markers-1.png)

## How many cells does a pseudobulk need?

``` r

obj <- sepi_min_cells(obj, group_by = "wnn_res.0.3", n_grid = c(10, 20, 50, 100, 200),
                      n_pairs = 10, bin_sizes = 50000)
#>  group bin_size min_cells                                     limiting_mark
#>      0    10000        NA H3K27ac,H3K27me3,H3K36me3,H3K4me1,H3K4me3,H3K9me3
#>      1    10000        NA H3K27ac,H3K27me3,H3K36me3,H3K4me1,H3K4me3,H3K9me3
#>      2    10000        NA H3K27ac,H3K27me3,H3K36me3,H3K4me1,H3K4me3,H3K9me3
#>      0    50000        NA                                           H3K4me3
#>      1    50000        NA                                           H3K4me3
#>      2    50000        NA                                   H3K4me1,H3K4me3
#>                                    note
#>  not reached within the cells available
#>  not reached within the cells available
#>  not reached within the cells available
#>  not reached within the cells available
#>  not reached within the cells available
#>  not reached within the cells available
sepi_plot_min_cells(obj)
```

![](workflow_files/figure-html/min-cells-1.png)

Two independent sets of n cells should give the same profile; the
suggested minimum is the smallest n whose median correlation reaches
0.9. Sharp marks need fewer cells than broad ones at the same bin size,
and coarser bins need fewer cells.

## Tracks per cluster

``` r

obj <- sepi_add_epidex_fragments(obj)
files <- sepi_export_bigwigs(obj, group_by = "wnn_res.0.3", outdir = file.path(dir, "tracks"),
                             marks = c("H3K27ac", "H3K27me3"), bin_size = 200,
                             chrom_sizes = c(chr1 = 20e6, chr2 = 20e6, chr3 = 20e6))
files[, c("group", "mark", "n_cells", "n_fragments")]
#>   group     mark n_cells n_fragments
#> 1     0  H3K27ac     424      277892
#> 2     1  H3K27ac     363      216006
#> 3     2  H3K27ac     355      223413
#> 4     0 H3K27me3     424      306909
#> 5     1 H3K27me3     363      250972
#> 6     2 H3K27me3     355      237213
```

`normalization = "cpm_all"` divides by the reads of all marks of the
group, which keeps differences in mark composition between clusters;
`"per_cell"` gives the average signal per cell. For hg38,
`blacklist = Signac::blacklist_hg38_unified` zeroes the blacklisted
regions (chromosome names are converted when the styles differ).

``` r

sessionInfo()
#> R version 4.6.1 (2026-06-24)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 24.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
#>  [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
#>  [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: Europe/Amsterdam
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] future_1.75.0   ggplot2_4.0.5   scEpiplex_0.1.0
#> 
#> loaded via a namespace (and not attached):
#>   [1] RColorBrewer_1.1-3       rstudioapi_0.19.0        jsonlite_2.0.0          
#>   [4] magrittr_2.0.5           farver_2.1.2             rmarkdown_2.32          
#>   [7] BiocIO_1.22.0            fs_2.1.0                 ragg_1.5.2              
#>  [10] vctrs_0.7.3              Rsamtools_2.30.1         RCurl_1.98-1.20         
#>  [13] prettydoc_0.4.1          RcppRoll_0.4.0           htmltools_0.5.9         
#>  [16] curl_8.0.0               Rhdf5lib_2.0.0           rhdf5_2.56.1            
#>  [19] sass_0.5.0               sctransform_0.4.3        parallelly_1.48.0       
#>  [22] KernSmooth_2.23-27       bslib_0.12.0             htmlwidgets_1.6.4       
#>  [25] desc_1.4.3               ica_1.0-3                plyr_1.8.9              
#>  [28] cachem_1.1.0             GenomicAlignments_1.50.0 igraph_2.3.4            
#>  [31] lifecycle_1.0.5          pkgconfig_2.0.3          Matrix_1.7-6            
#>  [34] R6_2.6.1                 fastmap_1.2.0            MatrixGenerics_1.24.0   
#>  [37] digest_0.6.39            patchwork_1.3.2          S4Vectors_0.52.1        
#>  [40] Seurat_6.0.1             RSpectra_0.16-2          irlba_2.3.7             
#>  [43] textshaping_1.1.0        GenomicRanges_1.66.0     labeling_0.4.3          
#>  [46] progressr_1.1.0          httr_1.4.9               compiler_4.6.1          
#>  [49] withr_3.0.3              S7_1.0.0                 BiocParallel_1.48.0     
#>  [52] fastDummies_1.7.6        R.utils_2.13.0           MASS_7.3-66             
#>  [55] rjson_0.2.23             tools_4.6.1              otel_0.2.0              
#>  [58] future.apply_1.20.2      R.oo_1.27.1              glue_1.8.1              
#>  [61] restfulr_0.0.17          rhdf5filters_1.24.1      grid_4.6.1              
#>  [64] Rtsne_0.17               cluster_2.1.8.3          reshape2_1.4.5          
#>  [67] generics_0.1.4           gtable_0.3.6             R.methodsS3_1.8.2       
#>  [70] tidyr_1.3.2              data.table_1.18.6.1      sp_2.2-3                
#>  [73] XVector_0.52.0           BiocGenerics_0.60.0      RcppAnnoy_0.0.23        
#>  [76] ggrepel_0.9.8            RANN_2.6.3               pillar_1.11.1           
#>  [79] stringr_1.6.0            spam_2.11-4              RcppHNSW_0.7.0          
#>  [82] limma_3.68.5             dplyr_1.2.1              lattice_0.23-1          
#>  [85] rtracklayer_1.73.0       tidyselect_1.2.1         Biostrings_2.80.2       
#>  [88] pbapply_1.7-5            knitr_1.52               gridExtra_2.3.1         
#>  [91] IRanges_2.48.0           Seqinfo_1.2.0            scattermore_1.2         
#>  [94] stats4_4.6.1             xfun_0.63                pls_2.9-0               
#>  [97] statmod_1.5.2            matrixStats_1.5.0        stringi_1.8.9           
#> [100] UCSC.utils_1.8.0         yaml_2.3.12              cigarillo_1.2.1         
#> [103] evaluate_1.0.5           codetools_0.2-20         tibble_3.3.1            
#> [106] cli_3.6.6                uwot_0.2.5               Signac_1.17.1           
#> [109] systemfonts_1.3.5        jquerylib_0.1.4          dichromat_2.0-1         
#> [112] Rcpp_1.1.2               GenomeInfoDb_1.50.0      globals_0.19.1          
#> [115] png_0.1-9                XML_3.99-0.25            parallel_4.6.1          
#> [118] pkgdown_2.2.1            dotCall64_1.2            sparseMatrixStats_1.24.0
#> [121] bitops_1.1-0             listenv_1.0.0            scales_1.4.0            
#> [124] ggridges_0.5.7           SeuratObject_5.4.0       purrr_1.2.2             
#> [127] crayon_1.5.3             rlang_1.3.0              fastmatch_1.1-8         
#> [130] cowplot_1.2.0
```
