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
#>  group counts ratio reason
#>     S1    263  0.69   kept
#>     S1   1070  0.40   kept
#>     S2    278  0.63   kept
#>     S2   1061  0.40   kept
#>     S3    259  0.62   kept
#>     S3    982  0.47   kept
#>  group depth_group   n suggested H3K27ac H3K27me3 H3K36me3 H3K4me1 H3K4me3
#>     S1          d1 258     FALSE    0.00     0.00     0.00    0.00    0.00
#>     S1          d2 240      TRUE    0.98     0.96     0.94    0.98    0.99
#>     S1          d3 371      TRUE    1.00     1.00     1.00    1.00    1.00
#>     S2          d1 272     FALSE    0.00     0.00     0.00    0.00    0.00
#>     S2          d2 225      TRUE    0.98     0.97     0.95    0.98    0.98
#>     S2          d3 353      TRUE    1.00     1.00     1.00    1.00    1.00
#>     S3          d1 227     FALSE    0.00     0.00     0.00    0.00    0.00
#>     S3          d2 227      TRUE    0.99     0.99     0.97    1.00    0.99
#>     S3          d3 418      TRUE    1.00     1.00     1.00    1.00    1.00
#>  H3K9me3
#>     0.00
#>     1.01
#>     1.00
#>     0.00
#>     1.00
#>     1.00
#>     0.00
#>     0.94
#>     1.00
```

The table lists, per sample, the depth groups found, the barcodes in
each, the suggestion and the scaled enrichment per mark (0 = like the
lowest group, 1 = like the top group). Groups are numbered by depth
within each sample, from `d1` (fewest counts) to the top group; `tail`
holds barcodes with far more counts than the cells (doublets, clumps).
The tutorial *Choosing QC criteria* explains how to read each plot.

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
#>     S1 869    611
#>     S2 850    578
#>     S3 872    645
table(obj$qc_reason, truth[colnames(obj), "true_type"])
#>                 
#>                  background cell doublet
#>   group_not_kept        739   18       0
#>   pass                   53 1621     160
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
#> 1       0 649        0.354   FALSE
#> 2       1 553        0.360   FALSE
#> 3       2 550        0.382   FALSE
#> 4       3  82        0.646   FALSE
sepi_plot_mark_weights(obj, group_by = "wnn_res.0.3")
```

![](workflow_files/figure-html/mixing-1.png)

No cluster is made mostly of mid-depth cells, so depth does not drive
the embedding.

## What defines each cluster

``` r

mk <- sepi_find_markers(obj, group_by = "wnn_res.0.3")
head(mk$markers[, c("group", "mark", "region", "log2FC", "pct_in", "pct_out", "p_adj", "direction")])
#>   group    mark                 region   log2FC pct_in pct_out p_adj direction
#> 1     0 H3K4me3 chr1-13160001-13170000 3.353605  0.425   0.049     0      gain
#> 2     0 H3K27ac chr1-13160001-13170000 3.329644  0.541   0.064     0      gain
#> 3     0 H3K27ac   chr3-9720001-9730000 3.311857  0.527   0.063     0      gain
#> 4     0 H3K27ac   chr3-5020001-5030000 3.311854  0.487   0.057     0      gain
#> 5     0 H3K27ac chr3-17490001-17500000 3.306096  0.505   0.058     0      gain
#> 6     0 H3K27ac chr3-15090001-15100000 3.304793  0.536   0.062     0      gain
mk$weights
#>   group   H3K27ac  H3K27me3  H3K36me3   H3K4me1   H3K4me3   H3K9me3
#> 1     0 0.1700724 0.1665940 0.1648488 0.1674390 0.1646740 0.1663719
#> 2     1 0.1669699 0.1668956 0.1664455 0.1668444 0.1642813 0.1685632
#> 3     2 0.1671091 0.1660288 0.1632364 0.1649214 0.1698485 0.1688558
#> 4     3 0.1907867 0.1594836 0.1585534 0.1562465 0.1754787 0.1594510
sepi_plot_markers(obj, mk, top_n = 4, direction = "both")
```

![](workflow_files/figure-html/markers-1.png)

## How many cells does a pseudobulk need?

``` r

obj <- sepi_min_cells(obj, group_by = "wnn_res.0.3", n_grid = c(10, 20, 50, 100, 200),
                      n_pairs = 10, bin_sizes = 50000)
#>  group bin_size min_cells                                     limiting_mark
#>      0    10000        NA                          H3K36me3,H3K4me1,H3K4me3
#>      1    10000        NA                                  H3K36me3,H3K4me3
#>      2    10000        NA                          H3K36me3,H3K4me1,H3K4me3
#>      3    10000        NA H3K27ac,H3K27me3,H3K36me3,H3K4me1,H3K4me3,H3K9me3
#>      0    50000       200                                           H3K4me3
#>      1    50000       200                                           H3K4me3
#>      2    50000       100                                           H3K4me1
#>      3    50000        NA H3K27ac,H3K27me3,H3K36me3,H3K4me1,H3K4me3,H3K9me3
#>                                    note
#>  not reached within the cells available
#>  not reached within the cells available
#>  not reached within the cells available
#>  not reached within the cells available
#>                                        
#>                                        
#>                                        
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
#> 1     0  H3K27ac     649      295468
#> 2     1  H3K27ac     553      228781
#> 3     2  H3K27ac     550      222524
#> 4     3  H3K27ac      82       43253
#> 5     0 H3K27me3     649      325389
#> 6     1 H3K27me3     553      266159
#> 7     2 H3K27me3     550      235840
#> 8     3 H3K27me3      82       48408
```

`normalization = "cpm_all"` divides by the reads of all marks of the
group, which keeps differences in mark composition between clusters;
`"per_cell"` gives the average signal per cell. For hg38,
`blacklist = Signac::blacklist_hg38_unified` zeroes the blacklisted
regions (chromosome names are converted when the styles differ).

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
#> [1] future_1.83.0   ggplot2_4.0.5   scEpiplex_0.1.0
#> 
#> loaded via a namespace (and not attached):
#>   [1] RColorBrewer_1.1-3          jsonlite_2.0.0             
#>   [3] magrittr_2.0.5              farver_2.1.2               
#>   [5] rmarkdown_2.32              fs_2.1.0                   
#>   [7] BiocIO_1.22.0               ragg_1.6.0                 
#>   [9] vctrs_0.7.4                 Rsamtools_2.28.0           
#>  [11] RCurl_1.98-1.20             prettydoc_0.4.1            
#>  [13] RcppRoll_0.4.0              htmltools_0.5.9            
#>  [15] S4Arrays_1.12.1             curl_8.2.0                 
#>  [17] Rhdf5lib_2.0.0              SparseArray_1.12.3         
#>  [19] rhdf5_2.56.1                sass_0.5.0                 
#>  [21] sctransform_0.4.3           parallelly_1.50.0          
#>  [23] KernSmooth_2.23-27          bslib_0.12.0               
#>  [25] desc_1.4.3                  ica_1.0-3                  
#>  [27] plyr_1.8.9                  cachem_1.1.0               
#>  [29] GenomicAlignments_1.48.0    igraph_2.3.4               
#>  [31] lifecycle_1.0.5             pkgconfig_2.0.3            
#>  [33] Matrix_1.7-6                R6_2.6.1                   
#>  [35] fastmap_1.2.0               MatrixGenerics_1.24.0      
#>  [37] digest_0.6.39               patchwork_1.3.2            
#>  [39] S4Vectors_0.50.3            Seurat_6.0.1               
#>  [41] RSpectra_0.16-2             irlba_2.4.1                
#>  [43] textshaping_1.1.0           GenomicRanges_1.64.0       
#>  [45] labeling_0.4.3              progressr_1.1.0            
#>  [47] httr_1.4.9                  abind_1.4-8                
#>  [49] compiler_4.6.2              withr_3.0.3                
#>  [51] S7_1.0.1                    BiocParallel_1.46.0        
#>  [53] fastDummies_1.7.6           MASS_7.3-66                
#>  [55] DelayedArray_0.38.2         rjson_0.2.23               
#>  [57] tools_4.6.2                 otel_0.3.0                 
#>  [59] future.apply_1.21.0         glue_1.8.1                 
#>  [61] restfulr_0.0.17             rhdf5filters_1.24.1        
#>  [63] grid_4.6.2                  Rtsne_0.17                 
#>  [65] cluster_2.1.8.3             reshape2_1.4.5             
#>  [67] generics_0.1.4              gtable_0.3.6               
#>  [69] tidyr_1.3.2                 data.table_1.18.6.1        
#>  [71] sp_2.2-4                    XVector_0.52.0             
#>  [73] BiocGenerics_0.58.1         RcppAnnoy_0.0.23           
#>  [75] ggrepel_0.9.8               RANN_2.6.3                 
#>  [77] pillar_1.11.1               stringr_1.6.0              
#>  [79] spam_2.11-4                 RcppHNSW_0.7.0             
#>  [81] dplyr_1.2.1                 lattice_0.23-1             
#>  [83] rtracklayer_1.72.0          tidyselect_1.2.1           
#>  [85] Biostrings_2.80.2           pbapply_1.7-5              
#>  [87] knitr_1.52                  gridExtra_2.3.1            
#>  [89] IRanges_2.46.0              Seqinfo_1.2.0              
#>  [91] SummarizedExperiment_1.42.0 scattermore_1.2            
#>  [93] stats4_4.6.2                xfun_0.63                  
#>  [95] pls_2.9-0                   Biobase_2.72.0             
#>  [97] matrixStats_1.5.0           stringi_1.8.9              
#>  [99] UCSC.utils_1.8.0            yaml_2.3.12                
#> [101] evaluate_1.0.5              codetools_0.2-20           
#> [103] cigarillo_1.2.1             tibble_3.3.1               
#> [105] cli_3.6.6                   uwot_0.2.5                 
#> [107] Signac_1.17.1               systemfonts_1.3.6          
#> [109] jquerylib_0.1.4             Rcpp_1.1.2                 
#> [111] GenomeInfoDb_1.48.0         globals_0.20.0             
#> [113] png_0.1-9                   XML_3.99-0.25              
#> [115] parallel_4.6.2              pkgdown_2.2.1              
#> [117] dotCall64_1.2               sparseMatrixStats_1.24.0   
#> [119] bitops_1.1-0                listenv_1.1.0              
#> [121] scales_1.4.0                ggridges_0.5.7             
#> [123] SeuratObject_5.4.0          purrr_1.2.2                
#> [125] crayon_1.5.3                rlang_1.3.0                
#> [127] cowplot_1.2.0               fastmatch_1.1-8
```
