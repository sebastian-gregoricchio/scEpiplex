# scEpiplex: quick start

`scEpiplex` analyses single-cell data in which several histone marks are
measured in the same cells, such as ChromaPlex data processed by epidex.
The data live in one Seurat object with one Signac chromatin assay per
mark.

This quick start runs on simulated data, so it needs no download. The
full workflow and the choice of quality-control criteria are explained
in the two tutorials on the package website.

## Simulated data

[`sepi_simulate()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_simulate.md)
writes a folder laid out like epidex output: an h5mu file with all
marks, the cell whitelist, fragment files and the per-cell statistics
tables. It also returns the object, with the truth of every barcode.

``` r

library(scEpiplex)

dir <- file.path(tempdir(), "quickstart")
sim <- sepi_simulate(n_samples = 2, n_states = 2, n_barcodes = 1000, chroms = 2,
                     chrom_length = 10e6, outdir = dir, verbose = FALSE)
table(sim$sample, sim$true_type)
#>     
#>      background cell doublet
#>   S1        123  262      24
#>   S2        144  257      27
```

## Loading

With real data, `outdir` is the pipeline’s output folder (or the
destination of `move_results.sh`); `exclude_samples = "toRemove"` drops
wells you do not want before anything is read.

``` r

obj <- sepi_load_epidex(dir, genome = "toy", experiment = "SIM001", verbose = FALSE)
obj
#> An object of class Seurat 
#> 12000 features across 837 samples within 6 assays 
#> Active assay: H3K27ac (2000 features, 0 variable features)
#>  2 layers present: counts, data
#>  5 other assays present: H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3
sepi_marks(obj)
#> [1] "H3K27ac"  "H3K27me3" "H3K36me3" "H3K4me1"  "H3K4me3"  "H3K9me3"
```

## Quality control

[`sepi_qc()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_qc.md)
finds the depth groups of each sample and suggests which ones are cells,
from how much of their signal falls in the bins that carry each mark’s
signal in the top group. It removes nothing. The groups are numbered by
depth within each sample, from `d1` (fewest counts) upwards. `tail`
holds the barcodes with far more counts than the cells, usually doublets
or clumps. A group’s number says where it sits, not whether it is cells:
that is what the suggestion decides.

``` r

obj <- sepi_qc(obj)
#>  group counts ratio      reason
#>     S1    268  0.83        kept
#>     S1    928  0.41        kept
#>     S2    312  0.91 too shallow
#>     S2    937  0.50        kept
#>  group depth_group   n suggested H3K27ac H3K27me3 H3K36me3 H3K4me1 H3K4me3
#>     S1          d1 116     FALSE    0.00     0.00     0.00    0.00    0.00
#>     S1          d2 102      TRUE    0.99     1.03     0.95    0.99    1.01
#>     S1          d3 191      TRUE    1.00     1.00     1.00    1.00    1.00
#>     S2          d1 250     FALSE    0.00     0.00     0.00    0.00    0.00
#>     S2          d2 178      TRUE    1.00     1.00     1.00    1.00    1.00
#>  H3K9me3
#>     0.00
#>     0.99
#>     1.00
#>     0.00
#>     1.00
sepi_plot_depth(obj)
```

![](scEpiplex_files/figure-html/qc-1.png)

The dashed lines are the suggested cuts. You decide which groups to
keep; here we take the suggestion and subset.

``` r

obj <- sepi_select_cells(obj, keep = "suggested")
#>  group   n n_pass
#>     S1 409    293
#>     S2 428    178
obj <- obj[, obj$qc_pass]
```

## Embedding

[`sepi_lsi()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_lsi.md)
runs TF-IDF and SVD per mark and leaves out the components that follow
sequencing depth (red points);
[`sepi_wnn()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_wnn.md)
combines the marks.

``` r

obj <- sepi_lsi(obj, n = 20, max_dims = 15, verbose = FALSE)
sepi_plot_depth_cor(obj)
```

![](scEpiplex_files/figure-html/lsi-1.png)

``` r

obj <- sepi_wnn(obj, resolution = 0.5, verbose = FALSE)
sepi_plot_umap(obj, group_by = c("sample", "wnn_res.0.5"))
```

![](scEpiplex_files/figure-html/wnn-1.png)

Every plot function returns a `sepi_plots` object: printing it draws all
plots, `p[[1]]` or `p$name` gives one ggplot, and `p & theme(...)`
changes all of them.

## Next steps

- [`sepi_find_markers()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_find_markers.md):
  the region and mark combinations that define each cluster;
- [`sepi_min_cells()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_min_cells.md):
  how many cells a pseudobulk needs;
- [`sepi_add_epidex_fragments()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_add_epidex_fragments.md)
  and
  [`sepi_export_bigwigs()`](https://sebastian-gregoricchio.github.io/scEpiplex/reference/sepi_export_bigwigs.md):
  normalised tracks per cluster.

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
#> [1] scEpiplex_0.1.0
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
#>  [31] rhdf5filters_1.24.1      Rhdf5lib_2.0.0           BiocParallel_1.46.0     
#>  [34] irlba_2.4.1              parallel_4.6.2           cluster_2.1.8.3         
#>  [37] R6_2.6.1                 ica_1.0-3                bslib_0.12.0            
#>  [40] stringi_1.8.9            RColorBrewer_1.1-3       parallelly_1.50.0       
#>  [43] scattermore_1.2          GenomicRanges_1.64.0     jquerylib_0.1.4         
#>  [46] Rcpp_1.1.2               Seqinfo_1.2.0            RcppRoll_0.4.0          
#>  [49] knitr_1.52               future.apply_1.21.0      sctransform_0.4.3       
#>  [52] IRanges_2.46.0           Matrix_1.7-6             igraph_2.3.4            
#>  [55] tidyselect_1.2.1         yaml_2.3.12              codetools_0.2-20        
#>  [58] listenv_1.1.0            plyr_1.8.9               lattice_0.23-1          
#>  [61] tibble_3.3.1             withr_3.0.3              S7_1.0.1                
#>  [64] evaluate_1.0.5           Rtsne_0.17               future_1.83.0           
#>  [67] fastDummies_1.7.6        desc_1.4.3               Biostrings_2.80.2       
#>  [70] pillar_1.11.1            MatrixGenerics_1.24.0    Seurat_6.0.1            
#>  [73] KernSmooth_2.23-27       stats4_4.6.2             generics_0.1.4          
#>  [76] RcppHNSW_0.7.0           sp_2.2-4                 S4Vectors_0.50.3        
#>  [79] ggplot2_4.0.5            sparseMatrixStats_1.24.0 scales_1.4.0            
#>  [82] globals_0.20.0           glue_1.8.1               tools_4.6.2             
#>  [85] data.table_1.18.6.1      RSpectra_0.16-2          RANN_2.6.3              
#>  [88] fs_2.1.0                 dotCall64_1.2            fastmatch_1.1-8         
#>  [91] cowplot_1.2.0            rhdf5_2.56.1             grid_4.6.2              
#>  [94] tidyr_1.3.2              patchwork_1.3.2          cli_3.6.6               
#>  [97] textshaping_1.1.0        spam_2.11-4              dplyr_1.2.1             
#> [100] uwot_0.2.5               gtable_0.3.6             pls_2.9-0               
#> [103] sass_0.5.0               digest_0.6.39            progressr_1.1.0         
#> [106] BiocGenerics_0.58.1      ggrepel_0.9.8            SeuratObject_5.4.0      
#> [109] farver_2.1.2             htmltools_0.5.9          pkgdown_2.2.1           
#> [112] lifecycle_1.0.5          httr_1.4.9               MASS_7.3-66
```
