#' The region and mark combinations that define each cluster
#'
#' Runs `Seurat::FindMarkers()` on each mark's assay (TF-IDF data from
#' [sepi_lsi()]): each cluster against all other cells, or `ident_1` against
#' `ident_2`. The results of all marks are ranked together per cluster, so the
#' table answers "which regions, in which mark, set this cluster apart".
#'
#' Gains and losses are both kept: losing H3K27me3 can define a cluster as much
#' as gaining H3K27ac. p-values are adjusted with Benjamini-Hochberg across all
#' marks and regions of a cluster, so the ranks compare across marks.
#'
#' This is a cell-level marker search. It does not replace a replicate-aware
#' comparison of pseudobulks between conditions.
#'
#' @param object A Seurat object after [sepi_lsi()].
#' @param group_by Metadata column with the clusters; `NULL` takes the first
#'   cluster column of [sepi_wnn()].
#' @param ident_1 Cluster(s) to test; `NULL` tests every cluster.
#' @param ident_2 Cluster(s) to compare with; `NULL` compares with all other cells.
#' @param marks Marks to test; `NULL` for all marks of the LSI.
#' @param test `"wilcox"` (fast; faster still with the presto package) or
#'   `"LR"` (logistic regression with the mark's depth as a latent variable, as
#'   Signac recommends for sparse chromatin data; much slower).
#' @param min_pct Only test regions with counts in at least this share of cells
#'   in either group.
#' @param logfc_threshold Only test regions with at least this |log2 fold change|.
#' @param n_cores Number of marks tested in parallel (forked processes).
#' @param BPPARAM A BiocParallel parameter object; overrides `n_cores`.
#' @param verbose Report progress.
#' @return A list with `markers` (group, mark, region, log2FC, pct_in, pct_out,
#'   p_val, p_adj, direction `"gain"`/`"loss"`, rank within the group) and
#'   `weights` (mean WNN weight of each mark per cluster, when [sepi_wnn()] was
#'   run). The column and test are stored as attributes.
#' @seealso [sepi_plot_markers()]
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
#' sim <- sim[, sim$qc_pass & sim$true_type == "cell"]
#' sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#' mk <- sepi_find_markers(sim, group_by = "true_state", marks = c("H3K27ac", "H3K4me3"))
#' head(mk$markers)
#' @export
sepi_find_markers <- function(object, group_by = NULL, ident_1 = NULL, ident_2 = NULL,
                              marks = NULL, test = c("wilcox", "LR"), min_pct = 0.05,
                              logfc_threshold = 0.25, n_cores = 1, BPPARAM = NULL,
                              verbose = TRUE) {
  .check_seurat(object)
  test <- match.arg(test)
  lsi <- .get_misc(object)$lsi
  if (is.null(lsi)) {
    stop("run sepi_lsi() first: the tests use the TF-IDF-normalised data.", call. = FALSE)
  }
  marks <- .resolve_marks(object, marks %||% lsi$marks)
  group_by <- group_by %||% .get_misc(object)$wnn$cluster_cols[1]
  if (is.null(group_by)) stop("give 'group_by' (no clusters from sepi_wnn() found).", call. = FALSE)
  .check_column(object, group_by)
  md <- object[[]]
  lev <- .group_levels(md[[group_by]])
  idents <- if (is.null(ident_1)) lev else as.character(ident_1)
  .msg(verbose, "Testing ", length(idents), " group(s) in ", length(marks), " marks")
  res <- .par_lapply(marks, .markers_one, object = object, group_by = group_by, idents = idents,
                     ident_2 = ident_2, test = test, min_pct = min_pct,
                     logfc_threshold = logfc_threshold, n_cores = n_cores, BPPARAM = BPPARAM)
  mk <- do.call(rbind, res)
  if (is.null(mk) || !nrow(mk)) {
    warning("no region passed the filters.", call. = FALSE)
    mk <- data.frame(group = character(0), mark = character(0), region = character(0),
                     log2FC = numeric(0), pct_in = numeric(0), pct_out = numeric(0),
                     p_val = numeric(0), stringsAsFactors = FALSE)
  }
  mk$p_adj <- if (nrow(mk)) stats::ave(mk$p_val, mk$group, FUN = function(p) stats::p.adjust(p, "BH")) else numeric(0)
  mk$direction <- ifelse(mk$log2FC > 0, "gain", "loss")
  mk <- mk[order(match(mk$group, idents), mk$p_adj, -abs(mk$log2FC)), , drop = FALSE]
  mk$rank <- if (nrow(mk)) stats::ave(seq_len(nrow(mk)), mk$group, FUN = seq_along) else integer(0)
  rownames(mk) <- NULL

  w_cols <- grep("\\.weight$", colnames(md), value = TRUE)
  weights <- NULL
  if (length(w_cols)) {
    weights <- stats::aggregate(md[w_cols], by = list(group = as.character(md[[group_by]])),
                                FUN = mean)
    names(weights) <- sub("\\.weight$", "", names(weights))
    weights <- weights[order(match(weights$group, lev)), , drop = FALSE]
    rownames(weights) <- NULL
  }
  out <- list(markers = mk, weights = weights)
  attr(out, "group_by") <- group_by
  attr(out, "test") <- test
  out
}

.markers_one <- function(mark, object, group_by, idents, ident_2, test, min_pct, logfc_threshold) {
  out <- lapply(idents, function(id) {
    mk <- tryCatch(
      Seurat::FindMarkers(object, ident.1 = id, ident.2 = ident_2, group.by = group_by,
                          assay = mark, test.use = test, min.pct = min_pct,
                          logfc.threshold = logfc_threshold,
                          latent.vars = if (test == "LR") paste0("nCount_", mark) else NULL,
                          verbose = FALSE),
      error = function(e) {
        warning(mark, ", group ", id, ": ", conditionMessage(e), call. = FALSE)
        NULL
      })
    if (is.null(mk) || !nrow(mk)) return(NULL)
    data.frame(group = id, mark = mark, region = rownames(mk), log2FC = mk$avg_log2FC,
               pct_in = mk$pct.1, pct_out = mk$pct.2, p_val = mk$p_val,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}
