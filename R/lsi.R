#' Per-mark LSI with automatic choice of dimensions
#'
#' For each mark: TF-IDF normalisation, top features and truncated SVD (latent
#' semantic indexing), stored as the reduction `lsi_<mark>`. Then each of the
#' first `depth_cor_n` components is correlated with log10 of that mark's own
#' counts per cell; components with |r| above `depth_cor_max` follow
#' sequencing depth and are left out of the dimensions used downstream. The
#' first component usually is one of them.
#'
#' @param object A Seurat object, subset to the cells you kept (no cell may have
#'   zero counts in a mark).
#' @param marks Marks to process; `NULL` for all.
#' @param n Number of SVD components.
#' @param min_cutoff `min.cutoff` of `Signac::FindTopFeatures()` (`"q5"`: bins
#'   above the 5th percentile of counts).
#' @param depth_cor_n Number of leading components tested against depth.
#' @param depth_cor_max Components with |r| above this are dropped.
#' @param max_dims Dimensions considered: `1:max_dims`, minus the dropped ones.
#' @param dims Optional named list (mark -> dimensions) overriding the automatic
#'   choice for those marks.
#' @param n_cores Number of marks processed in parallel (forked processes; each
#'   works on one mark, so memory grows with the number of workers).
#' @param BPPARAM A BiocParallel parameter object; overrides `n_cores`.
#' @param verbose Report progress and the dropped components.
#' @return The object with the reductions `lsi_<mark>`, TF-IDF data in each
#'   mark's `data` layer, and the correlations and chosen dimensions in
#'   `sepi_misc(object, "lsi")`.
#' @seealso [sepi_plot_depth_cor()], [sepi_wnn()], [sepi_umap_marks()]
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
#' sim <- sim[, sim$qc_pass]
#' sim <- sepi_lsi(sim, n = 20, max_dims = 15)
#' sepi_misc(sim, "lsi")$dims
#' @export
sepi_lsi <- function(object, marks = NULL, n = 50, min_cutoff = "q5", depth_cor_n = 10,
                     depth_cor_max = 0.5, max_dims = 30, dims = NULL, n_cores = 1,
                     BPPARAM = NULL, verbose = TRUE) {
  .check_seurat(object)
  marks <- .resolve_marks(object, marks)
  zero <- vapply(marks, function(m) sum(.mark_totals(object, m) == 0), numeric(1))
  if (any(zero > 0)) {
    stop("cells with zero counts in a mark (",
         paste(sprintf("%s: %d", marks[zero > 0], zero[zero > 0]), collapse = ", "),
         "). Run sepi_select_cells() and subset the object first.", call. = FALSE)
  }
  max_dims <- min(max_dims, n)
  depth_cor_n <- min(depth_cor_n, n)
  .msg(verbose, "TF-IDF, top features and SVD for ", length(marks), " marks")
  res <- .par_lapply(marks, .lsi_one, object = object, n = n, min_cutoff = min_cutoff,
                     n_cores = n_cores, BPPARAM = BPPARAM)
  for (i in seq_along(marks)) {
    object[[marks[i]]] <- res[[i]]$assay
    object[[paste0("lsi_", marks[i])]] <- res[[i]]$reduction
  }
  rm(res)

  dc <- do.call(rbind, lapply(marks, function(m) {
    emb <- SeuratObject::Embeddings(object, reduction = paste0("lsi_", m))
    k <- min(depth_cor_n, ncol(emb))
    depth <- log10(.mark_totals(object, m)[rownames(emb)])
    r <- as.vector(stats::cor(emb[, seq_len(k), drop = FALSE], depth))
    data.frame(mark = m, component = seq_len(k), r = r, stringsAsFactors = FALSE)
  }))
  dc$dropped <- abs(dc$r) > depth_cor_max
  chosen <- lapply(marks, function(m) {
    setdiff(seq_len(max_dims), dc$component[dc$mark == m & dc$dropped])
  })
  names(chosen) <- marks
  if (!is.null(dims)) {
    unknown <- setdiff(names(dims), marks)
    if (length(unknown)) stop("'dims' names unknown mark(s): ", paste(unknown, collapse = ", "), call. = FALSE)
    for (m in names(dims)) chosen[[m]] <- as.integer(dims[[m]])
  }
  dc$used <- vapply(seq_len(nrow(dc)), function(i) dc$component[i] %in% chosen[[dc$mark[i]]],
                    logical(1))
  object <- .update_misc(object, "lsi", list(
    marks = marks, n = n, min_cutoff = min_cutoff, depth_cor_n = depth_cor_n,
    depth_cor_max = depth_cor_max, max_dims = max_dims, depth_cor = dc, dims = chosen,
    dims_set_by_user = names(dims)))
  if (verbose) {
    for (m in marks) {
      dropped <- dc$component[dc$mark == m & dc$dropped]
      message("  ", m, ": dropped component(s) ",
              if (length(dropped)) paste(dropped, collapse = ", ") else "none",
              "; using ", length(chosen[[m]]), " dimensions",
              if (m %in% names(dims)) " (set by you)" else "")
    }
  }
  object
}

.lsi_one <- function(mark, object, n, min_cutoff) {
  SeuratObject::DefaultAssay(object) <- mark
  object <- Signac::RunTFIDF(object, assay = mark, verbose = FALSE)
  object <- Signac::FindTopFeatures(object, assay = mark, min.cutoff = min_cutoff, verbose = FALSE)
  red <- paste0("lsi_", mark)
  object <- Signac::RunSVD(object, assay = mark, n = n, reduction.name = red,
                           reduction.key = .reduction_key("LSI", mark), verbose = FALSE)
  list(assay = object[[mark]], reduction = object[[red]])
}


#' UMAP of each mark on its own
#'
#' Runs UMAP on each mark's LSI with the dimensions chosen by [sepi_lsi()],
#' stored as the reductions `umap_<mark>`. It shows what each mark separates by
#' itself.
#'
#' @param object A Seurat object after [sepi_lsi()].
#' @param marks Marks to process; `NULL` for all marks of the LSI.
#' @param seed Seed of the UMAP.
#' @param n_cores Number of marks processed in parallel (forked processes).
#' @param BPPARAM A BiocParallel parameter object; overrides `n_cores`.
#' @param verbose Report progress.
#' @return The object with the reductions `umap_<mark>`.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
#' sim <- sim[, sim$qc_pass]
#' sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#' sim <- sepi_umap_marks(sim, marks = c("H3K27ac", "H3K27me3"))
#' sepi_plot_umap(sim, reduction = c("umap_H3K27ac", "umap_H3K27me3"), group_by = "true_state")
#' @export
sepi_umap_marks <- function(object, marks = NULL, seed = 42, n_cores = 1, BPPARAM = NULL,
                            verbose = TRUE) {
  .check_seurat(object)
  lsi <- .get_misc(object)$lsi
  if (is.null(lsi)) stop("run sepi_lsi() first.", call. = FALSE)
  marks <- marks %||% lsi$marks
  missing_lsi <- setdiff(marks, lsi$marks)
  if (length(missing_lsi)) stop("no LSI for ", paste(missing_lsi, collapse = ", "), call. = FALSE)
  .msg(verbose, "UMAP for ", length(marks), " marks")
  res <- .par_lapply(marks, .umap_one, object = object, dims = lsi$dims, seed = seed,
                     n_cores = n_cores, BPPARAM = BPPARAM)
  for (i in seq_along(marks)) object[[paste0("umap_", marks[i])]] <- res[[i]]
  object
}

.umap_one <- function(mark, object, dims, seed) {
  red <- paste0("umap_", mark)
  object <- Seurat::RunUMAP(object, reduction = paste0("lsi_", mark), dims = dims[[mark]],
                            reduction.name = red, reduction.key = .reduction_key("UMAP", mark),
                            seed.use = seed, verbose = FALSE)
  object[[red]]
}
