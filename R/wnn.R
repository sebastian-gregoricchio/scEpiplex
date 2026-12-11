#' Joint embedding of all marks (weighted nearest neighbours)
#'
#' Combines the marks with Seurat's weighted nearest neighbours: each cell
#' weights the marks by how informative they are for it. Then a UMAP of the
#' joint graph (reduction `wnn.umap`) and clusters at one or more resolutions.
#'
#' @param object A Seurat object after [sepi_lsi()].
#' @param marks Marks to combine (at least two); `NULL` for all marks of the LSI.
#' @param k Number of neighbours (`k.nn` of `Seurat::FindMultiModalNeighbors()`).
#' @param resolution One or more clustering resolutions; each gets its own
#'   metadata column `wnn_res.<resolution>`.
#' @param algorithm Clustering algorithm of `Seurat::FindClusters()` (3 = SLM).
#' @param seed Seed of the UMAP and the clustering.
#' @param n_cores Workers for Seurat's own parallel steps (a temporary
#'   `future::plan(multicore)`; your plan is restored afterwards).
#' @param verbose Report progress.
#' @return The object with the graphs `wknn` and `wsnn`, the neighbours
#'   `weighted.nn`, the reduction `wnn.umap`, the cluster columns
#'   `wnn_res.<resolution>` and the mark weights `<mark>.weight`.
#' @seealso [sepi_plot_umap()], [sepi_plot_mark_weights()], [sepi_check_mixing()]
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
#' sim <- sim[, sim$qc_pass]
#' sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#' sim <- sepi_wnn(sim, resolution = c(0.3, 0.8))
#' table(sim$wnn_res.0.3, sim$true_state)
#' @export
sepi_wnn <- function(object, marks = NULL, k = 20, resolution = 0.5, algorithm = 3, seed = 42,
                     n_cores = 1, verbose = TRUE) {
  .check_seurat(object)
  lsi <- .get_misc(object)$lsi
  if (is.null(lsi)) stop("run sepi_lsi() first.", call. = FALSE)
  marks <- marks %||% lsi$marks
  if (length(marks) < 2L) stop("WNN needs at least two marks.", call. = FALSE)
  missing_lsi <- setdiff(marks, lsi$marks)
  if (length(missing_lsi)) stop("no LSI for ", paste(missing_lsi, collapse = ", "), call. = FALSE)
  .msg(verbose, "Weighted nearest neighbours of ", length(marks), " marks")
  object <- .with_future(n_cores, .wnn_steps(object, marks, lsi$dims, k, resolution,
                                             algorithm, seed))
  cols <- paste0("wnn_res.", resolution)
  object <- .update_misc(object, "wnn", list(marks = marks, dims = lsi$dims[marks], k = k,
                                             resolution = resolution, algorithm = algorithm,
                                             cluster_cols = cols))
  if (verbose) {
    for (cc in cols) message("  ", cc, ": ", length(unique(object[[]][[cc]])), " clusters")
  }
  object
}

.wnn_steps <- function(object, marks, dims, k, resolution, algorithm, seed) {
  object <- Seurat::FindMultiModalNeighbors(object,
                                            reduction.list = as.list(paste0("lsi_", marks)),
                                            dims.list = unname(dims[marks]), k.nn = k,
                                            verbose = FALSE)
  object <- Seurat::RunUMAP(object, nn.name = "weighted.nn", reduction.name = "wnn.umap",
                            reduction.key = "wnnUMAP_", seed.use = seed, verbose = FALSE)
  for (r in resolution) {
    object <- Seurat::FindClusters(object, graph.name = "wsnn", algorithm = algorithm,
                                   resolution = r, random.seed = seed, verbose = FALSE)
    src <- paste0("wsnn_res.", r)
    dst <- paste0("wnn_res.", r)
    object@meta.data[[dst]] <- object@meta.data[[src]]
    object@meta.data[[src]] <- NULL
  }
  object
}
