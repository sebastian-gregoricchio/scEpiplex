#' Build a scEpiplex object from count matrices
#'
#' Builds one Seurat object with one Signac `ChromatinAssay` per mark from a
#' list of bins x cells count matrices. [sepi_load_epidex()] and
#' [sepi_simulate()] both use it, and it is the way in for data from other
#' assays (MulTI-Tag, nano-CUT&Tag, multi-CUT&Tag and the like).
#'
#' Every assay gets the same cells in the same order (zero counts where a cell
#' has none for a mark). Bins without counts in any cell are dropped, which also
#' removes blacklisted bins.
#'
#' @param counts Named list of count matrices, one per mark (the names become
#'   the assay names). Rows are bins named `chrom:start-end` (0-based start, as
#'   in AnnData files) or `chrom-start-end` (1-based start, as in Signac);
#'   columns are cells. Any matrix class that converts to a sparse matrix works.
#' @param sample Sample of each cell: a vector named by cell, an unnamed vector in
#'   the order of the union of the cell names, or one value for all cells.
#'   `NULL` takes the second field of cell names of the form
#'   `<experiment>|<sample>|<barcode>`.
#' @param metadata Optional data.frame of extra cell metadata, with cell names as
#'   row names.
#' @param fragments Optional named list, mark -> paths of fragment files
#'   (bgzipped and tabix-indexed; a missing `.tbi` index is written). The cell
#'   barcodes in the files must be the cell names of the object.
#' @param project Project name of the Seurat object.
#' @param drop_contigs Regular expression; bins on contigs whose name matches are
#'   dropped. The default `"_"` drops contigs such as `chrUn_KI270302v1`, whose
#'   underscores Seurat would rewrite. `NULL` keeps every contig.
#' @param verbose Report progress.
#' @return A Seurat object, with the marks recorded in `sepi_misc(object, "marks")`.
#' @examples
#' set.seed(1)
#' starts <- seq.int(0L, 990000L, by = 10000L)
#' bins <- paste0("chr1:", starts, "-", starts + 10000L)
#' cells <- paste0("EXP|S", rep(1:2, each = 20), "|", 1:40)
#' mk <- function() {
#'   Matrix::rsparsematrix(length(bins), length(cells), density = 0.2,
#'                         rand.x = function(n) rpois(n, 3) + 1,
#'                         dimnames = list(bins, cells))
#' }
#' obj <- sepi_create(list(H3K27ac = mk(), H3K27me3 = mk()))
#' table(obj$sample)
#' @export
sepi_create <- function(counts, sample = NULL, metadata = NULL, fragments = NULL,
                        project = "scEpiplex", drop_contigs = "_", verbose = TRUE) {
  if (!is.list(counts) || is.null(names(counts)) || any(!nzchar(names(counts)))) {
    stop("'counts' must be a named list of count matrices, one per mark.", call. = FALSE)
  }
  marks <- names(counts)
  if (anyDuplicated(marks)) stop("duplicated mark names in 'counts'.", call. = FALSE)
  cells <- unique(unlist(lapply(counts, colnames), use.names = FALSE))
  if (!length(cells)) {
    stop("the count matrices need cell names as column names.", call. = FALSE)
  }
  sample <- .resolve_sample(sample, cells)

  obj <- NULL
  for (m in marks) {
    .msg(verbose, "  ", m)
    mat <- .pad_cells(.as_dgc(counts[[m]]), cells)
    if (is.null(rownames(mat))) stop("the matrix of ", m, " has no row (bin) names.", call. = FALSE)
    ranges <- .strings_to_granges(rownames(mat))
    keep <- Matrix::rowSums(mat) > 0
    if (!is.null(drop_contigs)) {
      keep <- keep & !grepl(drop_contigs, as.character(GenomicRanges::seqnames(ranges)))
    }
    mat <- mat[keep, , drop = FALSE]
    ranges <- ranges[keep]
    if (!nrow(mat)) stop("no bins with counts left for ", m, ".", call. = FALSE)
    rownames(mat) <- Signac::GRangesToString(ranges, sep = c("-", "-"))
    assay <- Signac::CreateChromatinAssay(counts = mat, ranges = ranges, sep = c("-", "-"),
                                          verbose = FALSE)
    if (is.null(obj)) {
      obj <- SeuratObject::CreateSeuratObject(counts = assay, assay = m, project = project)
    } else {
      obj[[m]] <- assay
    }
    rm(mat, assay)
  }
  obj$sample <- unname(sample[colnames(obj)])

  if (!is.null(metadata)) {
    metadata <- as.data.frame(metadata)
    miss <- setdiff(colnames(obj), rownames(metadata))
    if (length(miss)) {
      stop("'metadata' has no row for ", length(miss), " cell(s), e.g. ", miss[1], call. = FALSE)
    }
    obj <- SeuratObject::AddMetaData(obj, metadata[colnames(obj), , drop = FALSE])
  }

  obj <- .set_misc(obj, list(version = as.character(utils::packageVersion("scEpiplex")),
                             marks = marks))
  if (!is.null(fragments)) obj <- .attach_fragments(obj, fragments, verbose = verbose)
  obj
}

.resolve_sample <- function(sample, cells) {
  if (is.null(sample)) {
    smp <- .field(cells, 2)
    if (anyNA(smp)) {
      stop("'sample' is missing and the cell names do not have the form ",
           "<experiment>|<sample>|<barcode> (e.g. '", cells[is.na(smp)][1], "').", call. = FALSE)
    }
    return(stats::setNames(smp, cells))
  }
  if (length(sample) == 1L && is.null(names(sample))) {
    return(stats::setNames(rep(as.character(sample), length(cells)), cells))
  }
  if (is.null(names(sample))) {
    if (length(sample) != length(cells)) {
      stop("an unnamed 'sample' needs one value per cell (", length(cells), ").", call. = FALSE)
    }
    return(stats::setNames(as.character(sample), cells))
  }
  miss <- setdiff(cells, names(sample))
  if (length(miss)) {
    stop("'sample' has no value for ", length(miss), " cell(s), e.g. ", miss[1], call. = FALSE)
  }
  stats::setNames(as.character(sample[cells]), cells)
}
