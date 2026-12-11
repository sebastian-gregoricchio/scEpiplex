## Internal helpers shared by the package ------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

.pkg_slot <- "scEpiplex"

# Everything scEpiplex stores in a Seurat object lives in object@misc$scEpiplex.
# The slot is set directly: SeuratObject's Misc<- warns on every overwrite.
.get_misc <- function(object) {
  m <- object@misc[[.pkg_slot]]
  if (is.null(m)) list() else m
}

.set_misc <- function(object, value) {
  object@misc[[.pkg_slot]] <- value
  object
}

.update_misc <- function(object, name, value) {
  m <- .get_misc(object)
  m[[name]] <- value
  .set_misc(object, m)
}

.msg <- function(verbose, ...) {
  if (isTRUE(verbose)) message(...)
  invisible()
}

.check_seurat <- function(object) {
  if (!inherits(object, "Seurat")) {
    stop("'object' must be a Seurat object.", call. = FALSE)
  }
  invisible(TRUE)
}

.check_column <- function(object, column, arg = "group_by") {
  if (is.null(column) || length(column) != 1L || !column %in% colnames(object[[]])) {
    stop("'", arg, "' must name one metadata column of the object (got '",
         paste(column, collapse = ", "), "').", call. = FALSE)
  }
  invisible(TRUE)
}


#' Results stored by scEpiplex in a Seurat object
#'
#' Thresholds, suggestions, chosen dimensions, min-cells curves and the like are
#' stored in the object, next to the metadata columns the functions add.
#'
#' @param object A Seurat object.
#' @param what Name of one stored element: `"epidex"` (where the data were read
#'   from), `"qc"`, `"lsi"`, `"wnn"`, `"min_cells"`, `"marks"`. `NULL` returns
#'   everything.
#' @return A list (or `NULL` when `what` was not stored yet).
#' @examples
#' sim <- sepi_simulate(n_barcodes = 300, verbose = FALSE)
#' names(sepi_misc(sim))
#' @export
sepi_misc <- function(object, what = NULL) {
  .check_seurat(object)
  m <- .get_misc(object)
  if (is.null(what)) m else m[[what]]
}


#' Marks of an object
#'
#' The marks are the assays of class `ChromatinAssay`, in the order they were
#' loaded.
#'
#' @param object A Seurat object with one Signac `ChromatinAssay` per mark.
#' @return Character vector of mark (assay) names.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 300, verbose = FALSE)
#' sepi_marks(sim)
#' @export
sepi_marks <- function(object) {
  .check_seurat(object)
  chrom <- Filter(function(a) inherits(object[[a]], "ChromatinAssay"),
                  SeuratObject::Assays(object))
  chrom <- as.character(unlist(chrom))
  stored <- .get_misc(object)$marks
  if (is.null(stored)) return(chrom)
  c(stored[stored %in% chrom], setdiff(chrom, stored))
}

.resolve_marks <- function(object, marks = NULL) {
  all_marks <- sepi_marks(object)
  if (!length(all_marks)) {
    stop("the object has no ChromatinAssay (one per mark is expected).", call. = FALSE)
  }
  if (is.null(marks)) return(all_marks)
  unknown <- setdiff(marks, all_marks)
  if (length(unknown)) {
    stop("unknown mark(s): ", paste(unknown, collapse = ", "),
         " (available: ", paste(all_marks, collapse = ", "), ").", call. = FALSE)
  }
  marks
}

.counts <- function(object, mark, layer = "counts") {
  SeuratObject::GetAssayData(object, assay = mark, layer = layer)
}

# Counts per cell for one mark, named by cell.
.mark_totals <- function(object, mark) {
  md <- object[[]]
  col <- paste0("nCount_", mark)
  if (col %in% colnames(md)) {
    return(stats::setNames(as.numeric(md[[col]]), rownames(md)))
  }
  x <- Matrix::colSums(.counts(object, mark))
  stats::setNames(as.numeric(x), colnames(object))
}

# Counts per cell summed over marks, named by cell.
.total_counts <- function(object, marks = NULL) {
  marks <- .resolve_marks(object, marks)
  cells <- colnames(object)
  tot <- Reduce(`+`, lapply(marks, function(m) .mark_totals(object, m)[cells]))
  stats::setNames(tot, cells)
}

.safe_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", as.character(x))

.reduction_key <- function(prefix, mark) {
  paste0(prefix, gsub("[^A-Za-z0-9]", "", mark), "_")
}

# The i-th field of "|"-separated cell names (experiment|sample|barcode).
.field <- function(x, i, sep = "|") {
  vapply(strsplit(as.character(x), sep, fixed = TRUE),
         function(p) if (length(p) >= i) p[i] else NA_character_, character(1))
}

# Levels of a metadata column in a stable order.
.group_levels <- function(x) {
  if (is.factor(x)) return(levels(droplevels(x)))
  u <- unique(as.character(x[!is.na(x)]))
  num <- suppressWarnings(as.numeric(u))
  if (!anyNA(num)) u[order(num)] else sort(u)
}

# Bin size of a mark: stored at loading, otherwise the median bin width.
.bin_size <- function(object, mark) {
  bs <- .get_misc(object)$epidex$bin_size
  if (!is.null(bs) && length(bs) == 1L && !is.na(bs)) return(as.integer(bs))
  gr <- .strings_to_granges(rownames(object[[mark]]))
  as.integer(stats::median(GenomicRanges::width(gr)))
}


## Parallel helpers -------------------------------------------------------

.n_cores <- function(n_cores) {
  n <- suppressWarnings(as.integer(n_cores %||% 1L))
  if (length(n) != 1L || is.na(n) || n < 1L) 1L else n
}

# lapply over X: BiocParallel when BPPARAM is given, forked processes
# (copy-on-write, nothing serialised on the way in) when n_cores > 1, plain
# lapply otherwise. Arguments for FUN go through '...'; FUN must not have
# arguments called n_cores or BPPARAM.
.par_lapply <- function(X, FUN, ..., n_cores = 1, BPPARAM = NULL) {
  if (!is.null(BPPARAM)) {
    return(BiocParallel::bplapply(X, FUN, ..., BPPARAM = BPPARAM))
  }
  n <- .n_cores(n_cores)
  if (n <= 1L || length(X) <= 1L) return(lapply(X, FUN, ...))
  if (.Platform$OS.type == "windows") {
    message("'n_cores' uses forked processes, which Windows does not have: running ",
            "serially. Give 'BPPARAM = BiocParallel::SnowParam(...)' instead.")
    return(lapply(X, FUN, ...))
  }
  res <- parallel::mclapply(X, FUN, ..., mc.cores = min(n, length(X)),
                            mc.preschedule = length(X) > 2L * n)
  failed <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(failed)) {
    stop("a parallel job failed: ", conditionMessage(attr(res[[which(failed)[1]]], "condition")),
         call. = FALSE)
  }
  res
}

# Runs expr with a temporary future plan (Seurat's own parallel steps). With
# n_cores = 1 the user's plan is left alone.
.with_future <- function(n_cores, expr) {
  n <- .n_cores(n_cores)
  if (n <= 1L) return(expr)
  old_opt <- options(future.globals.maxSize = Inf)
  old_plan <- future::plan(future::multicore, workers = n)
  on.exit({
    future::plan(old_plan)
    options(old_opt)
  }, add = TRUE)
  expr
}
