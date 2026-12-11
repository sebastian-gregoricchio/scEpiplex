#' Pseudobulk counts per group of cells
#'
#' Sums the bin counts of the cells of each group, per mark.
#'
#' @param object A Seurat object with one ChromatinAssay per mark.
#' @param group_by Metadata column defining the groups (cells with `NA` are left out).
#' @param marks Marks to sum; `NULL` for all.
#' @param layer Assay layer to sum (`"counts"`).
#' @return A named list, one sparse matrix per mark (bins x groups). Attribute
#'   `groups`: a data.frame with each group's number of cells and total counts
#'   per mark; attribute `group_by`: the column used.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 300, verbose = FALSE)
#' pb <- sepi_pseudobulk(sim, group_by = "sample")
#' attr(pb, "groups")
#' @export
sepi_pseudobulk <- function(object, group_by, marks = NULL, layer = "counts") {
  .check_seurat(object)
  .check_column(object, group_by)
  marks <- .resolve_marks(object, marks)
  g <- object[[]][colnames(object), group_by]
  keep <- !is.na(g)
  cells <- colnames(object)[keep]
  f <- factor(as.character(g[keep]), levels = .group_levels(g[keep]))
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                              dims = c(length(f), nlevels(f)),
                              dimnames = list(cells, levels(f)))
  pb <- lapply(marks, function(m) .counts(object, m, layer)[, cells, drop = FALSE] %*% ind)
  names(pb) <- marks
  info <- data.frame(group = levels(f), n_cells = as.vector(table(f)), stringsAsFactors = FALSE)
  for (m in marks) info[[paste0("total_", m)]] <- as.vector(Matrix::colSums(pb[[m]]))
  attr(pb, "groups") <- info
  attr(pb, "group_by") <- group_by
  pb
}


#' How many cells does a pseudobulk need?
#'
#' Asks whether two independent sets of n cells from the same group give the
#' same profile, for growing n. For each group, mark, bin size and n (up to half
#' the group), `n_pairs` pairs of non-overlapping n-cell sets are drawn and
#' summed into pseudobulks, and three metrics are computed:
#' - **reproducibility**: Pearson correlation between the two pseudobulks of
#'   log1p(counts / mean counts per bin), over the bins with counts in the whole
#'   group;
#' - **recall**: share of the whole group's top `top_frac` bins that are also in
#'   the top `top_frac` of an n-cell pseudobulk;
#' - **coverage**: share of bins with at least one count. Shown as context only:
#'   it measures depth rather than representativeness. Background reads raise it
#'   for every mark, and a sharp mark such as H3K4me3 never covers most of the
#'   genome however well it is captured.
#'
#' The suggested minimum is the smallest n whose median reproducibility reaches
#' `r_min`, per mark; for a group, the mark that needs most cells decides. The
#' answer depends on the bin size, so `bin_sizes` sums bins into coarser ones and
#' reports each. A group can only be tested up to half its size: small groups
#' show only the start of the curve.
#'
#' @param object A Seurat object (normally subset to the cells you kept).
#' @param group_by Metadata column with the groups (clusters).
#' @param marks Marks to test; `NULL` for all.
#' @param n_grid Numbers of cells tested.
#' @param n_pairs Pairs drawn per n.
#' @param bin_sizes Extra (coarser) bin sizes in bp, multiples of the native one.
#' @param r_min Median reproducibility a pseudobulk must reach.
#' @param top_frac Share of bins used for the recall.
#' @param seed Seed of the draws (results do not depend on `n_cores`).
#' @param n_cores Number of group x mark x bin size jobs run in parallel (forked
#'   processes).
#' @param BPPARAM A BiocParallel parameter object; overrides `n_cores`.
#' @param verbose Report the suggestion.
#' @return The object; the draws, the medians, the minimum per mark and per
#'   group are in `sepi_misc(object, "min_cells")`.
#' @seealso [sepi_plot_min_cells()], [sepi_export_bigwigs()]
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sim[, sim$true_type == "cell"]
#' sim <- sepi_min_cells(sim, group_by = "sample", marks = c("H3K4me3", "H3K27me3"),
#'                       n_grid = c(5, 10, 20, 40), n_pairs = 5)
#' sepi_misc(sim, "min_cells")$per_group
#' @export
sepi_min_cells <- function(object, group_by, marks = NULL,
                           n_grid = c(10, 20, 50, 100, 200, 500, 1000, 2000), n_pairs = 10,
                           bin_sizes = NULL, r_min = 0.9, top_frac = 0.05, seed = 1,
                           n_cores = 1, BPPARAM = NULL, verbose = TRUE) {
  .check_seurat(object)
  .check_column(object, group_by)
  marks <- .resolve_marks(object, marks)
  n_grid <- sort(unique(as.integer(n_grid)))
  g <- as.character(object[[]][colnames(object), group_by])
  groups <- split(colnames(object)[!is.na(g)], factor(g[!is.na(g)], levels = .group_levels(g)))
  too_small <- names(groups)[lengths(groups) < 2L * min(n_grid)]
  if (length(too_small)) {
    .msg(verbose, "Skipping group(s) with fewer than ", 2L * min(n_grid), " cells: ",
         paste(too_small, collapse = ", "))
  }
  groups <- groups[lengths(groups) >= 2L * min(n_grid)]
  if (!length(groups)) stop("no group has at least 2 x min(n_grid) cells.", call. = FALSE)
  native <- .bin_size(object, marks[1])
  sizes <- sort(unique(c(native, as.integer(bin_sizes))))
  bad <- sizes[sizes %% native != 0L]
  if (length(bad)) {
    stop("bin sizes must be multiples of the native one (", native, "): ",
         paste(bad, collapse = ", "), call. = FALSE)
  }

  jobs <- expand.grid(group = names(groups), mark = marks, bin_size = sizes,
                      stringsAsFactors = FALSE)
  .msg(verbose, "Drawing pseudobulks: ", nrow(jobs), " group x mark x bin size combinations")
  res <- .par_lapply(seq_len(nrow(jobs)), .min_cells_job, jobs = jobs, object = object,
                     groups = groups, native = native, n_grid = n_grid, n_pairs = n_pairs,
                     top_frac = top_frac, seed = seed, n_cores = n_cores, BPPARAM = BPPARAM)
  res <- do.call(rbind, res)
  if (is.null(res) || !nrow(res)) stop("no draws could be made.", call. = FALSE)

  summ <- stats::aggregate(cbind(reproducibility, recall, coverage) ~ group + mark + bin_size + n,
                           data = res, FUN = function(v) stats::median(v, na.rm = TRUE),
                           na.action = stats::na.pass)
  summ <- summ[order(summ$group, summ$mark, summ$bin_size, summ$n), ]
  per_mark <- do.call(rbind, lapply(
    split(summ, list(summ$group, summ$mark, summ$bin_size), drop = TRUE), function(d) {
      ok <- which(d$reproducibility >= r_min)
      data.frame(group = d$group[1], mark = d$mark[1], bin_size = d$bin_size[1],
                 min_cells = if (length(ok)) d$n[ok[1]] else NA_real_,
                 max_tested = max(d$n), stringsAsFactors = FALSE)
    }))
  per_group <- do.call(rbind, lapply(
    split(per_mark, list(per_mark$group, per_mark$bin_size), drop = TRUE), function(d) {
      na <- is.na(d$min_cells)
      data.frame(group = d$group[1], bin_size = d$bin_size[1],
                 min_cells = if (any(na)) NA_real_ else max(d$min_cells),
                 limiting_mark = if (any(na)) paste(d$mark[na], collapse = ",") else
                   d$mark[which.max(d$min_cells)],
                 note = if (any(na)) "not reached within the cells available" else "",
                 stringsAsFactors = FALSE)
    }))
  rownames(per_mark) <- NULL
  rownames(per_group) <- NULL
  object <- .update_misc(object, "min_cells", list(
    params = list(group_by = group_by, marks = marks, n_grid = n_grid, n_pairs = n_pairs,
                  bin_sizes = sizes, native_bin_size = native, r_min = r_min,
                  top_frac = top_frac, seed = seed),
    draws = res, summary = summ, per_mark = per_mark, per_group = per_group))
  if (verbose) {
    message("Smallest number of cells reaching median reproducibility >= ", r_min, ":")
    print(per_group, row.names = FALSE)
  }
  object
}

.min_cells_job <- function(i, jobs, object, groups, native, n_grid, n_pairs, top_frac, seed) {
  g <- jobs$group[i]
  m <- jobs$mark[i]
  bs <- jobs$bin_size[i]
  x <- .counts(object, m)[, groups[[g]], drop = FALSE]
  if (bs != native) x <- .rebin(x, bs)
  bulk <- as.numeric(Matrix::rowSums(x))
  sig <- bulk > 0
  k <- max(1L, ceiling(top_frac * nrow(x)))
  top_full <- order(-bulk)[seq_len(k)]
  nc <- ncol(x)
  ns <- n_grid[n_grid <= floor(nc / 2)]
  if (!length(ns)) return(NULL)
  draws <- withr::with_seed(seed + i, lapply(ns, function(n) {
    do.call(rbind, lapply(seq_len(n_pairs), function(p) {
      idx <- sample.int(nc, 2L * n)
      a <- as.numeric(Matrix::rowSums(x[, idx[seq_len(n)], drop = FALSE]))
      b <- as.numeric(Matrix::rowSums(x[, idx[n + seq_len(n)], drop = FALSE]))
      # counts relative to the average bin: one count weighs the same at every
      # depth (log1p of CPM gives a single count a huge value in a sparse
      # pseudobulk, which makes few cells look reproducible)
      la <- log1p(a / max(mean(a), 1e-12))
      lb <- log1p(b / max(mean(b), 1e-12))
      r <- if (sum(sig) > 2L) suppressWarnings(stats::cor(la[sig], lb[sig])) else NA_real_
      top_a <- order(-a)[seq_len(k)]
      data.frame(n = n, pair = p, reproducibility = r,
                 recall = length(intersect(top_a, top_full)) / k, coverage = mean(a > 0))
    }))
  }))
  out <- do.call(rbind, draws)
  data.frame(group = g, mark = m, bin_size = bs, out, stringsAsFactors = FALSE)
}
