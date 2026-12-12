#' Choose the cells to keep
#'
#' Applies your choice after [sepi_qc()] and writes it to the metadata column
#' `qc_pass`. It does not remove anything: subset afterwards with
#' `object <- object[, object$qc_pass]`.
#'
#' `keep` has no default, so the choice is always stated: name the depth groups
#' to keep, give your own cuts, or write `keep = "suggested"` to accept the
#' suggestion of [sepi_qc()]. The `tail` cut (median + `mad_k` x MAD of log10
#' counts) is recomputed for each sample on the highest depth group among the
#' kept barcodes (with `cuts`: above the lower cut). Barcodes with zero
#' counts in any mark are always excluded, because the per-mark LSI cannot use
#' them.
#'
#' @param object A Seurat object after [sepi_qc()].
#' @param keep `"suggested"`, a character vector of depth groups kept in every
#'   sample (e.g. `c("d2", "d3")`), or a named list giving the groups per sample
#'   (e.g. `list(LNCaP = c("d2", "d3"), MCF7 = "d3")`). Ignored when `cuts` is
#'   given.
#' @param cuts Your own thresholds on the counts summed over marks (linear
#'   scale): one number (lower cut for every sample), a named vector (lower cut
#'   per sample), or a named list of `c(lower, upper)` per sample. Without an
#'   upper cut, the tail cut is recomputed on the cells above the lower one.
#' @param mad_k Number of MADs for the tail cut; `NULL` uses the value given to
#'   [sepi_qc()].
#' @param verbose Report the cells kept per sample.
#' @return The object with the metadata columns `qc_pass` (logical) and
#'   `qc_reason` (`"pass"`, `"group_not_kept"`, `"below_cut"`, `"tail"`,
#'   `"zero_counts"`). The applied cuts are stored in
#'   `sepi_misc(object, "qc")$applied`.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sim <- sepi_select_cells(sim, keep = "suggested")
#' table(sim$qc_reason, sim$true_type)
#' @export
sepi_select_cells <- function(object, keep, cuts = NULL, mad_k = NULL, verbose = TRUE) {
  .check_seurat(object)
  qc <- .get_misc(object)$qc
  if (is.null(qc)) stop("run sepi_qc() first.", call. = FALSE)
  if (missing(keep) && is.null(cuts)) {
    .print_suggestion(qc$scores, qc$suggestion, qc$valleys, qc$params)
    stop("'keep' has no default: name the depth groups to keep (e.g. keep = c(\"d2\", \"d3\")), ",
         "give your own 'cuts', or write keep = \"suggested\" to accept the suggestion above.",
         call. = FALSE)
  }
  mad_k <- mad_k %||% qc$params$mad_k
  marks <- qc$params$marks
  md <- object[[]]
  cells <- colnames(object)
  grp <- as.character(md[cells, qc$params$group_by])
  total <- .total_counts(object, marks)[cells]
  lx <- log10(pmax(total, 1))
  lv <- .group_levels(grp)

  # depth group without the tail label
  base <- vapply(seq_along(cells), function(i) {
    ct <- qc$cuts[[grp[i]]]
    if (is.null(ct)) NA_character_ else paste0("d", findInterval(lx[i], ct) + 1L)
  }, character(1))

  lower <- stats::setNames(rep(-Inf, length(lv)), lv)
  upper <- stats::setNames(rep(Inf, length(lv)), lv)
  if (!is.null(cuts)) {
    cl <- .cuts_list(cuts, lv)
    in_range <- logical(length(cells))
    for (g in lv) {
      sel <- grp == g
      lower[g] <- log10(cl[[g]][1])
      up <- if (length(cl[[g]]) > 1L && is.finite(cl[[g]][2])) log10(cl[[g]][2]) else
        .tail_cut_top(lx[sel], base[sel], unique(base[sel & lx >= lower[g]]), mad_k)
      upper[g] <- up
      in_range[sel] <- lx[sel] >= lower[g]
    }
    reason <- ifelse(in_range, "pass", "below_cut")
    keep_desc <- "manual cuts"
  } else {
    kl <- .keep_list(keep, qc$suggestion, lv)
    in_group <- vapply(seq_along(cells), function(i) base[i] %in% kl[[grp[i]]], logical(1))
    for (g in lv) {
      sel <- grp == g
      upper[g] <- .tail_cut_top(lx[sel], base[sel], kl[[g]], mad_k)
      kept_levels <- sort(as.integer(sub("^d", "", kl[[g]])))
      ct <- qc$cuts[[g]]
      if (length(kept_levels) && kept_levels[1] > 1L && length(ct) >= kept_levels[1] - 1L) {
        lower[g] <- ct[kept_levels[1] - 1L]
      }
    }
    reason <- ifelse(in_group, "pass", "group_not_kept")
    keep_desc <- if (identical(keep, "suggested")) "suggested" else "chosen groups"
  }
  reason[reason == "pass" & lx > upper[grp]] <- "tail"
  zero <- Reduce(`|`, lapply(marks, function(m) .mark_totals(object, m)[cells] == 0))
  reason[zero] <- "zero_counts"

  object$qc_pass <- reason == "pass"
  object$qc_reason <- reason
  applied <- data.frame(group = lv, lower = unname(lower[lv]), upper = unname(upper[lv]),
                        n_pass = as.vector(tapply(reason == "pass", factor(grp, levels = lv), sum)),
                        n = as.vector(table(factor(grp, levels = lv))), stringsAsFactors = FALSE)
  qc$applied <- list(table = applied, keep = if (is.null(cuts)) keep else NULL, cuts = cuts,
                     mad_k = mad_k, how = keep_desc)
  object <- .update_misc(object, "qc", qc)
  if (verbose) {
    message("Cells kept (", keep_desc, "); ", sum(zero), " barcode(s) with zero counts in a mark excluded:")
    print(applied[, c("group", "n", "n_pass")], row.names = FALSE)
    message("Subset with: object <- object[, object$qc_pass]")
  }
  object
}

.keep_list <- function(keep, suggestion, levels) {
  if (identical(keep, "suggested")) {
    out <- lapply(levels, function(g) {
      suggestion$depth_group[suggestion$group == g & suggestion$suggested]
    })
    return(stats::setNames(out, levels))
  }
  if (is.list(keep)) {
    miss <- setdiff(levels, names(keep))
    if (length(miss)) {
      stop("'keep' has no entry for ", paste(miss, collapse = ", "), call. = FALSE)
    }
    return(lapply(keep[levels], as.character))
  }
  if (is.character(keep)) {
    if (!all(grepl("^d[0-9]+$", keep))) {
      stop("depth groups are named d1, d2, ...; got ", paste(keep, collapse = ", "), call. = FALSE)
    }
    return(stats::setNames(rep(list(keep), length(levels)), levels))
  }
  stop("'keep' must be \"suggested\", a character vector of depth groups or a named list.",
       call. = FALSE)
}

.cuts_list <- function(cuts, levels) {
  if (is.list(cuts)) {
    miss <- setdiff(levels, names(cuts))
    if (length(miss)) stop("'cuts' has no entry for ", paste(miss, collapse = ", "), call. = FALSE)
    return(lapply(cuts[levels], as.numeric))
  }
  if (is.numeric(cuts) && is.null(names(cuts)) && length(cuts) == 1L) {
    return(stats::setNames(rep(list(cuts), length(levels)), levels))
  }
  if (is.numeric(cuts) && !is.null(names(cuts))) {
    miss <- setdiff(levels, names(cuts))
    if (length(miss)) stop("'cuts' has no entry for ", paste(miss, collapse = ", "), call. = FALSE)
    return(stats::setNames(lapply(levels, function(g) as.numeric(cuts[[g]])), levels))
  }
  stop("'cuts' must be one number, a named vector or a named list of c(lower, upper).",
       call. = FALSE)
}


#' Does depth still drive the clusters?
#'
#' After clustering, a cluster made mostly of cells from the lower depth groups
#' of their sample points to a depth signal left in the embedding (an LSI
#' component that follows depth, or a depth group that is not cells after all).
#'
#' @param object A Seurat object after [sepi_qc()] and clustering.
#' @param cluster_col Metadata column with the clusters (e.g. `"wnn_res.0.5"`).
#' @param depth_col Metadata column with the depth groups.
#' @param group_by Column the depth groups were computed in; `NULL` takes the
#'   one given to [sepi_qc()].
#' @param max_frac Flag clusters in which more than this share of cells is not
#'   from the top depth group of its sample.
#' @param verbose Report the flagged clusters.
#' @return A list: `summary` (cells per cluster, share not from the top depth
#'   group, flag) and `proportions` (cluster x depth group shares).
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sepi_check_mixing(sim, cluster_col = "true_type")$summary
#' @export
sepi_check_mixing <- function(object, cluster_col, depth_col = "qc_depth_group", group_by = NULL,
                              max_frac = 0.8, verbose = TRUE) {
  .check_seurat(object)
  .check_column(object, cluster_col, "cluster_col")
  .check_column(object, depth_col, "depth_col")
  group_by <- group_by %||% .get_misc(object)$qc$params$group_by %||% "sample"
  .check_column(object, group_by)
  md <- object[[]]
  depth <- as.character(md[[depth_col]])
  grp <- as.character(md[[group_by]])
  cl <- as.character(md[[cluster_col]])
  lvl <- suppressWarnings(as.integer(sub("^d", "", depth)))
  top <- tapply(lvl, grp, function(v) if (all(is.na(v))) NA_integer_ else max(v, na.rm = TRUE))
  is_top <- depth == "tail" | (!is.na(lvl) & lvl == top[grp])
  cl_lv <- .group_levels(cl)
  f <- factor(cl, levels = cl_lv)
  non_top <- tapply(!is_top, f, mean)
  summary <- data.frame(cluster = cl_lv, n = as.vector(table(f)),
                        frac_not_top = round(as.vector(non_top), 3),
                        flagged = as.vector(non_top) > max_frac, stringsAsFactors = FALSE)
  prop <- prop.table(table(cluster = f, depth = depth), 1)
  if (verbose) {
    if (any(summary$flagged)) {
      message("Cluster(s) made mostly of lower-depth cells: ",
              paste(summary$cluster[summary$flagged], collapse = ", "),
              ". Depth may still drive the embedding: check sepi_plot_depth_cor() and the kept groups.")
    } else {
      message("No cluster is made mostly of lower-depth cells.")
    }
  }
  list(summary = summary, proportions = prop)
}
