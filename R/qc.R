#' Quality control: depth groups and a suggested cell call
#'
#' Finds the depth groups of each sample and suggests which ones hold cells. It
#' never removes barcodes: it adds metadata columns and stores a suggestion
#' that you accept or change with [sepi_select_cells()].
#'
#' **Depth groups.** Per value of `group_by` (sample), on log10 of the counts
#' summed over marks:
#' - `method = "density"`: cuts at the minima of a kernel density estimate
#'   between its peaks. A peak must hold at least `min_mode_frac` of the
#'   barcodes, and a minimum must be lower than `valley_ratio` times the lower
#'   of its two neighbouring peaks; otherwise neighbouring groups are merged.
#' - `method = "gmm"`: a Gaussian mixture (mclust, 1 to 5 components chosen by
#'   BIC); cuts where the most probable component changes.
#'
#' Groups are named by rank, `d1` (lowest) to `dK`. Barcodes above
#' median + `mad_k` x MAD of log10 counts within the suggested groups form the
#' group `tail` (doublets, clumps).
#'
#' **Enrichment.** For each mark, a barcode's share of counts in the top
#' `top_frac` bins of the pseudobulk of the sample's highest-depth group. A
#' real cell, even a shallow one, puts a large share of its reads in those bins;
#' a background barcode spreads them. The reference bins are cross-fitted: the
#' top group is split into random halves, bins defined on one half score the
#' other half, so the top group does not score itself.
#'
#' **Suggestion.** Per sample, group and mark, the median enrichment is scaled
#' from 0 (lowest group) to 1 (highest group). A group is suggested when its
#' scaled enrichment is at least 0.5 in the majority of marks. With one depth
#' group only, everything is suggested, with a warning.
#'
#' @param object A Seurat object with one ChromatinAssay per mark.
#' @param group_by Metadata column whose values get their own thresholds
#'   (normally `"sample"`).
#' @param method `"density"` or `"gmm"` (needs the mclust package).
#' @param min_mode_frac Smallest share of a sample's barcodes a depth group may hold.
#' @param bw_adjust Bandwidth multiplier of the density estimate (`method = "density"`).
#'   Below 1 the density follows the data more closely, so close peaks (background
#'   and shallow cells) are separated; a peak split in two is harmless, since both
#'   halves get the same enrichment and the same suggestion.
#' @param valley_ratio A density minimum separates two groups only when it is
#'   below this fraction of the lower neighbouring peak (`method = "density"`).
#' @param top_frac Share of bins used as the reference for the enrichment.
#' @param mad_k Number of MADs above the median for the `tail` cut.
#' @param marks Marks to use; `NULL` for all.
#' @param seed Seed for the random halves of the top group.
#' @param n_cores Number of marks scored in parallel (forked processes).
#' @param BPPARAM A BiocParallel parameter object; overrides `n_cores`.
#' @param verbose Print the suggestion.
#' @return The object with the metadata columns `nCount_total`,
#'   `qc_depth_group`, `qc_suggested`, `qc_frac_<mark>` (share of the cell's
#'   counts) and `qc_enrich_<mark>`. The cuts (log10), tail cuts, enrichment
#'   table and the suggestion with its reasons are in `sepi_misc(object, "qc")`.
#' @seealso [sepi_select_cells()], [sepi_plot_qc()]
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim)
#' table(sim$qc_depth_group, sim$true_type)
#' @export
sepi_qc <- function(object, group_by = "sample", method = c("density", "gmm"),
                    min_mode_frac = 0.02, bw_adjust = 0.6, valley_ratio = 0.9, top_frac = 0.05,
                    mad_k = 3, marks = NULL, seed = 1, n_cores = 1, BPPARAM = NULL,
                    verbose = TRUE) {
  .check_seurat(object)
  method <- match.arg(method)
  if (method == "gmm" && !requireNamespace("mclust", quietly = TRUE)) {
    stop("method = \"gmm\" needs the 'mclust' package.", call. = FALSE)
  }
  .check_column(object, group_by)
  marks <- .resolve_marks(object, marks)
  md <- object[[]]
  cells <- colnames(object)
  grp <- as.character(md[cells, group_by])

  per_mark <- vapply(marks, function(m) .mark_totals(object, m)[cells], numeric(length(cells)))
  per_mark <- matrix(per_mark, nrow = length(cells), dimnames = list(cells, marks))
  total <- rowSums(per_mark)
  lx <- log10(pmax(total, 1))
  frac <- per_mark / pmax(total, 1)
  groups <- split(cells, factor(grp, levels = .group_levels(grp)))
  groups <- groups[lengths(groups) > 0L]

  # depth groups per sample
  cuts <- list()
  depth <- stats::setNames(rep(NA_character_, length(cells)), cells)
  for (g in names(groups)) {
    cg <- groups[[g]]
    x <- lx[cg]
    ct <- if (method == "density") {
      .cuts_density(x, min_mode_frac, bw_adjust, valley_ratio)
    } else {
      .cuts_gmm(x, min_mode_frac)
    }
    cuts[[g]] <- ct
    depth[cg] <- paste0("d", findInterval(x, ct) + 1L)
  }

  # reference cells: the highest-depth group of each sample
  top_cells <- lapply(names(groups), function(g) {
    cg <- groups[[g]]
    cg[depth[cg] == paste0("d", length(cuts[[g]]) + 1L)]
  })
  names(top_cells) <- names(groups)
  small <- names(top_cells)[lengths(top_cells) < 20L]
  if (length(small)) {
    pooled <- unlist(top_cells, use.names = FALSE)
    message("Fewer than 20 barcodes in the top depth group of ", paste(small, collapse = ", "),
            ": the reference bins come from the top groups of all samples together.")
    for (g in small) top_cells[[g]] <- pooled
  }

  .msg(verbose, "Scoring enrichment for ", length(marks), " marks")
  enrich <- .par_lapply(seq_along(marks), .enrichment_job, marks = marks, object = object,
                        groups = groups, top_cells = top_cells, top_frac = top_frac, seed = seed,
                        n_cores = n_cores, BPPARAM = BPPARAM)
  enrich <- matrix(unlist(lapply(enrich, function(e) e[cells])), nrow = length(cells),
                   dimnames = list(cells, marks))

  scores <- .score_table(enrich, depth, groups, cuts, marks)
  suggestion <- .suggest_groups(scores)
  one <- unique(suggestion$group[suggestion$reason == "only one depth group found"])
  if (length(one)) {
    warning("only one depth group found in ", paste(one, collapse = ", "),
            ": all of its barcodes are suggested. Check sepi_plot_depth().", call. = FALSE)
  }

  # tail cut per sample, from the suggested groups
  tail_cut <- vapply(names(groups), function(g) {
    keep_lv <- suggestion$depth_group[suggestion$group == g & suggestion$suggested]
    cg <- groups[[g]]
    .tail_cut(lx[cg][depth[cg] %in% keep_lv], mad_k)
  }, numeric(1))
  for (g in names(groups)) {
    cg <- groups[[g]]
    depth[cg][lx[cg] > tail_cut[[g]]] <- "tail"
  }
  sug_key <- paste(suggestion$group, suggestion$depth_group)[suggestion$suggested]
  suggested <- paste(grp, depth) %in% sug_key

  n_max <- max(vapply(cuts, length, integer(1))) + 1L
  meta <- data.frame(nCount_total = total,
                     qc_depth_group = factor(depth, levels = c(paste0("d", seq_len(n_max)), "tail")),
                     qc_suggested = suggested, row.names = cells)
  for (m in marks) {
    meta[[paste0("qc_frac_", m)]] <- frac[, m]
    meta[[paste0("qc_enrich_", m)]] <- enrich[, m]
  }
  object <- SeuratObject::AddMetaData(object, meta)
  object <- .update_misc(object, "qc", list(
    params = list(group_by = group_by, method = method, min_mode_frac = min_mode_frac,
                  bw_adjust = bw_adjust, valley_ratio = valley_ratio, top_frac = top_frac,
                  mad_k = mad_k, marks = marks, seed = seed),
    cuts = cuts, tail_cut = tail_cut, scores = scores, suggestion = suggestion,
    applied = NULL))

  if (verbose) .print_suggestion(scores, suggestion)
  object
}

.enrichment_job <- function(i, marks, object, groups, top_cells, top_frac, seed) {
  .enrichment_mark(.counts(object, marks[i]), groups, top_cells, top_frac, seed + 1000L * i)
}

# Share of each cell's counts in the top bins of the reference cells'
# pseudobulk, cross-fitted between two random halves of the reference.
.enrichment_mark <- function(counts, groups, top_cells, top_frac, seed) {
  all_cells <- colnames(counts)
  out <- stats::setNames(rep(NA_real_, length(all_cells)), all_cells)
  totals <- stats::setNames(as.numeric(Matrix::colSums(counts)), all_cells)
  k <- max(1L, ceiling(top_frac * nrow(counts)))
  for (gi in seq_along(groups)) {
    g <- names(groups)[gi]
    cells <- groups[[g]]
    top <- top_cells[[g]]
    if (length(top) < 2L) next
    half <- withr::with_seed(seed + gi, sample(rep_len(1:2, length(top))))
    a <- top[half == 1L]
    b <- top[half == 2L]
    bins_a <- order(-Matrix::rowSums(counts[, a, drop = FALSE]))[seq_len(k)]
    bins_b <- order(-Matrix::rowSums(counts[, b, drop = FALSE]))[seq_len(k)]
    in_a <- as.numeric(Matrix::colSums(counts[bins_a, cells, drop = FALSE]))
    in_b <- as.numeric(Matrix::colSums(counts[bins_b, cells, drop = FALSE]))
    score <- (in_a + in_b) / 2
    score[cells %in% a] <- in_b[cells %in% a]
    score[cells %in% b] <- in_a[cells %in% b]
    tot <- totals[cells]
    out[cells] <- ifelse(tot > 0, score / tot, NA_real_)
  }
  out
}

# Median enrichment per sample, depth group and mark, scaled between the lowest
# (0) and highest (1) group.
.score_table <- function(enrich, depth, groups, cuts, marks) {
  rows <- list()
  for (g in names(groups)) {
    cg <- groups[[g]]
    k <- length(cuts[[g]]) + 1L
    lv <- paste0("d", seq_len(k))
    n <- as.vector(table(factor(depth[cg], levels = lv)))
    for (m in marks) {
      med <- vapply(lv, function(l) {
        v <- enrich[cg[depth[cg] == l], m]
        if (length(v)) stats::median(v, na.rm = TRUE) else NA_real_
      }, numeric(1))
      lo <- med[1]
      hi <- med[k]
      scaled <- if (k > 1L && is.finite(lo) && is.finite(hi) && hi > lo) {
        (med - lo) / (hi - lo)
      } else {
        rep(NA_real_, k)
      }
      rows[[length(rows) + 1L]] <- data.frame(group = g, depth_group = lv, mark = m, n = n,
                                              median_enrichment = unname(med),
                                              scaled = unname(scaled),
                                              stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

.suggest_groups <- function(scores) {
  out <- lapply(unique(scores$group), function(g) {
    s <- scores[scores$group == g, ]
    lv <- unique(s$depth_group)
    k <- length(lv)
    do.call(rbind, lapply(lv, function(l) {
      v <- s$scaled[s$depth_group == l]
      n_valid <- sum(!is.na(v))
      n_pass <- sum(v >= 0.5, na.rm = TRUE)
      if (k == 1L) {
        ok <- TRUE
        why <- "only one depth group found"
      } else if (n_valid == 0L) {
        ok <- l == paste0("d", k)
        why <- "no usable enrichment: only the top group suggested"
      } else {
        ok <- n_pass > n_valid / 2
        why <- sprintf("scaled enrichment >= 0.5 in %d of %d marks", n_pass, n_valid)
      }
      data.frame(group = g, depth_group = l, n = s$n[s$depth_group == l][1],
                 suggested = ok, reason = why, stringsAsFactors = FALSE)
    }))
  })
  do.call(rbind, out)
}

.tail_cut <- function(x, mad_k) {
  x <- x[is.finite(x)]
  if (length(x) < 3L) return(Inf)
  stats::median(x) + mad_k * stats::mad(x)
}

.print_suggestion <- function(scores, suggestion) {
  wide <- stats::reshape(scores[, c("group", "depth_group", "mark", "scaled")],
                         idvar = c("group", "depth_group"), timevar = "mark",
                         direction = "wide")
  names(wide) <- sub("^scaled\\.", "", names(wide))
  num <- vapply(wide, is.numeric, logical(1))
  wide[num] <- lapply(wide[num], round, 2)
  tab <- merge(suggestion[, c("group", "depth_group", "n", "suggested")], wide,
               by = c("group", "depth_group"), sort = FALSE)
  message("Depth groups, barcodes, suggestion and scaled enrichment per mark:")
  print(tab, row.names = FALSE)
  message("Next: sepi_select_cells(object, keep = ...), e.g. keep = \"suggested\" ",
          "or keep = c(\"d2\", \"d3\").")
  invisible(tab)
}


## Cut finders ---------------------------------------------------------------

# Minima of a kernel density estimate between its peaks (x on log10 scale).
.cuts_density <- function(x, min_mode_frac = 0.02, bw_adjust = 0.6, valley_ratio = 0.9) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 30L || stats::sd(x) == 0) return(numeric(0))
  d <- stats::density(x, adjust = bw_adjust, n = 1024L)
  y <- d$y
  xs <- d$x
  peaks <- which(diff(sign(diff(y))) < 0) + 1L
  if (length(peaks) < 2L) return(numeric(0))
  valleys <- vapply(seq_len(length(peaks) - 1L), function(k) {
    rng <- peaks[k]:peaks[k + 1L]
    as.integer(rng[which.min(y[rng])])
  }, integer(1))
  repeat {
    if (!length(valleys)) break
    bounds <- c(1L, valleys, length(xs))
    heights <- vapply(seq_len(length(bounds) - 1L),
                      function(k) max(y[bounds[k]:bounds[k + 1L]]), numeric(1))
    mass <- tabulate(findInterval(x, xs[valleys]) + 1L, nbins = length(valleys) + 1L) / n
    ratio <- y[valleys] / pmin(heights[-length(heights)], heights[-1L])
    small <- mass < min_mode_frac
    bad <- ratio > valley_ratio | small[-length(small)] | small[-1L]
    if (!any(bad)) break
    cand <- which(bad)
    valleys <- valleys[-cand[which.max(ratio[cand])]]
  }
  sort(xs[valleys])
}

# Boundaries between the components of a Gaussian mixture (x on log10 scale).
.cuts_gmm <- function(x, min_mode_frac = 0.02, max_k = 5L) {
  x <- x[is.finite(x)]
  if (length(x) < 30L || stats::sd(x) == 0) return(numeric(0))
  grid <- seq(min(x), max(x), length.out = 2048L)
  # mclust's functions look up each other by name in the caller's frame (Mclust
  # calls mclustBIC, mclustModel calls summaryMclustBIC), which fails unless
  # mclust is attached: attach it for this call only (withr detaches it again
  # if it was not attached before).
  fit <- withr::with_package("mclust", {
    m <- mclust::Mclust(x, G = seq_len(max_k), modelNames = c("E", "V"), verbose = FALSE)
    if (is.null(m) || m$G < 2L) NULL else
      list(G = m$G, mean = as.numeric(m$parameters$mean),
           cl = stats::predict(m, newdata = grid)$classification)
  })
  if (is.null(fit)) return(numeric(0))
  cl <- fit$cl
  rk <- rank(fit$mean, ties.method = "first")[cl]
  cuts <- vapply(seq_len(fit$G - 1L), function(k) {
    i <- which(rk > k)[1]
    if (is.na(i)) NA_real_ else grid[i]
  }, numeric(1))
  .merge_small(x, sort(unique(cuts[!is.na(cuts)])), min_mode_frac)
}

# Removes cuts until every group holds at least min_frac of x; a small group is
# merged with its smaller neighbour.
.merge_small <- function(x, cuts, min_frac) {
  repeat {
    if (!length(cuts)) return(cuts)
    mass <- tabulate(findInterval(x, cuts) + 1L, nbins = length(cuts) + 1L) / length(x)
    if (all(mass >= min_frac)) return(cuts)
    s <- which.min(mass)
    drop <- if (s == 1L) {
      1L
    } else if (s == length(mass)) {
      length(cuts)
    } else if (mass[s - 1L] <= mass[s + 1L]) {
      s - 1L
    } else {
      s
    }
    cuts <- cuts[-drop]
  }
}
