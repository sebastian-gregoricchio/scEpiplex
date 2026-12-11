## Min-cells and marker plots -----------------------------------------------------

#' Min-cells curves
#'
#' The medians of [sepi_min_cells()] against the number of cells, per mark and
#' group. On the reproducibility plot, the dashed horizontal line is `r_min` and
#' the dashed vertical lines are the suggested minimum per group.
#'
#' @param object A Seurat object after [sepi_min_cells()].
#' @param metrics Any of `"reproducibility"`, `"recall"`, `"coverage"`.
#' @return A [sepi_plots][sepi_plots-class] object, one plot per metric.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sim[, sim$true_type == "cell"]
#' sim <- sepi_min_cells(sim, group_by = "sample", marks = c("H3K4me3", "H3K27me3"),
#'                       n_grid = c(5, 10, 20, 40), n_pairs = 5, verbose = FALSE)
#' sepi_plot_min_cells(sim)
#' @export
sepi_plot_min_cells <- function(object, metrics = c("reproducibility", "recall", "coverage")) {
  .check_seurat(object)
  mc <- .get_misc(object)$min_cells
  if (is.null(mc)) stop("run sepi_min_cells() first.", call. = FALSE)
  metrics <- match.arg(metrics, several.ok = TRUE)
  summ <- mc$summary
  summ$mark <- factor(summ$mark, levels = mc$params$marks)
  summ$bin_size <- factor(summ$bin_size)
  several_sizes <- nlevels(summ$bin_size) > 1L
  labels <- c(reproducibility = "reproducibility (Pearson r)",
              recall = "recall of the top bins", coverage = "share of bins covered")
  plots <- lapply(metrics, function(met) {
    d <- summ
    d$value <- d[[met]]
    aes_line <- if (several_sizes) {
      ggplot2::aes(x = .data$n, y = .data$value, colour = .data$group, linetype = .data$bin_size)
    } else {
      ggplot2::aes(x = .data$n, y = .data$value, colour = .data$group)
    }
    p <- ggplot2::ggplot(d, aes_line) +
      ggplot2::geom_line(linewidth = 0.5) +
      ggplot2::geom_point(size = 1.2) +
      ggplot2::facet_wrap(~mark) +
      ggplot2::scale_x_log10() +
      ggplot2::labs(title = labels[[met]], x = "cells per pseudobulk", y = labels[[met]],
                    colour = mc$params$group_by, linetype = "bin size") +
      theme_sepi()
    if (met == "reproducibility") {
      sug <- mc$per_mark[!is.na(mc$per_mark$min_cells), , drop = FALSE]
      sug <- sug[sug$bin_size == mc$params$native_bin_size, , drop = FALSE]
      sug$mark <- factor(sug$mark, levels = mc$params$marks)
      p <- p + ggplot2::geom_hline(yintercept = mc$params$r_min, linetype = "dashed",
                                   linewidth = 0.4)
      if (nrow(sug)) {
        p <- p + ggplot2::geom_vline(data = sug, ggplot2::aes(xintercept = .data$min_cells,
                                                              colour = .data$group),
                                     linetype = "dashed", linewidth = 0.4)
      }
    }
    p
  })
  names(plots) <- paste0("min_cells_", metrics)
  .new_plots(plots)
}


#' Dot plot of the top markers per cluster
#'
#' For the top `top_n` region x mark pairs of each cluster from
#' [sepi_find_markers()]: the share of cells with counts (dot size) and the
#' scaled mean TF-IDF signal (colour) in every cluster.
#'
#' @param object The Seurat object the markers were computed on.
#' @param markers The result of [sepi_find_markers()].
#' @param top_n Number of pairs per cluster.
#' @param direction `"gain"`, `"loss"` or `"both"`.
#' @return A [sepi_plots][sepi_plots-class] object with one plot.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
#' sim <- sim[, sim$qc_pass & sim$true_type == "cell"]
#' sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#' mk <- sepi_find_markers(sim, group_by = "true_state", marks = c("H3K27ac", "H3K4me3"),
#'                         verbose = FALSE)
#' sepi_plot_markers(sim, mk, top_n = 3)
#' @export
sepi_plot_markers <- function(object, markers, top_n = 5, direction = c("gain", "loss", "both")) {
  .check_seurat(object)
  direction <- match.arg(direction)
  mk <- markers$markers
  group_by <- attr(markers, "group_by")
  if (is.null(mk) || is.null(group_by)) stop("'markers' must come from sepi_find_markers().", call. = FALSE)
  if (direction != "both") mk <- mk[mk$direction == direction, , drop = FALSE]
  mk <- mk[order(mk$group, mk$p_adj), , drop = FALSE]
  sel <- do.call(rbind, lapply(split(mk, mk$group), utils::head, n = top_n))
  if (is.null(sel) || !nrow(sel)) stop("no markers to plot.", call. = FALSE)
  md <- object[[]]
  grp <- factor(as.character(md[[group_by]]), levels = .group_levels(md[[group_by]]))
  sel$feature <- paste0(sel$mark, " | ", sel$region)
  sel <- sel[!duplicated(sel$feature), , drop = FALSE]
  sel <- sel[order(match(sel$group, levels(grp)), sel$p_adj), , drop = FALSE]
  rows <- lapply(seq_len(nrow(sel)), function(i) {
    x <- as.numeric(.counts(object, sel$mark[i], "data")[sel$region[i], ])
    mean_g <- tapply(x, grp, mean)
    pct_g <- tapply(x > 0, grp, mean) * 100
    z <- if (stats::sd(mean_g, na.rm = TRUE) > 0) as.numeric(scale(mean_g)) else rep(0, length(mean_g))
    data.frame(feature = sel$feature[i], mark = sel$mark[i], group = names(mean_g),
               scaled_mean = z, pct = as.numeric(pct_g), stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, rows)
  df$feature <- factor(df$feature, levels = rev(sel$feature))
  df$group <- factor(df$group, levels = levels(grp))
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$group, y = .data$feature)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$pct, colour = .data$scaled_mean)) +
    ggplot2::scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B") +
    ggplot2::scale_size_area(max_size = 5) +
    ggplot2::labs(x = group_by, y = NULL, size = "% cells", colour = "scaled mean") +
    theme_sepi() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  .new_plots(list(markers = p))
}
