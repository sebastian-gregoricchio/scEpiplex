## Quality-control plots -------------------------------------------------------

.qc_frame <- function(object) {
  qc <- .get_misc(object)$qc
  md <- object[[]]
  group_by <- qc$params$group_by %||% "sample"
  if (!group_by %in% colnames(md)) group_by <- "sample"
  total <- if ("nCount_total" %in% colnames(md)) md$nCount_total else
    .total_counts(object)[rownames(md)]
  depth <- if ("qc_depth_group" %in% colnames(md)) md$qc_depth_group else factor("all")
  depth <- droplevels(factor(depth))
  list(qc = qc, md = md, group_by = group_by,
       df = data.frame(cell = rownames(md), group = as.character(md[[group_by]]), total = total,
                       depth = depth, stringsAsFactors = FALSE))
}

# Suggested (dashed) and applied (solid) cut lines on the log10 count axis.
.cut_lines <- function(qc, g) {
  out <- list()
  if (is.null(qc)) return(out)
  sug <- c(qc$cuts[[g]], qc$tail_cut[[g]])
  sug <- sug[is.finite(sug)]
  if (length(sug)) {
    out[[1]] <- ggplot2::geom_vline(xintercept = 10^sug, linetype = "dashed", linewidth = 0.4)
  }
  ap <- qc$applied$table
  if (!is.null(ap) && g %in% ap$group) {
    v <- unlist(ap[ap$group == g, c("lower", "upper")])
    v <- v[is.finite(v)]
    if (length(v)) {
      out[[length(out) + 1L]] <- ggplot2::geom_vline(xintercept = 10^v, linetype = "solid",
                                                     linewidth = 0.5)
    }
  }
  out
}


#' Counts per barcode, with depth groups and cuts
#'
#' One histogram per sample of the counts summed over marks (log scale),
#' coloured by depth group. Suggested cuts from [sepi_qc()] are dashed lines,
#' cuts applied by [sepi_select_cells()] solid lines.
#'
#' With `method = "density"` in [sepi_qc()], the density curve the depth groups
#' were cut from is drawn over the histogram (scaled to its counts), with its
#' peaks as red dots and the valleys between neighbouring peaks as blue dots:
#' filled when the valley became a cut, empty when it was dropped (too shallow
#' for `valley_ratio`, or leaving a group below `min_mode_frac`). The ratio and
#' reason of each valley are in `sepi_misc(object, "qc")$valleys`. A dropped
#' valley between two clear peaks is a candidate for a manual cut in
#' [sepi_select_cells()]; `label_valleys = TRUE` writes its counts below it.
#' Peaks and dropped valleys lower than `min_height` times the highest peak
#' (made by a few outlier barcodes) are not drawn; kept valleys always are.
#'
#' @param object A Seurat object (after [sepi_qc()] for groups and cuts).
#' @param bins Number of histogram bins.
#' @param density Draw the density curve with its peaks and valleys, when
#'   [sepi_qc()] stored them (`method = "density"`).
#' @param label_valleys Write the counts of each valley below its dot.
#' @param min_height Peaks and dropped valleys lower than this fraction of the
#'   highest peak are not drawn.
#' @return A [sepi_plots][sepi_plots-class] object, one plot per sample.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sepi_plot_depth(sim, label_valleys = TRUE)
#' @export
sepi_plot_depth <- function(object, bins = 80, density = TRUE, label_valleys = FALSE,
                            min_height = 0.02) {
  .check_seurat(object)
  f <- .qc_frame(object)
  df <- f$df
  cols <- .depth_colours(levels(df$depth))
  modes <- if (isTRUE(density)) f$qc$density else NULL
  plots <- lapply(.group_levels(df$group), function(g) {
    d <- df[df$group == g, , drop = FALSE]
    ggplot2::ggplot(d, ggplot2::aes(x = .data$total, fill = .data$depth)) +
      ggplot2::geom_histogram(bins = bins, colour = NA) +
      .cut_lines(f$qc, g) +
      .density_layers(modes[[g]], d$total, bins, label_valleys, min_height) +
      ggplot2::scale_x_log10() +
      ggplot2::scale_fill_manual(values = cols, drop = FALSE) +
      ggplot2::labs(title = g, x = "counts per barcode (all marks)", y = "barcodes",
                    fill = "depth group") +
      theme_sepi()
  })
  names(plots) <- paste0("depth_", .safe_name(.group_levels(df$group)))
  .new_plots(plots)
}

# The density of sepi_qc() over the histogram of one sample: curve, peaks (red)
# and valleys (blue; filled = cut, empty = dropped). The density integrates to 1
# on the log10 scale, so it is multiplied by the number of barcodes it was
# computed from x the bin width ggplot2 uses for `bins` bins (range / (bins - 1))
# to match the histogram's counts. It is drawn over the range of those barcodes,
# so on an object subset after QC it also shows the barcodes removed.
.density_layers <- function(mode, total, bins, label_valleys = FALSE, min_height = 0.02) {
  if (is.null(mode) || is.null(mode$density)) return(list())
  lx <- log10(total[is.finite(total) & total > 0])
  if (length(lx) < 2L || diff(range(lx)) == 0) return(list())
  n <- mode$n %||% length(lx)
  rng <- mode$x_range %||% range(lx)
  k <- n * diff(range(lx)) / (bins - 1L)
  in_range <- function(p) {
    if (is.null(p) || !nrow(p)) return(NULL)
    names(p)[names(p) == "log10_counts"] <- "x"
    names(p)[names(p) == "density"] <- "y"
    p <- p[p$x >= rng[1] & p$x <= rng[2], , drop = FALSE]
    if (!nrow(p)) return(NULL)
    p$counts <- 10^p$x
    p$y <- p$y * k
    p
  }
  dens <- in_range(mode$density)
  if (is.null(dens)) return(list())
  peaks <- in_range(mode$peaks)
  valleys <- in_range(mode$valleys)
  # hide the tiny peaks of a few outlier barcodes, and the dropped valleys next to them
  top <- if (!is.null(peaks)) max(peaks$y) else max(dens$y)
  if (!is.null(peaks)) {
    peaks <- peaks[peaks$y >= min_height * top, , drop = FALSE]
    if (!nrow(peaks)) peaks <- NULL
  }
  if (!is.null(valleys)) {
    valleys <- valleys[valleys$kept | valleys$y >= min_height * top, , drop = FALSE]
    if (!nrow(valleys)) valleys <- NULL
  }
  aes_xy <- ggplot2::aes(x = .data$counts, y = .data$y)
  out <- list(ggplot2::geom_line(data = dens, mapping = aes_xy, inherit.aes = FALSE,
                                 colour = "grey15", linewidth = 0.4))
  if (!is.null(peaks)) {
    out <- c(out, list(ggplot2::geom_point(data = peaks, mapping = aes_xy, inherit.aes = FALSE,
                                           colour = "#B2182B", size = 2)))
  }
  if (!is.null(valleys)) {
    for (kept in c(TRUE, FALSE)) {
      v <- valleys[valleys$kept == kept, , drop = FALSE]
      if (!nrow(v)) next
      out <- c(out, list(ggplot2::geom_point(data = v, mapping = aes_xy, inherit.aes = FALSE,
                                             shape = 21, colour = "#2166AC", stroke = 0.9,
                                             fill = if (kept) "#2166AC" else "white", size = 2.2)))
    }
    if (isTRUE(label_valleys)) {
      valleys$label <- formatC(round(valleys$counts), format = "d", big.mark = ",")
      out <- c(out, list(ggplot2::geom_label(data = valleys,
                                             mapping = ggplot2::aes(x = .data$counts, y = .data$y,
                                                                    label = .data$label),
                                             inherit.aes = FALSE, vjust = 1.4, size = 2.8,
                                             colour = "#2166AC", fill = "white",
                                             label.padding = ggplot2::unit(0.12, "lines"))))
    }
  }
  out
}


#' Counts of two marks per barcode
#'
#' Scatter plot of two marks' counts per barcode (log scales). Barcodes low in
#' every mark lie on the diagonal; a cloud off the diagonal points to cells with
#' a different mark composition.
#'
#' @param object A Seurat object.
#' @param x,y Marks on the x and y axes; `NULL` takes the first and last mark.
#' @param colour_by Metadata column for the colours.
#' @param pt_size Point size.
#' @return A [sepi_plots][sepi_plots-class] object with one plot.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sepi_plot_mark_scatter(sim, x = "H3K27ac", y = "H3K9me3")
#' @export
sepi_plot_mark_scatter <- function(object, x = NULL, y = NULL, colour_by = "sample", pt_size = 0.4) {
  .check_seurat(object)
  marks <- sepi_marks(object)
  x <- x %||% marks[1]
  y <- y %||% marks[length(marks)]
  .resolve_marks(object, c(x, y))
  .check_column(object, colour_by, "colour_by")
  md <- object[[]]
  df <- data.frame(x = .mark_totals(object, x)[rownames(md)] + 1,
                   y = .mark_totals(object, y)[rownames(md)] + 1,
                   colour = md[[colour_by]])
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$colour)) +
    ggplot2::geom_point(size = pt_size, alpha = 0.4, stroke = 0) +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::labs(x = paste0(x, " counts + 1"), y = paste0(y, " counts + 1"), colour = colour_by) +
    theme_sepi() + ggplot2::theme(aspect.ratio = 1)
  p <- p + .colour_scale(colour_by, df$colour)
  .new_plots(list(scatter = p))
}

.colour_scale <- function(column, values) {
  if (is.numeric(values)) return(ggplot2::scale_colour_viridis_c())
  list(ggplot2::scale_colour_manual(values = .discrete_colours(column, values), na.value = "grey80"),
       ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))))
}


#' Signal enrichment per depth group
#'
#' For each mark, the share of each barcode's counts in the reference bins
#' (see [sepi_qc()]), per depth group and sample. Groups of real cells sit close
#' to the top group; background sits low.
#'
#' @param object A Seurat object after [sepi_qc()].
#' @return A [sepi_plots][sepi_plots-class] object, one plot per mark.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sepi_plot_enrichment(sim)
#' @export
sepi_plot_enrichment <- function(object) {
  .check_seurat(object)
  f <- .qc_frame(object)
  if (is.null(f$qc)) stop("run sepi_qc() first.", call. = FALSE)
  cols <- .depth_colours(levels(f$df$depth))
  plots <- lapply(f$qc$params$marks, function(m) {
    d <- f$df
    d$score <- f$md[[paste0("qc_enrich_", m)]]
    d <- d[!is.na(d$score), , drop = FALSE]
    ggplot2::ggplot(d, ggplot2::aes(x = .data$depth, y = .data$score, fill = .data$depth)) +
      ggplot2::geom_violin(scale = "width", colour = NA, alpha = 0.8) +
      ggplot2::geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
      ggplot2::facet_wrap(~group) +
      ggplot2::scale_fill_manual(values = cols, guide = "none") +
      ggplot2::labs(title = m, x = "depth group", y = "share of counts in reference bins") +
      theme_sepi()
  })
  names(plots) <- paste0("enrichment_", .safe_name(f$qc$params$marks))
  .new_plots(plots)
}


#' Mark composition per depth group
#'
#' Share of each barcode's counts in each mark, per depth group and sample.
#' Groups that are smaller copies of the top group (same composition) behave
#' like whole nuclei with less DNA; differences between samples that hold in
#' every group are properties of the samples.
#'
#' @param object A Seurat object after [sepi_qc()].
#' @return A [sepi_plots][sepi_plots-class] object with one plot.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sepi_plot_composition(sim)
#' @export
sepi_plot_composition <- function(object) {
  .check_seurat(object)
  f <- .qc_frame(object)
  if (is.null(f$qc)) stop("run sepi_qc() first.", call. = FALSE)
  marks <- f$qc$params$marks
  long <- do.call(rbind, lapply(marks, function(m) {
    data.frame(f$df, mark = m, fraction = f$md[[paste0("qc_frac_", m)]], stringsAsFactors = FALSE)
  }))
  long$mark <- factor(long$mark, levels = marks)
  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$mark, y = .data$fraction, fill = .data$depth)) +
    ggplot2::geom_boxplot(outlier.size = 0.1, linewidth = 0.3) +
    ggplot2::facet_wrap(~group, ncol = 1) +
    ggplot2::scale_fill_manual(values = .depth_colours(levels(long$depth))) +
    ggplot2::labs(x = NULL, y = "share of the barcode's counts", fill = "depth group") +
    theme_sepi() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  .new_plots(list(composition = p))
}


#' Per-cell statistics from the pipeline
#'
#' Blacklisted fraction per mark, duplication rate and homotone fraction (see
#' [sepi_load_epidex()]), per depth group and sample. Diagnostics only: they are
#' not part of the suggestion of [sepi_qc()].
#'
#' @param object A Seurat object loaded with `stats = TRUE`.
#' @return A [sepi_plots][sepi_plots-class] object with the plots for the
#'   statistics present.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sepi_plot_cell_stats(sim)
#' @export
sepi_plot_cell_stats <- function(object) {
  .check_seurat(object)
  f <- .qc_frame(object)
  md <- f$md
  cols <- .depth_colours(levels(f$df$depth))
  plots <- list()
  bl_cols <- grep("^frac_blacklisted_", colnames(md), value = TRUE)
  if (length(bl_cols)) {
    long <- do.call(rbind, lapply(bl_cols, function(cc) {
      data.frame(f$df, mark = sub("^frac_blacklisted_", "", cc), value = md[[cc]],
                 stringsAsFactors = FALSE)
    }))
    long <- long[!is.na(long$value), , drop = FALSE]
    plots$blacklisted <- ggplot2::ggplot(long, ggplot2::aes(x = .data$mark, y = .data$value,
                                                            fill = .data$depth)) +
      ggplot2::geom_boxplot(outlier.size = 0.1, linewidth = 0.3) +
      ggplot2::facet_wrap(~group, ncol = 1) +
      ggplot2::scale_fill_manual(values = cols) +
      ggplot2::labs(x = NULL, y = "share of reads in blacklisted regions", fill = "depth group") +
      theme_sepi() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  }
  for (st in intersect(c("dup_rate", "homotone_frac"), colnames(md))) {
    d <- f$df
    d$value <- md[[st]]
    d <- d[!is.na(d$value), , drop = FALSE]
    lab <- c(dup_rate = "duplication rate", homotone_frac = "homotone fraction")[[st]]
    plots[[st]] <- ggplot2::ggplot(d, ggplot2::aes(x = .data$depth, y = .data$value,
                                                   fill = .data$depth)) +
      ggplot2::geom_violin(scale = "width", colour = NA, alpha = 0.8) +
      ggplot2::geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
      ggplot2::facet_wrap(~group) +
      ggplot2::scale_fill_manual(values = cols, guide = "none") +
      ggplot2::labs(title = lab, x = "depth group", y = lab) +
      theme_sepi()
  }
  if (!length(plots)) message("No per-cell statistics in the object (see sepi_load_epidex(stats = TRUE)).")
  .new_plots(plots)
}


#' Depth groups per well
#'
#' Share of each depth group in each well, per sample. Particular wells holding
#' most of a low-depth group point to a technical cause.
#'
#' @param object A Seurat object with a `well` column (from
#'   `sepi_load_epidex(stats = TRUE)`) after [sepi_qc()].
#' @return A [sepi_plots][sepi_plots-class] object with one plot.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sepi_plot_wells(sim)
#' @export
sepi_plot_wells <- function(object) {
  .check_seurat(object)
  f <- .qc_frame(object)
  if (!"well" %in% colnames(f$md)) stop("no 'well' column in the object.", call. = FALSE)
  d <- f$df
  d$well <- f$md$well
  d <- d[!is.na(d$well), , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$well, fill = .data$depth)) +
    ggplot2::geom_bar(position = "fill", width = 0.85) +
    ggplot2::facet_wrap(~group, scales = "free_x") +
    ggplot2::scale_fill_manual(values = .depth_colours(levels(d$depth))) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = "well", y = "share of barcodes", fill = "depth group") +
    theme_sepi() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1))
  .new_plots(list(wells = p))
}


#' All quality-control plots
#'
#' Depth histograms, mark composition, enrichment per mark, per-cell statistics
#' and depth groups per well, as far as they are available.
#'
#' @param object A Seurat object after [sepi_qc()].
#' @param ncol Number of columns of the combined layout.
#' @return A [sepi_plots][sepi_plots-class] object.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' p <- sepi_plot_qc(sim)
#' names(p)
#' @export
sepi_plot_qc <- function(object, ncol = 2) {
  .check_seurat(object)
  parts <- list(.plots_list(sepi_plot_depth(object)))
  if (!is.null(.get_misc(object)$qc)) {
    parts <- c(parts, list(.plots_list(sepi_plot_composition(object)),
                           .plots_list(sepi_plot_enrichment(object))))
  }
  stats_present <- any(grepl("^frac_blacklisted_|^dup_rate$|^homotone_frac$", colnames(object[[]])))
  if (stats_present) parts <- c(parts, list(.plots_list(sepi_plot_cell_stats(object))))
  if ("well" %in% colnames(object[[]])) parts <- c(parts, list(.plots_list(sepi_plot_wells(object))))
  .new_plots(do.call(c, parts), ncol = ncol)
}


#' Depth groups per cluster
#'
#' Stacked shares of the depth groups in each cluster, with a dashed line at
#' `max_frac`: a cluster made mostly of lower-depth cells points to depth left
#' in the embedding (see [sepi_check_mixing()]).
#'
#' @param object A Seurat object after [sepi_qc()] and clustering.
#' @param cluster_col Metadata column with the clusters.
#' @param depth_col Metadata column with the depth groups.
#' @param max_frac Position of the dashed line.
#' @return A [sepi_plots][sepi_plots-class] object with one plot.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sepi_plot_mixing(sim, cluster_col = "true_type")
#' @export
sepi_plot_mixing <- function(object, cluster_col, depth_col = "qc_depth_group", max_frac = 0.8) {
  .check_seurat(object)
  .check_column(object, cluster_col, "cluster_col")
  .check_column(object, depth_col, "depth_col")
  md <- object[[]]
  d <- data.frame(cluster = factor(as.character(md[[cluster_col]]),
                                   levels = .group_levels(md[[cluster_col]])),
                  depth = droplevels(factor(md[[depth_col]])))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$cluster, fill = .data$depth)) +
    ggplot2::geom_bar(position = "fill", width = 0.85) +
    ggplot2::geom_hline(yintercept = max_frac, linetype = "dashed", linewidth = 0.4) +
    ggplot2::scale_fill_manual(values = .depth_colours(levels(d$depth))) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = cluster_col, y = "share of cells", fill = "depth group") +
    theme_sepi()
  .new_plots(list(mixing = p))
}
