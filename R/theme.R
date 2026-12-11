#' The scEpiplex ggplot2 theme
#'
#' A classic theme with black axes and text, bold centred titles and plain
#' facet labels, close to `ggpubr::theme_pubr()`. Every `sepi_plot_*()`
#' function uses it; change it on a whole `sepi_plots` object with
#' `p & theme(...)`.
#'
#' Colours: each mark keeps one colour in every plot, and samples get a fixed
#' palette. Set your own with
#' `options(scEpiplex.mark_colours = c(H3K27ac = "#E69F00", ...))` and
#' `options(scEpiplex.sample_colours = c(LNCaP = "...", ...))`.
#'
#' @param base_size Base font size.
#' @param base_family Base font family.
#' @return A ggplot2 theme.
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_sepi()
#' @export
theme_sepi <- function(base_size = 11, base_family = "") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      axis.text = ggplot2::element_text(colour = "black"),
      axis.ticks = ggplot2::element_line(colour = "black"),
      axis.line = ggplot2::element_line(colour = "black"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      legend.key = ggplot2::element_blank()
    )
}

# Short L-shaped axis arrows in the bottom-left corner instead of numbered axes.
.umap_layers <- function(x, y, xlab = "UMAP 1", ylab = "UMAP 2", frac = 0.15) {
  xr <- range(x, na.rm = TRUE)
  yr <- range(y, na.rm = TRUE)
  dx <- diff(xr)
  dy <- diff(yr)
  x0 <- xr[1] - 0.04 * dx
  y0 <- yr[1] - 0.04 * dy
  arr <- ggplot2::arrow(length = ggplot2::unit(0.12, "cm"), type = "closed")
  list(
    ggplot2::annotate("segment", x = x0, xend = x0 + frac * dx, y = y0, yend = y0,
                      arrow = arr, linewidth = 0.4),
    ggplot2::annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + frac * dy,
                      arrow = arr, linewidth = 0.4),
    ggplot2::annotate("text", x = x0, y = y0 - 0.02 * dy, label = xlab, hjust = 0, vjust = 1,
                      size = 3),
    ggplot2::annotate("text", x = x0 - 0.02 * dx, y = y0, label = ylab, hjust = 0, vjust = 0,
                      angle = 90, size = 3),
    ggplot2::coord_cartesian(clip = "off"),
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
                   aspect.ratio = 1)
  )
}

.mark_colours <- function(marks) {
  defaults <- c(H3K4me3 = "#C0392B", H3K27ac = "#E67E22", H3K4me1 = "#D4AC0D",
                H3K36me3 = "#27AE60", H3K27me3 = "#2E86C1", H3K9me3 = "#8E44AD",
                H3K4me2 = "#E74C3C", H3K9ac = "#F5B041", H3K79me2 = "#16A085",
                H4K20me1 = "#7F8C8D")
  user <- getOption("scEpiplex.mark_colours")
  if (!is.null(user)) defaults[names(user)] <- user
  miss <- setdiff(marks, names(defaults))
  if (length(miss)) {
    defaults[miss] <- grDevices::hcl.colors(length(miss) + 1L, "Dark 3")[seq_along(miss)]
  }
  defaults[marks]
}

.sample_colours <- function(samples) {
  samples <- as.character(samples)
  user <- getOption("scEpiplex.sample_colours")
  pal <- if (length(samples) <= 8L) {
    grDevices::palette.colors(9L, "Okabe-Ito")[-1][seq_along(samples)]
  } else {
    grDevices::hcl.colors(length(samples), "Dynamic")
  }
  cols <- stats::setNames(unname(pal), samples)
  if (!is.null(user)) {
    hit <- intersect(names(user), samples)
    cols[hit] <- user[hit]
  }
  cols
}

.depth_colours <- function(levels) {
  d <- grep("^d[0-9]+$", levels, value = TRUE)
  pal <- if (length(d) <= 1L) "#08306B" else
    grDevices::colorRampPalette(c("#BDBDBD", "#08306B"))(length(d))
  cols <- c(stats::setNames(pal, d), tail = "#B2182B", all = "grey50")
  cols[levels]
}

# Colours for the values of a discrete metadata column.
.discrete_colours <- function(column, values) {
  lv <- .group_levels(values)
  if (identical(column, "sample")) return(.sample_colours(lv))
  if (identical(column, "qc_depth_group")) return(.depth_colours(lv))
  pal <- if (length(lv) <= 8L) {
    grDevices::palette.colors(9L, "Okabe-Ito")[-1][seq_along(lv)]
  } else {
    grDevices::hcl.colors(length(lv), "Dynamic")
  }
  stats::setNames(unname(pal), lv)
}
