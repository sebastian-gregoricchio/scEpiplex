## Embedding plots ---------------------------------------------------------------

#' Correlation of LSI components with depth
#'
#' For each mark, the correlation of its first LSI components with log10 of
#' its own counts per cell. Dashed lines at +/- the threshold of [sepi_lsi()];
#' components beyond them (red) are left out of the dimensions used.
#'
#' @param object A Seurat object after [sepi_lsi()].
#' @return A [sepi_plots][sepi_plots-class] object with one plot.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
#' sim <- sim[, sim$qc_pass]
#' sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#' sepi_plot_depth_cor(sim)
#' @export
sepi_plot_depth_cor <- function(object) {
  .check_seurat(object)
  lsi <- .get_misc(object)$lsi
  if (is.null(lsi)) stop("run sepi_lsi() first.", call. = FALSE)
  dc <- lsi$depth_cor
  dc$mark <- factor(dc$mark, levels = lsi$marks)
  dc$status <- ifelse(dc$dropped, "dropped", "kept")
  thr <- lsi$depth_cor_max
  p <- ggplot2::ggplot(dc, ggplot2::aes(x = .data$component, y = .data$r)) +
    ggplot2::geom_hline(yintercept = c(-thr, thr), linetype = "dashed", linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$status), size = 2) +
    ggplot2::facet_wrap(~mark) +
    ggplot2::scale_colour_manual(values = c(kept = "grey30", dropped = "#B2182B")) +
    ggplot2::scale_x_continuous(breaks = seq_len(max(dc$component))) +
    ggplot2::coord_cartesian(ylim = c(-1, 1)) +
    ggplot2::labs(x = "LSI component", y = "correlation with log10 counts", colour = NULL) +
    theme_sepi()
  .new_plots(list(depth_cor = p))
}


#' UMAP plots
#'
#' One plot per reduction and metadata column, with short axis arrows instead
#' of numbered axes. Discrete columns use fixed colours (samples, depth groups);
#' numeric columns a viridis scale.
#'
#' @param object A Seurat object with UMAP reductions.
#' @param reduction One or more reductions: `"wnn.umap"` (see [sepi_wnn()]) or
#'   `"umap_<mark>"` (see [sepi_umap_marks()]).
#' @param group_by One or more metadata columns for the colours.
#' @param pt_size Point size.
#' @param label Write the group names at their centres (discrete columns).
#' @param shuffle Draw the cells in random order, so no group hides another.
#' @param seed Seed of the shuffle.
#' @return A [sepi_plots][sepi_plots-class] object named `<reduction>__<column>`.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
#' sim <- sim[, sim$qc_pass]
#' sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#' sim <- sepi_wnn(sim, verbose = FALSE)
#' sepi_plot_umap(sim, group_by = c("sample", "true_state", "wnn_res.0.5"))
#' @export
sepi_plot_umap <- function(object, reduction = "wnn.umap", group_by = "sample", pt_size = 0.5,
                           label = FALSE, shuffle = TRUE, seed = 1) {
  .check_seurat(object)
  miss <- setdiff(reduction, SeuratObject::Reductions(object))
  if (length(miss)) stop("no reduction ", paste(miss, collapse = ", "), call. = FALSE)
  for (g in group_by) .check_column(object, g)
  md <- object[[]]
  plots <- list()
  for (red in reduction) {
    emb <- SeuratObject::Embeddings(object, reduction = red)[, 1:2, drop = FALSE]
    title_red <- if (startsWith(red, "umap_")) sub("^umap_", "", red) else
      if (red == "wnn.umap") "all marks (WNN)" else red
    for (g in group_by) {
      df <- data.frame(x = emb[, 1], y = emb[, 2], value = md[rownames(emb), g])
      if (shuffle) df <- df[withr::with_seed(seed, sample.int(nrow(df))), , drop = FALSE]
      p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$value)) +
        ggplot2::geom_point(size = pt_size, stroke = 0) +
        ggplot2::labs(title = title_red, colour = g) +
        theme_sepi() +
        .umap_layers(df$x, df$y) +
        .colour_scale(g, df$value)
      if (label && !is.numeric(df$value)) {
        cen <- stats::aggregate(cbind(x, y) ~ value, data = df, FUN = stats::median)
        p <- p + ggplot2::geom_text(data = cen, ggplot2::aes(x = .data$x, y = .data$y,
                                                             label = .data$value),
                                    colour = "black", size = 3.5, fontface = "bold",
                                    inherit.aes = FALSE)
      }
      plots[[paste0(red, "__", g)]] <- p
    }
  }
  .new_plots(plots)
}


#' Weight of each mark per cluster
#'
#' The per-cell weights of [sepi_wnn()]: how much each mark contributes to a
#' cell's neighbours, per cluster.
#'
#' @param object A Seurat object after [sepi_wnn()].
#' @param group_by Metadata column with the clusters; `NULL` takes the first
#'   cluster column of [sepi_wnn()].
#' @return A [sepi_plots][sepi_plots-class] object with one plot.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' sim <- sepi_select_cells(sim, keep = "suggested", verbose = FALSE)
#' sim <- sim[, sim$qc_pass]
#' sim <- sepi_lsi(sim, n = 20, max_dims = 15, verbose = FALSE)
#' sim <- sepi_wnn(sim, verbose = FALSE)
#' sepi_plot_mark_weights(sim)
#' @export
sepi_plot_mark_weights <- function(object, group_by = NULL) {
  .check_seurat(object)
  group_by <- group_by %||% .get_misc(object)$wnn$cluster_cols[1]
  .check_column(object, group_by)
  md <- object[[]]
  w_cols <- grep("\\.weight$", colnames(md), value = TRUE)
  if (!length(w_cols)) stop("no mark weights: run sepi_wnn() first.", call. = FALSE)
  marks <- sub("\\.weight$", "", w_cols)
  long <- do.call(rbind, lapply(seq_along(w_cols), function(i) {
    data.frame(group = as.character(md[[group_by]]), mark = marks[i], weight = md[[w_cols[i]]],
               stringsAsFactors = FALSE)
  }))
  long$group <- factor(long$group, levels = .group_levels(md[[group_by]]))
  long$mark <- factor(long$mark, levels = marks)
  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$group, y = .data$weight, fill = .data$mark)) +
    ggplot2::geom_boxplot(outlier.size = 0.1, linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = .mark_colours(marks)) +
    ggplot2::labs(x = group_by, y = "mark weight", fill = "mark") +
    theme_sepi()
  .new_plots(list(mark_weights = p))
}
