#' Collections of plots
#'
#' Every `sepi_plot_*()` function returns a `sepi_plots` object: a named list of
#' ggplot objects, drawn as one patchwork when printed, with each plot still
#' reachable for changes.
#'
#' - `p` (printing) draws all plots together;
#' - `p[["name"]]`, `p$name` or `p[[1]]` give one ggplot; `$` completes the names;
#' - `p[c(1, 3)]` gives a smaller `sepi_plots`;
#' - `p & theme(...)` or `p & scale_colour_manual(...)` adds a ggplot component to
#'   every plot;
#' - [as_patchwork()] gives the patchwork, e.g. for `ggplot2::ggsave()`;
#' - `names(p)`, `length(p)`.
#'
#' @slot .Data The plots.
#' @slot names Their names.
#' @slot ncol Number of columns of the combined layout (`NULL`: automatic).
#' @slot guides How legends are combined by patchwork: `"collect"` or `"keep"`.
#' @param x,object,e1 A `sepi_plots` object.
#' @param i Index or name of the plot(s).
#' @param j,drop,... Unused.
#' @param name Name of one plot.
#' @param e2 A ggplot component (theme, scale, labs, ...).
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' p <- sepi_plot_depth(sim)
#' names(p)
#' p[[1]]
#' p & ggplot2::theme(legend.position = "bottom")
#' @name sepi_plots-class
#' @aliases sepi_plots
#' @exportClass sepi_plots
setClass("sepi_plots", contains = "namedList", slots = c(ncol = "ANY", guides = "character"))

.new_plots <- function(plots, ncol = NULL, guides = "collect") {
  plots <- Filter(Negate(is.null), plots)
  nm <- names(plots)
  if (is.null(nm)) nm <- rep("", length(plots))
  empty <- !nzchar(nm)
  nm[empty] <- paste0("plot", which(empty))
  methods::new("sepi_plots", .Data = unname(plots), names = nm, ncol = ncol, guides = guides)
}

.plots_list <- function(x) {
  l <- x@.Data
  names(l) <- x@names
  l
}

#' @rdname sepi_plots-class
#' @export
setMethod("show", "sepi_plots", function(object) {
  if (!length(object@.Data)) {
    cat("<sepi_plots: no plots>\n")
  } else {
    print(as_patchwork(object))
  }
  invisible(NULL)
})

#' @rdname sepi_plots-class
#' @export
setMethod("[[", "sepi_plots", function(x, i, j, ...) .plots_list(x)[[i]])

#' @rdname sepi_plots-class
#' @export
setMethod("$", "sepi_plots", function(x, name) .plots_list(x)[[name]])

#' @rdname sepi_plots-class
#' @export
setMethod("[", "sepi_plots", function(x, i, j, ..., drop = TRUE) {
  .new_plots(.plots_list(x)[i], ncol = x@ncol, guides = x@guides)
})

#' @rdname sepi_plots-class
#' @export
setMethod("length", "sepi_plots", function(x) length(x@.Data))

#' @rdname sepi_plots-class
#' @export
setMethod("names", "sepi_plots", function(x) x@names)

#' @rdname sepi_plots-class
#' @export
setMethod("&", signature(e1 = "sepi_plots", e2 = "ANY"), function(e1, e2) {
  .new_plots(lapply(.plots_list(e1), function(p) p + e2), ncol = e1@ncol, guides = e1@guides)
})


#' Combine a sepi_plots object into one patchwork
#'
#' @param x A `sepi_plots` object.
#' @param ncol Number of columns; `NULL` keeps the object's layout.
#' @param guides `"collect"` or `"keep"`; `NULL` keeps the object's setting.
#' @return A patchwork object, e.g. for `ggplot2::ggsave()`.
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600, verbose = FALSE)
#' sim <- sepi_qc(sim, verbose = FALSE)
#' pw <- as_patchwork(sepi_plot_depth(sim), ncol = 1)
#' ggplot2::ggsave(file.path(tempdir(), "depth.pdf"), pw, width = 6, height = 8)
#' @export
as_patchwork <- function(x, ncol = NULL, guides = NULL) {
  if (!methods::is(x, "sepi_plots")) stop("'x' must be a sepi_plots object.", call. = FALSE)
  patchwork::wrap_plots(.plots_list(x), ncol = ncol %||% x@ncol, guides = guides %||% x@guides)
}
