is_gg <- function(p) inherits(p, "ggplot") || inherits(p, "ggplot2::ggplot")

test_that("sepi_plots objects behave like lists of ggplots", {
  obj <- sepi_qc(sim, verbose = FALSE)
  p <- sepi_plot_depth(obj)
  expect_s4_class(p, "sepi_plots")
  expect_length(p, 2L)
  expect_equal(names(p), c("depth_S1", "depth_S2"))
  expect_true(is_gg(p[[1]]))
  expect_true(is_gg(p$depth_S2))
  expect_s4_class(p[2], "sepi_plots")
  expect_length(p[2], 1L)
  q <- p & ggplot2::theme(legend.position = "none")
  expect_s4_class(q, "sepi_plots")
  expect_true(is_gg(q[[1]]))
  expect_true(inherits(as_patchwork(p), "patchwork"))
  expect_equal(scEpiplex:::.sepi_dollar_names(p, "S2"), "depth_S2")
  f <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(f, as_patchwork(p), width = 6, height = 6)
  expect_true(file.exists(f))
})

test_that("every QC plot builds", {
  obj <- sepi_qc(sim, verbose = FALSE)
  obj <- sepi_select_cells(obj, keep = "suggested", verbose = FALSE)
  for (p in list(sepi_plot_depth(obj), sepi_plot_mark_scatter(obj), sepi_plot_enrichment(obj),
                 sepi_plot_composition(obj), sepi_plot_cell_stats(obj), sepi_plot_wells(obj),
                 sepi_plot_qc(obj), sepi_plot_mixing(obj, cluster_col = "true_type"))) {
    expect_s4_class(p, "sepi_plots")
    for (i in seq_along(p)) expect_no_error(ggplot2::ggplot_build(p[[i]]))
  }
  embedded <- sim_embedded()
  expect_no_error(ggplot2::ggplot_build(sepi_plot_depth_cor(embedded)[[1]]))
})

test_that("the depth plot draws the density with its peaks and valleys", {
  obj <- sepi_qc(sim, verbose = FALSE)
  geoms <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))
  p <- sepi_plot_depth(obj, label_valleys = TRUE)[[1]]
  expect_true(all(c("GeomLine", "GeomPoint") %in% geoms(p)))
  if (nrow(sepi_misc(obj, "qc")$valleys)) expect_true("GeomLabel" %in% geoms(p))
  expect_no_error(ggplot2::ggplot_build(p))
  p0 <- sepi_plot_depth(obj, density = FALSE)[[1]]
  expect_false(any(c("GeomLine", "GeomPoint") %in% geoms(p0)))
  # min_height = 1 keeps only the highest peak
  p1 <- sepi_plot_depth(obj, min_height = 1)[[1]]
  red <- which(vapply(p1$layers, function(l) identical(l$aes_params$colour, "#B2182B"), logical(1)))
  expect_length(red, 1L)
  expect_equal(nrow(ggplot2::layer_data(p1, red)), 1L)
  # without stored modes (method = "gmm" or an older object) the plot is a plain histogram
  old <- obj
  old@misc$scEpiplex$qc$density <- NULL
  expect_false("GeomLine" %in% geoms(sepi_plot_depth(old)[[1]]))
})

test_that("applied cuts are drawn as solid lines and suggested ones dashed", {
  obj <- sepi_qc(sim, verbose = FALSE)
  obj <- sepi_select_cells(obj, keep = "suggested", verbose = FALSE)
  p <- sepi_plot_depth(obj)[[1]]
  n_layers <- length(ggplot2::ggplot_build(p)$data)
  types <- unlist(lapply(seq_len(n_layers), function(i) {
    ld <- ggplot2::layer_data(p, i)
    if ("xintercept" %in% names(ld) && "linetype" %in% names(ld)) as.character(ld$linetype)
  }))
  expect_true("dashed" %in% types)
  expect_true("solid" %in% types)
})
