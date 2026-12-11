test_that("sepi_lsi drops depth components and stores the dimensions", {
  obj <- sim_embedded()
  lsi <- sepi_misc(obj, "lsi")
  expect_setequal(names(lsi$dims), sim_marks)
  expect_true(all(paste0("lsi_", sim_marks) %in% SeuratObject::Reductions(obj)))
  expect_true(all(c("mark", "component", "r", "dropped", "used") %in% names(lsi$depth_cor)))
  # the first component follows depth in at least one mark
  expect_true(any(!vapply(lsi$dims, function(d) 1L %in% d, logical(1))))
})

test_that("sepi_lsi refuses cells with zero counts", {
  set.seed(1)
  cells <- paste0("E|S|", 1:40)
  starts <- seq.int(0L, 490000L, by = 10000L)
  bins <- paste0("chr1:", starts, "-", starts + 10000L)
  a <- Matrix::rsparsematrix(50, 40, 0.3, rand.x = function(n) rpois(n, 2) + 1,
                             dimnames = list(bins, cells))
  b <- a
  b[, 1] <- 0
  obj <- sepi_create(list(A = a, B = b), verbose = FALSE)
  expect_error(sepi_lsi(obj, n = 5, verbose = FALSE), "zero counts")
})

test_that("dims can be set by hand", {
  obj <- sim_embedded()
  obj <- sepi_lsi(obj, n = 20, max_dims = 15, dims = list(H3K27ac = 2:10), verbose = FALSE)
  expect_equal(sepi_misc(obj, "lsi")$dims$H3K27ac, 2:10)
})

test_that("sepi_wnn and sepi_umap_marks add embeddings and clusters", {
  obj <- sim_embedded()
  obj <- sepi_wnn(obj, resolution = c(0.3, 0.8), verbose = FALSE)
  expect_true(all(c("wnn_res.0.3", "wnn_res.0.8") %in% colnames(obj[[]])))
  expect_false("wsnn_res.0.3" %in% colnames(obj[[]]))
  expect_true("wnn.umap" %in% SeuratObject::Reductions(obj))
  expect_true(all(paste0(sim_marks, ".weight") %in% colnames(obj[[]])))
  obj <- sepi_umap_marks(obj, marks = c("H3K27ac", "H3K27me3"), verbose = FALSE)
  expect_true(all(c("umap_H3K27ac", "umap_H3K27me3") %in% SeuratObject::Reductions(obj)))
  p <- sepi_plot_umap(obj, reduction = c("wnn.umap", "umap_H3K27ac"),
                      group_by = c("sample", "nCount_total"))
  expect_s4_class(p, "sepi_plots")
  expect_length(p, 4L)
  expect_s4_class(sepi_plot_mark_weights(obj), "sepi_plots")
})

test_that("sepi_find_markers ranks region x mark pairs across marks", {
  obj <- sim_embedded()
  obj <- obj[, obj$true_type == "cell"]
  mk <- sepi_find_markers(obj, group_by = "true_state", marks = c("H3K27ac", "H3K4me3"),
                          verbose = FALSE)
  expect_true(all(c("group", "mark", "region", "log2FC", "p_adj", "direction", "rank") %in%
                    names(mk$markers)))
  expect_gt(nrow(mk$markers), 0)
  expect_true(all(mk$markers$p_adj >= mk$markers$p_val - 1e-12))
  expect_setequal(unique(mk$markers$mark), c("H3K27ac", "H3K4me3"))
  expect_s4_class(sepi_plot_markers(obj, mk, top_n = 3), "sepi_plots")
})
