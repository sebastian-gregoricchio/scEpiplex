test_that("sepi_pseudobulk sums the counts per group", {
  pb <- sepi_pseudobulk(sim, group_by = "sample", marks = c("H3K27ac", "H3K9me3"))
  expect_named(pb, c("H3K27ac", "H3K9me3"))
  info <- attr(pb, "groups")
  expect_equal(info$n_cells, as.vector(table(sim$sample)[info$group]))
  tot <- Matrix::colSums(SeuratObject::GetAssayData(sim, assay = "H3K27ac", layer = "counts"))
  expect_equal(sum(pb$H3K27ac), sum(tot))
  expect_equal(as.numeric(Matrix::colSums(pb$H3K27ac)),
               as.numeric(tapply(tot, sim$sample, sum)[colnames(pb$H3K27ac)]))
})

test_that("sepi_min_cells gives rising curves and a suggestion", {
  obj <- sim[, sim$true_type == "cell"]
  obj <- sepi_min_cells(obj, group_by = "sample", marks = c("H3K4me3", "H3K27me3"),
                        n_grid = c(5, 10, 20, 40), n_pairs = 5, bin_sizes = 50000,
                        verbose = FALSE)
  mc <- sepi_misc(obj, "min_cells")
  expect_true(all(c("draws", "summary", "per_mark", "per_group") %in% names(mc)))
  expect_setequal(unique(mc$summary$bin_size), c(10000, 50000))
  s <- mc$summary[mc$summary$bin_size == 10000, ]
  first <- s[s$n == min(s$n), ]
  last <- s[s$n == max(s$n), ]
  m <- merge(first, last, by = c("group", "mark"))
  expect_true(mean(m$reproducibility.y >= m$reproducibility.x) >= 0.75)
  p <- sepi_plot_min_cells(obj)
  expect_s4_class(p, "sepi_plots")
  expect_length(p, 3L)
})

test_that("sepi_min_cells is reproducible across n_cores", {
  skip_on_os("windows")
  obj <- sim[, sim$true_type == "cell"]
  a <- sepi_min_cells(obj, group_by = "sample", marks = "H3K4me3", n_grid = c(5, 10),
                      n_pairs = 3, verbose = FALSE)
  b <- sepi_min_cells(obj, group_by = "sample", marks = "H3K4me3", n_grid = c(5, 10),
                      n_pairs = 3, n_cores = 2, verbose = FALSE)
  expect_equal(sepi_misc(a, "min_cells")$draws, sepi_misc(b, "min_cells")$draws)
})
