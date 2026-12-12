test_that("sepi_qc finds depth groups and suggests the cells", {
  obj <- sepi_qc(sim, verbose = FALSE)
  qc <- sepi_misc(obj, "qc")
  expect_true(all(c("group", "depth_group", "suggested", "reason") %in% names(qc$suggestion)))
  expect_true(all(c("nCount_total", "qc_depth_group", "qc_suggested",
                    "qc_enrich_H3K4me3", "qc_frac_H3K4me3") %in% colnames(obj[[]])))
  # at least two depth groups per sample in the simulation
  expect_true(all(vapply(qc$cuts, length, integer(1)) >= 1L))
  truth <- obj$true_type
  expect_gt(mean(obj$qc_suggested[truth == "cell"]), 0.8)
  expect_lt(mean(obj$qc_suggested[truth == "background"]), 0.5)
})

test_that("sepi_select_cells needs an explicit choice", {
  obj <- sepi_qc(sim, verbose = FALSE)
  expect_error(sepi_select_cells(obj, verbose = FALSE), "keep")
  a <- sepi_select_cells(obj, keep = "suggested", verbose = FALSE)
  expect_type(a$qc_pass, "logical")
  expect_true(all(a$qc_reason %in% c("pass", "group_not_kept", "tail", "zero_counts")))
  expect_false(is.null(sepi_misc(a, "qc")$applied))
  b <- sepi_select_cells(obj, cuts = 300, verbose = FALSE)
  expect_true(all(b$nCount_total[b$qc_pass] >= 300))
  top <- paste0("d", max(as.integer(sub("d", "", grep("^d", levels(obj$qc_depth_group), value = TRUE)))))
  c2 <- sepi_select_cells(obj, keep = list(S1 = top, S2 = top), verbose = FALSE)
  expect_lte(sum(c2$qc_pass), sum(a$qc_pass))
})

test_that("the GMM method runs", {
  skip_if_not_installed("mclust")
  obj <- sepi_qc(sim, method = "gmm", verbose = FALSE)
  expect_true("qc_depth_group" %in% colnames(obj[[]]))
})

test_that("results do not depend on n_cores", {
  skip_on_os("windows")
  a <- sepi_qc(sim, verbose = FALSE)
  b <- sepi_qc(sim, n_cores = 2, verbose = FALSE)
  expect_equal(a$qc_enrich_H3K27ac, b$qc_enrich_H3K27ac)
  expect_equal(as.character(a$qc_depth_group), as.character(b$qc_depth_group))
})

test_that("sepi_check_mixing flags clusters of lower-depth cells", {
  obj <- sepi_qc(sim, verbose = FALSE)
  res <- sepi_check_mixing(obj, cluster_col = "true_type", verbose = FALSE)
  expect_true(all(c("cluster", "n", "frac_not_top", "flagged") %in% names(res$summary)))
  expect_true(res$summary$flagged[res$summary$cluster == "background"])
})

test_that("the cut finders behave", {
  set.seed(1)
  x <- c(rnorm(300, 2, 0.15), rnorm(300, 3.5, 0.15))
  ct <- scEpiplex:::.cuts_density(x, bw_adjust = 1, valley_ratio = 0.8)
  expect_length(ct, 1L)
  expect_true(ct > 2.3 && ct < 3.2)
  expect_length(scEpiplex:::.cuts_density(rnorm(500, 3, 0.2), bw_adjust = 1, valley_ratio = 0.8), 0L)
  expect_equal(scEpiplex:::.merge_small(c(rep(1, 99), 5), cuts = 3, min_frac = 0.02), numeric(0))
})

test_that("the tail cut comes from the highest kept depth group", {
  set.seed(1)
  lx <- c(rnorm(500, 2.7, 0.15), rnorm(500, 3.8, 0.15))
  depth <- rep(c("d1", "d2"), each = 500)
  top <- scEpiplex:::.tail_cut_top(lx, depth, c("d1", "d2"), 3)
  expect_equal(top, scEpiplex:::.tail_cut(lx[501:1000], 3))
  expect_lt(top, scEpiplex:::.tail_cut(lx, 3))
  expect_equal(scEpiplex:::.tail_cut_top(lx, depth, "d1", 3), scEpiplex:::.tail_cut(lx[1:500], 3))
  expect_equal(scEpiplex:::.tail_cut_top(lx, depth, character(0), 3), Inf)
  # sepi_qc and sepi_select_cells agree on the suggested groups
  obj <- sepi_qc(sim, verbose = FALSE)
  qc <- sepi_misc(obj, "qc")
  a <- sepi_select_cells(obj, keep = "suggested", verbose = FALSE)
  ap <- sepi_misc(a, "qc")$applied$table
  expect_equal(ap$upper, unname(qc$tail_cut[ap$group]))
})

test_that("the density finder reports its peaks and every valley with its ratio", {
  set.seed(1)
  x <- c(rnorm(300, 2, 0.15), rnorm(300, 3.5, 0.15))
  m <- scEpiplex:::.density_modes(x, bw_adjust = 1, valley_ratio = 0.8)
  expect_equal(m$cuts, scEpiplex:::.cuts_density(x, bw_adjust = 1, valley_ratio = 0.8))
  expect_gte(nrow(m$peaks), 2L)
  v <- m$valleys
  expect_equal(sort(v$log10_counts[v$kept]), m$cuts)
  expect_true(all(v$ratio[v$kept] <= 0.8))
  expect_true(all(v$reason[!v$kept] %in% c("too shallow", "group below min_mode_frac")))
  # with valley_ratio = 0 every valley is too shallow
  m0 <- scEpiplex:::.density_modes(x, bw_adjust = 1, valley_ratio = 0)
  expect_length(m0$cuts, 0L)
  expect_true(nrow(m0$valleys) >= 1L && all(m0$valleys$reason == "too shallow"))
  expect_true(all(m0$valleys$ratio > 0))
})

test_that("sepi_qc stores the valleys of each sample, and the kept ones are the cuts", {
  obj <- sepi_qc(sim, verbose = FALSE)
  qc <- sepi_misc(obj, "qc")
  expect_setequal(names(qc$density), names(qc$cuts))
  v <- qc$valleys
  expect_true(all(c("group", "counts", "log10_counts", "ratio", "kept", "reason") %in% names(v)))
  for (g in names(qc$cuts)) {
    expect_equal(sort(v$log10_counts[v$group == g & v$kept]), unname(qc$cuts[[g]]))
  }
  expect_output(sepi_qc(sim), "too shallow|kept")
})
