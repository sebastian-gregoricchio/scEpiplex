test_that("the simulator returns a Seurat object with the truth", {
  expect_s4_class(sim, "Seurat")
  expect_setequal(sepi_marks(sim), sim_marks)
  expect_true(all(c("sample", "true_type", "true_state", "well", "dup_rate",
                    "homotone_frac") %in% colnames(sim[[]])))
  expect_true(all(sim$true_type %in% c("background", "cell", "doublet")))
  expect_equal(sepi_misc(sim, "epidex")$bin_size, 10000L)
})

test_that("the simulated folder loads back with the same counts", {
  obj <- sepi_load_epidex(sim_dir, genome = "toy", experiment = "SIM001", verbose = FALSE)
  expect_s4_class(obj, "Seurat")
  expect_setequal(colnames(obj), colnames(sim))
  expect_setequal(sepi_marks(obj), sim_marks)
  for (m in c("H3K27ac", "H3K9me3")) {
    a <- Matrix::colSums(SeuratObject::GetAssayData(obj, assay = m, layer = "counts"))
    b <- Matrix::colSums(SeuratObject::GetAssayData(sim, assay = m, layer = "counts"))
    expect_equal(as.numeric(a[colnames(sim)]), as.numeric(b))
  }
  expect_true(all(c("dup_rate", "homotone_frac", "well", "frac_blacklisted_H3K27ac") %in%
                    colnames(obj[[]])))
  expect_equal(obj[[]][colnames(sim), "dup_rate"], sim[[]][colnames(sim), "dup_rate"])
  ep <- sepi_misc(obj, "epidex")
  expect_equal(ep$bin_size, 10000L)
  expect_equal(normalizePath(ep$source_dir), normalizePath(sim_dir))
})

test_that("cells = 'all' with min_counts reaches below the whitelist", {
  obj <- sepi_load_epidex(sim_dir, genome = "toy", experiment = "SIM001", cells = "all",
                          min_counts = 20, stats = FALSE, verbose = FALSE)
  expect_gt(ncol(obj), ncol(sim))
})

test_that("exclude_samples drops cells before reading", {
  obj <- sepi_load_epidex(sim_dir, genome = "toy", experiment = "SIM001",
                          exclude_samples = "S2", stats = FALSE, verbose = FALSE)
  expect_true(all(obj$sample == "S1"))
})

test_that("a folder moved by move_results.sh finds the read statistics through MOVED.txt", {
  dest <- local_tmpdir()
  dir.create(file.path(dest, "outs", "toy"), recursive = TRUE)
  dir.create(file.path(dest, "statistics"), recursive = TRUE)
  file.copy(file.path(sim_dir, "outs", "toy", c("h5mu", "cells")), file.path(dest, "outs", "toy"),
            recursive = TRUE)
  file.copy(file.path(sim_dir, "statistics", "cells"), file.path(dest, "statistics"),
            recursive = TRUE)
  writeLines(c("Moved by move_results.sh on 2026-12-11 00:56",
               paste0("from: ", sim_dir),
               "bin size (read from the matrices): 10000"),
             file.path(dest, "MOVED.txt"))
  obj <- sepi_load_epidex(dest, genome = "toy", experiment = "SIM001", verbose = FALSE)
  expect_equal(normalizePath(sepi_misc(obj, "epidex")$source_dir), normalizePath(sim_dir))
  expect_true("dup_rate" %in% colnames(obj[[]]))

  # an original folder that no longer exists: explicit readstats still works
  writeLines(c("from: /no/such/folder"), file.path(dest, "MOVED.txt"))
  rs <- Sys.glob(file.path(sim_dir, "statistics", "*.readstats.csv"))
  expect_message(
    obj2 <- sepi_load_epidex(dest, genome = "toy", experiment = "SIM001", readstats = rs,
                             verbose = FALSE),
    "no longer exists")
  expect_true("dup_rate" %in% colnames(obj2[[]]))
})

test_that("sepi_create accepts both region styles and a single sample", {
  set.seed(1)
  cells <- paste0("c", 1:30)
  m1 <- Matrix::rsparsematrix(20, 30, 0.3, rand.x = function(n) rpois(n, 2) + 1,
                              dimnames = list(paste0("chr1:", seq(0, 19e4, 1e4), "-",
                                                     seq(1e4, 20e4, 1e4)), cells))
  m2 <- Matrix::rsparsematrix(20, 30, 0.3, rand.x = function(n) rpois(n, 2) + 1,
                              dimnames = list(paste0("chr1-", seq(1, 19e4 + 1, 1e4), "-",
                                                     seq(1e4, 20e4, 1e4)), cells))
  obj <- sepi_create(list(A = m1, B = m2), sample = "S", verbose = FALSE)
  expect_setequal(sepi_marks(obj), c("A", "B"))
  expect_equal(rownames(obj[["A"]])[1], rownames(obj[["B"]])[1])
  expect_true(all(obj$sample == "S"))
})
