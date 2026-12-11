## ----------------------------------------------------------------------------------------
##  Shared fixtures
##  testthat sources this file before the tests: the simulated data are built once and
##  reused by every test file.
## ----------------------------------------------------------------------------------------

sim_dir <- file.path(tempdir(), "scEpiplex_test_sim")
sim_marks <- c("H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3")

if (!file.exists(file.path(sim_dir, "sim.rds"))) {
  sim <- sepi_simulate(n_samples = 2, n_states = 2, n_barcodes = 1200, chroms = 2,
                       chrom_length = 10e6, outdir = sim_dir, seed = 1, verbose = FALSE)
  saveRDS(sim, file.path(sim_dir, "sim.rds"))
}
sim <- readRDS(file.path(sim_dir, "sim.rds"))

# QC'd, subset and embedded copy, built on first use
sim_embedded <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      x <- sepi_qc(sim, verbose = FALSE)
      x <- sepi_select_cells(x, keep = "suggested", verbose = FALSE)
      x <- x[, x$qc_pass]
      x <- sepi_lsi(x, n = 20, max_dims = 15, verbose = FALSE)
      cache <<- x
    }
    cache
  }
})

# Temporary directory removed when the calling test exits
local_tmpdir <- function(envir = parent.frame()) {
  path <- file.path(tempdir(), paste0("scEpiplex.test.", paste0(sample(letters, 8), collapse = "")))
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  withr::defer(unlink(path, recursive = TRUE, force = TRUE), envir = envir)
  path
}
