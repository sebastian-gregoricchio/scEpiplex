test_that("chromosome names are converted between styles", {
  conv <- scEpiplex:::.convert_seqnames
  expect_equal(conv(c("1", "MT", "X"), "UCSC"), c("chr1", "chrM", "chrX"))
  expect_equal(conv(c("chr1", "chrM"), "Ensembl"), c("1", "MT"))
  h <- scEpiplex:::.harmonize_seqnames
  expect_message(res <- h(c("1", "2"), c("chr1", "chr2"), "test regions"), "converted")
  expect_equal(res$names, c("chr1", "chr2"))
  expect_warning(h(c("chr1", "chr9"), c("chr1", "chr2"), "test regions", verbose = FALSE),
                 "not in the object")
  expect_error(h("chr9", c("chr1", "chr2"), "test regions", verbose = FALSE), "none")
})

test_that("bigwigs are written with the expected signal", {
  skip_on_os("windows")  # rtracklayer's bigWig support
  skip_if_not_installed("rtracklayer")
  obj <- sepi_add_epidex_fragments(sim[, sim$true_type == "cell"], verbose = FALSE)
  out <- local_tmpdir()
  files <- sepi_export_bigwigs(obj, group_by = "sample", outdir = out, marks = "H3K27ac",
                               bin_size = 1000, normalization = "per_cell", min_cells = 5,
                               chrom_sizes = c(chr1 = 10e6, chr2 = 10e6), verbose = FALSE)
  expect_equal(nrow(files), 2L)
  expect_true(all(file.exists(files$file)))

  # total signal = fragment bp of the group's cells / number of cells
  frag <- scEpiplex:::.fread_file(file.path(sim_dir, "outs", "toy", "fragments",
                                      "SIM001__H3K27ac__all.fragments.tsv.gz"),
                            header = FALSE, col.names = c("chrom", "start", "end", "cell", "count"))
  g <- files$group[1]
  cells <- colnames(obj)[obj$sample == g]
  f <- frag[frag$cell %in% cells, ]
  expected <- sum(f$end - f$start) / length(cells)
  bw <- rtracklayer::import.bw(files$file[files$group == g])
  observed <- sum(bw$score * IRanges::width(bw))
  expect_equal(observed, expected, tolerance = 1e-3)
})

test_that("a blacklist in the other naming style is converted and applied", {
  skip_on_os("windows")  # rtracklayer's bigWig support
  skip_if_not_installed("rtracklayer")
  obj <- sepi_add_epidex_fragments(sim[, sim$true_type == "cell"], verbose = FALSE)
  out <- local_tmpdir()
  bl <- GenomicRanges::GRanges("1", IRanges::IRanges(1, 5e6))
  expect_message(
    files <- sepi_export_bigwigs(obj, group_by = "sample", outdir = out, marks = "H3K27ac",
                                 bin_size = 1000, blacklist = bl, min_cells = 5,
                                 chrom_sizes = c(chr1 = 10e6, chr2 = 10e6)),
    "converted")
  bw <- rtracklayer::import.bw(files$file[1])
  inside <- IRanges::overlapsAny(bw, GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 4.99e6)))
  expect_true(all(bw$score[inside] == 0))
})
