#' Simulate multiplexed histone mark data with a known truth
#'
#' Simulates single-cell data with several histone marks per cell, as a Seurat
#' object and, with `outdir`, as an epidex output folder (h5mu, whitelist,
#' fragment files, `cell_counts` and `readstats` tables) that
#' [sepi_load_epidex()] reads like real output.
#'
#' **Genome and marks.** `chroms` chromosomes (`chr1`, ...) of `chrom_length`
#' bp in bins of `bin_size`. Genes (promoter plus body), enhancers and
#' heterochromatin domains are placed at random. Each cell state has its own
#' active genes and enhancers, and each mark follows its usual pattern:
#' H3K4me3 at active promoters; H3K27ac at active promoters and enhancers;
#' H3K4me1 at enhancers; H3K36me3 over active gene bodies; H3K27me3 in domains
#' over inactive genes (so it is anti-correlated with H3K27ac); H3K9me3 in
#' large heterochromatin domains. Other mark names get random sharp sites.
#'
#' **Barcodes.** In each sample, barcodes are background (flat profile, few
#' counts), mid-depth, high-depth, or doublets of two cells. `mid_tier = "cells"`
#' makes the mid tier real cells with less DNA (the SCMID-Zwart001 situation);
#' `"background"` makes it background, so the suggestion should drop it. Each
#' sample has its own mark composition and mostly one cell state.
#'
#' @param n_samples Number of samples (`S1`, `S2`, ...).
#' @param n_states Number of cell states (`state1`, ...).
#' @param marks Mark names.
#' @param n_barcodes Number of barcodes over all samples.
#' @param chroms Number of chromosomes.
#' @param chrom_length Chromosome length in bp.
#' @param bin_size Bin size in bp.
#' @param tier_fractions Shares of background, mid and high barcodes (doublets
#'   are taken from the high share).
#' @param tier_depths Typical counts per barcode (all marks) of the three tiers.
#' @param mid_tier `"cells"` or `"background"`: what the mid tier is.
#' @param doublet_frac Share of doublets.
#' @param whitelist_min Barcodes with at least this many counts form the
#'   whitelist and the returned object (the pipeline's `min_gdna_counts_per_cell`).
#' @param experiment,genome Experiment and genome names used in the files.
#' @param outdir If given, the epidex-style output folder to write.
#' @param seed Random seed.
#' @param verbose Report progress.
#' @return A Seurat object with the whitelist barcodes, the truth columns
#'   `true_tier`, `true_type` (`"background"`, `"cell"`, `"doublet"`) and
#'   `true_state`, the columns `well`, `dup_rate`, `homotone_frac` and
#'   `frac_blacklisted_<mark>`, and (with `outdir`) the folder recorded for
#'   [sepi_add_epidex_fragments()].
#' @examples
#' sim <- sepi_simulate(n_barcodes = 600)
#' table(sim$sample, sim$true_type)
#'
#' dir <- file.path(tempdir(), "sim_example")
#' sim <- sepi_simulate(n_barcodes = 600, mid_tier = "background", outdir = dir)
#' list.files(dir, recursive = TRUE)
#' @export
sepi_simulate <- function(n_samples = 3, n_states = 3,
                          marks = c("H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3"),
                          n_barcodes = 3000, chroms = 3, chrom_length = 20e6, bin_size = 1e4,
                          tier_fractions = c(background = 0.4, mid = 0.2, high = 0.4),
                          tier_depths = c(background = 120, mid = 500, high = 2500),
                          mid_tier = c("cells", "background"), doublet_frac = 0.05,
                          whitelist_min = 100, experiment = "SIM001", genome = "toy",
                          outdir = NULL, seed = 1, verbose = TRUE) {
  mid_tier <- match.arg(mid_tier)
  if (tier_fractions[["high"]] <= doublet_frac) {
    stop("'doublet_frac' must be smaller than the high share of 'tier_fractions'.", call. = FALSE)
  }
  withr::with_seed(seed, .simulate(n_samples = n_samples, n_states = n_states, marks = marks,
                                   n_barcodes = n_barcodes, chroms = chroms,
                                   chrom_length = chrom_length, bin_size = bin_size,
                                   tier_fractions = tier_fractions, tier_depths = tier_depths,
                                   mid_tier = mid_tier, doublet_frac = doublet_frac,
                                   whitelist_min = whitelist_min, experiment = experiment,
                                   genome = genome, outdir = outdir, verbose = verbose))
}

.simulate <- function(n_samples, n_states, marks, n_barcodes, chroms, chrom_length, bin_size,
                      tier_fractions, tier_depths, mid_tier, doublet_frac, whitelist_min,
                      experiment, genome, outdir, verbose) {
  chrom_length <- as.integer(chrom_length)
  bin_size <- as.integer(bin_size)
  chrom_names <- paste0("chr", seq_len(chroms))
  nb <- as.integer(ceiling(chrom_length / bin_size))
  n_bins <- chroms * nb
  bin_chrom <- rep(seq_len(chroms), each = nb)
  bin_pos <- rep(seq_len(nb) - 1L, times = chroms)
  bin_start0 <- bin_pos * bin_size
  bin_names <- paste0(chrom_names[bin_chrom], ":", .int_text(bin_start0), "-",
                      .int_text(pmin(bin_start0 + bin_size, chrom_length)))

  .msg(verbose, "Simulating ", n_states, " cell states x ", length(marks), " marks over ",
       n_bins, " bins")
  states <- paste0("state", seq_len(n_states))
  prof <- .sim_profiles(n_bins, marks, n_states)
  samples <- paste0("S", seq_len(n_samples))
  state_prob <- matrix(unlist(lapply(seq_len(n_samples), function(s) {
    p <- rep(0.1, n_states)
    p[(s - 1L) %% n_states + 1L] <- 1
    p / sum(p)
  })), nrow = n_samples, byrow = TRUE)
  comp <- matrix(unlist(lapply(seq_len(n_samples), function(s) {
    p <- .sim_composition(marks) * exp(stats::rnorm(length(marks), 0, 0.25))
    p / sum(p)
  })), nrow = n_samples, byrow = TRUE, dimnames = list(NULL, marks))

  # barcodes
  n_per <- rep(n_barcodes %/% n_samples, n_samples)
  n_per[n_samples] <- n_barcodes - sum(n_per[-n_samples])
  smp_idx <- rep(seq_len(n_samples), n_per)
  n_cells <- length(smp_idx)
  probs <- c(tier_fractions[["background"]], tier_fractions[["mid"]],
             tier_fractions[["high"]] - doublet_frac, doublet_frac)
  tier <- sample(c("background", "mid", "high", "doublet"), n_cells, replace = TRUE, prob = probs)
  depth_mean <- c(background = tier_depths[["background"]], mid = tier_depths[["mid"]],
                  high = tier_depths[["high"]], doublet = 2 * tier_depths[["high"]])
  depth_sd <- c(background = 0.2, mid = 0.15, high = 0.2, doublet = 0.15)
  depth <- pmax(1L, as.integer(round(10^stats::rnorm(n_cells, log10(depth_mean[tier]),
                                                     depth_sd[tier]))))
  is_cell <- tier %in% c("high", "doublet") | (tier == "mid" & mid_tier == "cells")
  state_a <- vapply(seq_len(n_cells), function(i) {
    sample.int(n_states, 1L, prob = state_prob[smp_idx[i], ])
  }, integer(1))
  state_b <- vapply(seq_len(n_cells), function(i) {
    if (n_states == 1L) return(1L)
    others <- setdiff(seq_len(n_states), state_a[i])
    others[sample.int(length(others), 1L)]
  }, integer(1))
  barcode <- as.character(sample.int(900000000L, n_cells) + 99999999L)
  cell_names <- paste(experiment, samples[smp_idx], barcode, sep = "|")
  wells <- vapply(seq_len(n_cells), function(i) {
    paste0(LETTERS[sample.int(8L, 1L)], smp_idx[i])
  }, character(1))

  # counts per barcode and mark
  mark_n <- matrix(unlist(lapply(seq_len(n_cells), function(i) {
    as.integer(stats::rmultinom(1L, depth[i], comp[smp_idx[i], ]))
  })), nrow = n_cells, byrow = TRUE, dimnames = list(NULL, marks))

  # bins of every count
  counts <- list()
  frag_tabs <- list()
  for (j in seq_along(marks)) {
    m <- marks[j]
    bins <- vector("list", n_cells)
    for (i in seq_len(n_cells)) {
      n <- mark_n[i, j]
      if (n == 0L) {
        bins[[i]] <- integer(0)
      } else if (!is_cell[i]) {
        bins[[i]] <- sample.int(n_bins, n, replace = TRUE)
      } else if (tier[i] == "doublet") {
        na <- n %/% 2L
        bins[[i]] <- c(.sim_draw(prof[[state_a[i]]][[m]], na),
                       .sim_draw(prof[[state_b[i]]][[m]], n - na))
      } else {
        bins[[i]] <- .sim_draw(prof[[state_a[i]]][[m]], n)
      }
    }
    cell_idx <- rep(seq_len(n_cells), lengths(bins))
    bin_idx <- unlist(bins, use.names = FALSE)
    counts[[m]] <- Matrix::sparseMatrix(i = bin_idx, j = cell_idx, x = 1,
                                        dims = c(n_bins, n_cells),
                                        dimnames = list(bin_names, cell_names))
    if (!is.null(outdir)) {
      len <- pmin(pmax(as.integer(round(stats::rlnorm(length(bin_idx), log(250), 0.35))), 60L), 1000L)
      start0 <- bin_start0[bin_idx] + as.integer(floor(stats::runif(length(bin_idx)) * bin_size))
      start0 <- pmin(start0, chrom_length - 2L)
      frag_tabs[[m]] <- data.frame(chrom = chrom_names[bin_chrom[bin_idx]], start = start0,
                                   end = pmin(start0 + len, chrom_length),
                                   cell = cell_names[cell_idx], count = 1L,
                                   stringsAsFactors = FALSE)
    }
  }
  names(counts) <- marks

  # per-cell statistics tables, as epidex writes them
  cell_counts <- .sim_cell_counts(cell_names, samples[smp_idx], mark_n)
  readstats <- .sim_readstats(samples[smp_idx], barcode, wells, mark_n, is_cell)

  total <- rowSums(mark_n)
  white <- total >= whitelist_min
  .msg(verbose, sum(white), " of ", n_cells, " barcodes with at least ", whitelist_min, " counts")
  truth <- data.frame(
    true_tier = tier,
    true_type = ifelse(tier == "doublet", "doublet", ifelse(is_cell, "cell", "background")),
    true_state = ifelse(!is_cell, NA_character_,
                        ifelse(tier == "doublet", paste0(states[state_a], "+", states[state_b]),
                               states[state_a])),
    row.names = cell_names, stringsAsFactors = FALSE)
  keep_cells <- cell_names[white]
  obj <- sepi_create(lapply(counts, function(x) x[, keep_cells, drop = FALSE]),
                     sample = stats::setNames(samples[smp_idx][white], keep_cells),
                     metadata = truth[keep_cells, , drop = FALSE], project = experiment,
                     verbose = FALSE)
  obj$experiment <- rep(experiment, ncol(obj))
  st <- .epidex_cell_stats(cell_counts, readstats, experiment, colnames(obj), marks)
  obj <- SeuratObject::AddMetaData(obj, st)

  if (!is.null(outdir)) {
    .msg(verbose, "Writing an epidex-style folder to ", outdir)
    .sim_write(outdir, genome, experiment, counts, keep_cells, frag_tabs, cell_counts,
               readstats, bin_size)
    outdir <- normalizePath(outdir, winslash = "/")
    obj <- .update_misc(obj, "epidex", list(
      outdir = outdir, source_dir = outdir, genome = genome, experiment = experiment,
      mode = "all", bin_size = bin_size, marks = marks,
      h5mu = .epidex_files(outdir, genome, experiment)$h5mu, readstats = NA_character_))
  } else {
    obj <- .update_misc(obj, "epidex", list(bin_size = bin_size, genome = genome,
                                            experiment = experiment, marks = marks))
  }
  obj
}

# n draws from a cumulative bin probability vector.
.sim_draw <- function(cum, n) {
  if (n <= 0L) return(integer(0))
  pmin(findInterval(stats::runif(n), cum) + 1L, length(cum))
}

.sim_composition <- function(marks) {
  base <- c(H3K27ac = 0.18, H3K27me3 = 0.20, H3K36me3 = 0.15, H3K4me1 = 0.15,
            H3K4me3 = 0.10, H3K9me3 = 0.22)
  out <- base[marks]
  out[is.na(out)] <- mean(base)
  stats::setNames(as.numeric(out), marks)
}

.sim_span <- function(from, to, n_bins) {
  idx <- unlist(mapply(seq.int, from, pmax(from, to), SIMPLIFY = FALSE), use.names = FALSE)
  idx[idx >= 1L & idx <= n_bins]
}

# Cumulative bin probabilities per state and mark.
.sim_profiles <- function(n_bins, marks, n_states) {
  n_genes <- max(10L, n_bins %/% 40L)
  gene_start <- sort(sample.int(n_bins, n_genes))
  gene_len <- sample(5:40, n_genes, replace = TRUE)
  housekeeping <- stats::runif(n_genes) < 0.4
  gene_active <- matrix(stats::runif(n_genes * n_states) < 0.3, n_genes, n_states)
  n_enh <- 2L * n_genes
  enh <- sample.int(n_bins, n_enh)
  enh_state <- ifelse(stats::runif(n_enh) < 0.3, 0L, sample.int(n_states, n_enh, replace = TRUE))
  n_het <- max(3L, n_bins %/% 600L)
  het_start <- sample.int(n_bins, n_het)
  het_len <- sample(50:300, n_het, replace = TRUE)
  het_state <- ifelse(stats::runif(n_het) < 0.7, 0L, sample.int(n_states, n_het, replace = TRUE))
  rand_sites <- sample.int(n_bins, max(10L, n_bins %/% 50L))
  rand_state <- sample.int(n_states, length(rand_sites), replace = TRUE)

  lapply(seq_len(n_states), function(s) {
    active <- housekeeping | gene_active[, s]
    enh_on <- enh[enh_state == 0L | enh_state == s]
    het_on <- het_state == 0L | het_state == s
    out <- lapply(marks, function(m) {
      w <- rep(1, n_bins)
      add <- function(idx, val) {
        idx <- idx[idx >= 1L & idx <= n_bins]
        w[idx] <<- w[idx] + val
      }
      if (grepl("K4me3|K4me2|K9ac", m)) {
        add(gene_start[active], 40)
      } else if (grepl("K27ac", m)) {
        add(gene_start[active], 30)
        add(enh_on, 25)
      } else if (grepl("K4me1", m)) {
        add(c(enh_on - 1L, enh_on, enh_on + 1L), 15)
        add(c(gene_start[active] - 1L, gene_start[active] + 1L), 5)
      } else if (grepl("K36me3|K79me2", m)) {
        add(.sim_span(gene_start[active], gene_start[active] + gene_len[active], n_bins), 4)
      } else if (grepl("K27me3", m)) {
        off <- !active
        add(.sim_span(gene_start[off] - 10L, gene_start[off] + gene_len[off] + 10L, n_bins), 6)
      } else if (grepl("K9me3|K9me2|K20me3", m)) {
        add(.sim_span(het_start[het_on], het_start[het_on] + het_len[het_on], n_bins), 5)
      } else {
        add(rand_sites[rand_state == s], 30)
      }
      cumsum(w) / sum(w)
    })
    stats::setNames(out, marks)
  })
}

.sim_cell_counts <- function(cell_names, sample, mark_n) {
  marks <- colnames(mark_n)
  rows <- lapply(seq_along(marks), function(j) {
    n <- mark_n[, j]
    bl <- stats::rpois(length(n), 0.01 * n)
    d1 <- data.frame(cell = cell_names, sample = sample, epitope = marks[j],
                     placement = "matrix", count = n, stringsAsFactors = FALSE)
    d2 <- data.frame(cell = cell_names, sample = sample, epitope = marks[j],
                     placement = "blacklisted", count = bl, stringsAsFactors = FALSE)
    rbind(d1[d1$count > 0, ], d2[d2$count > 0, ])
  })
  out <- do.call(rbind, rows)
  out[order(out$cell, out$epitope), ]
}

.sim_readstats <- function(sample, barcode, wells, mark_n, is_cell) {
  marks <- colnames(mark_n)
  k <- length(marks)
  pairs <- expand.grid(e1 = seq_len(k), e2 = seq_len(k))
  homo <- pairs$e1 == pairs$e2
  rows <- lapply(seq_len(nrow(mark_n)), function(i) {
    u_tot <- sum(mark_n[i, ])
    if (u_tot == 0) return(NULL)
    p <- mark_n[i, ] / u_tot
    h <- if (is_cell[i]) stats::rbeta(1, 8, 2) else stats::rbeta(1, 4, 4)
    w <- ifelse(homo, h * p[pairs$e1], (1 - h) * p[pairs$e1] * p[pairs$e2])
    w <- w / sum(w)
    u <- as.integer(stats::rmultinom(1L, u_tot, w))
    sel <- u > 0
    u <- u[sel]
    dup <- stats::runif(1, 0.1, 0.6)
    valid <- u + stats::rpois(length(u), u * dup)
    mapped <- valid + stats::rpois(length(u), 0.03 * valid)
    total <- mapped + stats::rpois(length(u), 0.03 * mapped)
    data.frame(sample = sample[i], barcode = barcode[i], well = wells[i],
               epitope1 = marks[pairs$e1[sel]], epitope2 = marks[pairs$e2[sel]],
               total_reads = total, mapped_reads = mapped, valid_reads = valid,
               unique_reads = u, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}


## Writing the epidex-style folder --------------------------------------------

.sim_write <- function(outdir, genome, experiment, counts, whitelist, frag_tabs, cell_counts,
                       readstats, bin_size) {
  outs <- file.path(outdir, "outs", genome)
  for (d in c(file.path(outs, c("h5mu", "cells", "fragments")),
              file.path(outdir, "statistics", "cells", genome))) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  mats <- lapply(counts, function(x) x[, Matrix::colSums(x) > 0, drop = FALSE])
  .write_h5mu(file.path(outs, "h5mu", sprintf("%s__all.h5mu", experiment)), mats, bin_size)
  writeLines(whitelist, file.path(outs, "cells", sprintf("%s.epi.cells.txt", experiment)))
  for (m in names(frag_tabs)) {
    f <- frag_tabs[[m]]
    f <- f[order(f$chrom, f$start, f$end), , drop = FALSE]
    path <- file.path(outs, "fragments", sprintf("%s__%s__all.fragments.tsv", experiment, m))
    data.table::fwrite(f, path, sep = "\t", col.names = FALSE, quote = FALSE)
    gz <- paste0(path, ".gz")
    Rsamtools::bgzip(path, dest = gz, overwrite = TRUE)
    unlink(path)
    Rsamtools::indexTabix(gz, format = "bed")
  }
  data.table::fwrite(cell_counts, file.path(outdir, "statistics", "cells", genome,
                                            sprintf("%s.cell_counts.tsv.gz", experiment)),
                     sep = "\t")
  data.table::fwrite(readstats, file.path(outdir, "statistics",
                                          sprintf("%s__gDNA__%s.readstats.csv", experiment, genome)))
  invisible(outdir)
}

# A minimal MuData file with one modality per mark, laid out as AnnData writes
# it: X as CSR (cells x bins), obs and var with an _index and a column order.
.write_h5mu <- function(path, mats, bin_size) {
  if (file.exists(path)) unlink(path)
  rhdf5::h5createFile(path)
  rhdf5::h5createGroup(path, "mod")
  for (m in names(mats)) {
    x <- mats[[m]]
    base <- paste0("mod/", m)
    for (grp in c(base, paste0(base, c("/X", "/obs", "/var", "/uns")))) {
      rhdf5::h5createGroup(path, grp)
    }
    # a bins x cells CSC matrix is the CSR form of the cells x bins one
    rhdf5::h5write(as.numeric(x@x), path, paste0(base, "/X/data"))
    rhdf5::h5write(as.integer(x@i), path, paste0(base, "/X/indices"))
    rhdf5::h5write(as.integer(x@p), path, paste0(base, "/X/indptr"))
    rhdf5::h5write(colnames(x), path, paste0(base, "/obs/_index"))
    rhdf5::h5write(as.numeric(Matrix::colSums(x)), path, paste0(base, "/obs/n_counts"))
    rhdf5::h5write(rownames(x), path, paste0(base, "/var/_index"))
    rhdf5::h5write(as.numeric(Matrix::rowSums(x)), path, paste0(base, "/var/n_counts"))
    rhdf5::h5write(as.integer(bin_size), path, paste0(base, "/uns/bin_size"))
  }
  .h5_group_attrs(path, "mod", list("mod-order" = names(mats)))
  for (m in names(mats)) {
    base <- paste0("mod/", m)
    .h5_group_attrs(path, paste0(base, "/X"),
                    list("encoding-type" = "csr_matrix",
                         shape = as.integer(c(ncol(mats[[m]]), nrow(mats[[m]])))))
    for (side in c("/obs", "/var")) {
      .h5_group_attrs(path, paste0(base, side),
                      list("_index" = "_index", "column-order" = "n_counts",
                           "encoding-type" = "dataframe"))
    }
  }
  rhdf5::h5closeAll()
  invisible(path)
}

.h5_group_attrs <- function(path, group, attrs) {
  fid <- rhdf5::H5Fopen(path)
  on.exit(rhdf5::H5Fclose(fid), add = TRUE)
  gid <- rhdf5::H5Gopen(fid, group)
  on.exit(rhdf5::H5Gclose(gid), add = TRUE, after = FALSE)
  # one-element strings as HDF5 scalars, as h5py/AnnData write them
  for (nm in names(attrs)) {
    val <- attrs[[nm]]
    scalar <- is.character(val) && length(val) == 1L && nm != "column-order"
    rhdf5::h5writeAttribute(val, gid, nm, asScalar = scalar)
  }
  invisible()
}
