#' Normalised coverage tracks per group of cells
#'
#' Writes one bigWig file per group and mark from the fragment files attached to
#' the marks' assays (see [sepi_add_epidex_fragments()] or the `fragments`
#' argument of [sepi_create()]). The signal is the pile-up of whole fragments,
#' averaged in bins of `bin_size` bp; the files are read one chromosome at a
#' time through their tabix index, so memory stays bounded. Only cells in the
#' object are used: subset it after quality control first.
#'
#' Normalisations:
#' - `"cpm_mark"`: divided by the group's fragments in that mark, x 1e6;
#' - `"cpm_all"`: divided by the group's fragments in all marks together, x 1e6.
#'   This keeps differences in mark composition between groups (e.g. a cluster
#'   with a larger share of H3K27ac). The fragment files are read twice;
#' - `"per_cell"`: divided by the number of cells: the average signal per cell.
#'
#' Writing bigWig files relies on rtracklayer, whose bigWig support does not
#' work on Windows; use Linux or macOS for this step.
#'
#' Fragments are counted once per line. Chromosome names of the fragment files,
#' `chrom_sizes` and `blacklist` are converted to the object's style (`chr1` or
#' `1`) when they differ.
#'
#' @param object A Seurat object with fragment files attached.
#' @param group_by Metadata column with the groups (clusters, samples...).
#' @param outdir Folder for the files; they are written to
#'   `<outdir>/<group_by>/<group>__<mark>.bw`.
#' @param marks Marks to export; `NULL` for all with fragment files.
#' @param bin_size Bin size of the tracks in bp.
#' @param normalization `"cpm_mark"`, `"cpm_all"` or `"per_cell"`.
#' @param chrom_sizes Chromosome lengths: a two-column file (chromosome, length)
#'   or a named vector. `NULL` uses the last fragment end of each chromosome,
#'   with a warning.
#' @param blacklist Regions set to zero: a GRanges object or a BED file, e.g.
#'   `Signac::blacklist_hg38_unified`.
#' @param min_cells Groups with fewer cells are skipped. `NULL` uses the largest
#'   per-group minimum from [sepi_min_cells()] when it was run on the same
#'   column, otherwise 50.
#' @param n_cores Number of marks written in parallel (forked processes).
#' @param BPPARAM A BiocParallel parameter object; overrides `n_cores`.
#' @param verbose Report progress.
#' @return Invisibly, a data.frame of the files written (group, mark, file,
#'   cells, fragments, scale factor).
#' @examples
#' # rtracklayer's bigWig support does not work on Windows
#' if (.Platform$OS.type != "windows") {
#'   dir <- file.path(tempdir(), "sim_bw")
#'   sim <- sepi_simulate(n_barcodes = 300, outdir = dir, verbose = FALSE)
#'   sim <- sepi_add_epidex_fragments(sim, verbose = FALSE)
#'   files <- sepi_export_bigwigs(sim[, sim$true_type == "cell"], group_by = "sample",
#'                                outdir = file.path(tempdir(), "tracks"), marks = "H3K27ac",
#'                                bin_size = 1000, min_cells = 5,
#'                                chrom_sizes = c(chr1 = 20e6, chr2 = 20e6, chr3 = 20e6))
#'   files
#' }
#' @export
sepi_export_bigwigs <- function(object, group_by, outdir, marks = NULL, bin_size = 50,
                                normalization = c("cpm_mark", "cpm_all", "per_cell"),
                                chrom_sizes = NULL, blacklist = NULL, min_cells = NULL,
                                n_cores = 1, BPPARAM = NULL, verbose = TRUE) {
  .check_seurat(object)
  .check_column(object, group_by)
  normalization <- match.arg(normalization)
  marks <- .resolve_marks(object, marks)
  bin_size <- as.integer(bin_size)

  g <- as.character(object[[]][colnames(object), group_by])
  groups <- split(colnames(object)[!is.na(g)], factor(g[!is.na(g)], levels = .group_levels(g)))
  if (is.null(min_cells)) {
    mc <- .get_misc(object)$min_cells
    min_cells <- 50
    if (!is.null(mc) && identical(mc$params$group_by, group_by)) {
      pg <- mc$per_group[mc$per_group$bin_size == mc$params$native_bin_size, ]
      if (nrow(pg) && any(!is.na(pg$min_cells))) min_cells <- max(pg$min_cells, na.rm = TRUE)
    }
    .msg(verbose, "min_cells = ", min_cells)
  }
  small <- names(groups)[lengths(groups) < min_cells]
  if (length(small)) {
    message("Skipping group(s) with fewer than ", min_cells, " cells: ", paste(small, collapse = ", "))
  }
  groups <- groups[lengths(groups) >= min_cells]
  if (!length(groups)) stop("no group has at least ", min_cells, " cells.", call. = FALSE)

  frag_info <- lapply(marks, function(m) .fragment_info(object, m))
  names(frag_info) <- marks
  no_frag <- marks[vapply(frag_info, is.null, logical(1))]
  if (length(no_frag)) {
    warning("no fragment files attached for ", paste(no_frag, collapse = ", "),
            ": skipped. See sepi_add_epidex_fragments().", call. = FALSE)
  }
  marks <- setdiff(marks, no_frag)
  if (!length(marks)) stop("no mark has fragment files attached.", call. = FALSE)

  chroms <- lapply(marks, function(m) unique(.feature_chrom(rownames(object[[m]]))))
  names(chroms) <- marks
  all_chroms <- unique(unlist(chroms))
  sizes <- .read_chrom_sizes(chrom_sizes)
  if (!is.null(sizes)) {
    h <- .harmonize_seqnames(names(sizes), all_chroms, "chromosome sizes", verbose)
    sizes <- stats::setNames(sizes[h$keep], h$names[h$keep])
  } else {
    warning("no 'chrom_sizes': each chromosome ends at its last fragment.", call. = FALSE)
  }
  bl <- .read_regions(blacklist, "blacklist")
  if (!is.null(bl)) bl <- .harmonize_granges(bl, all_chroms, "blacklist regions", verbose)

  cell_group <- stats::setNames(rep(names(groups), lengths(groups)), unlist(groups, use.names = FALSE))
  n_cells <- stats::setNames(lengths(groups), names(groups))
  out_dir <- file.path(outdir, .safe_name(group_by))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  denom_all <- NULL
  if (normalization == "cpm_all") {
    .msg(verbose, "Counting the fragments of each group in all marks")
    counts <- .par_lapply(marks, .count_mark_fragments, frag_info = frag_info, chroms = chroms,
                          cell_group = cell_group, group_names = names(groups),
                          n_cores = n_cores, BPPARAM = BPPARAM)
    denom_all <- Reduce(`+`, counts)
  }
  .msg(verbose, "Writing ", length(groups), " group(s) x ", length(marks), " mark(s) to ", out_dir)
  res <- .par_lapply(marks, .bigwig_mark, frag_info = frag_info, chroms = chroms,
                     cell_group = cell_group, group_names = names(groups), sizes = sizes,
                     blacklist = bl, bin_size = bin_size, normalization = normalization,
                     denom_all = denom_all, n_cells = n_cells, out_dir = out_dir,
                     n_cores = n_cores, BPPARAM = BPPARAM)
  files <- do.call(rbind, res)
  rownames(files) <- NULL
  invisible(files)
}

# Fragments of one chromosome for all files of a mark, with the object cell and
# its group; NULL when there are none.
.mark_chrom_fragments <- function(files, chrom, cell_group) {
  parts <- list()
  for (f in files) {
    seqs <- Rsamtools::seqnamesTabix(Rsamtools::TabixFile(f$path))
    fstyle <- .chr_style(seqs)
    fchrom <- if (!is.na(fstyle) && !identical(fstyle, .chr_style(chrom))) {
      .convert_seqnames(chrom, fstyle)
    } else {
      chrom
    }
    d <- .read_fragments_chrom(f$path, fchrom)
    if (is.null(d)) next
    d$group <- unname(cell_group[unname(f$map[d$cell])])
    d <- d[!is.na(d$group), c("start", "end", "group"), drop = FALSE]
    if (nrow(d)) parts[[length(parts) + 1L]] <- d
  }
  if (!length(parts)) return(NULL)
  do.call(rbind, parts)
}

.count_mark_fragments <- function(mark, frag_info, chroms, cell_group, group_names) {
  n <- stats::setNames(numeric(length(group_names)), group_names)
  for (chrom in chroms[[mark]]) {
    d <- .mark_chrom_fragments(frag_info[[mark]], chrom, cell_group)
    if (is.null(d)) next
    tab <- table(factor(d$group, levels = group_names))
    n <- n + as.numeric(tab)
  }
  n
}

.bigwig_mark <- function(mark, frag_info, chroms, cell_group, group_names, sizes, blacklist,
                         bin_size, normalization, denom_all, n_cells, out_dir) {
  sums <- stats::setNames(rep(list(list()), length(group_names)), group_names)
  n_frag <- stats::setNames(numeric(length(group_names)), group_names)
  chrom_len <- numeric(0)
  for (chrom in chroms[[mark]]) {
    d <- .mark_chrom_fragments(frag_info[[mark]], chrom, cell_group)
    if (is.null(d)) next
    len <- if (!is.null(sizes) && chrom %in% names(sizes)) sizes[[chrom]] else max(d$end)
    len <- as.integer(len)
    chrom_len[chrom] <- len
    d$end <- pmin(d$end, len)
    d <- d[d$end > d$start, , drop = FALSE]
    nb <- ceiling(len / bin_size)
    starts <- seq.int(1L, by = bin_size, length.out = nb)
    widths <- as.integer(pmin(bin_size, len - starts + 1L))
    for (gname in unique(d$group)) {
      dg <- d[d$group == gname, , drop = FALSE]
      n_frag[gname] <- n_frag[gname] + nrow(dg)
      cov <- IRanges::coverage(IRanges::IRanges(start = dg$start + 1, end = dg$end), width = len)
      v <- IRanges::viewSums(IRanges::Views(cov, start = starts, width = widths))
      sums[[gname]][[chrom]] <- S4Vectors::Rle(as.numeric(v))
    }
  }
  out <- list()
  for (gname in group_names) {
    if (!length(sums[[gname]])) next
    scale <- switch(normalization,
                    cpm_mark = 1e6 / n_frag[[gname]],
                    cpm_all = 1e6 / denom_all[[gname]],
                    per_cell = 1 / n_cells[[gname]])
    rles <- lapply(names(sums[[gname]]), function(chrom) {
      len <- chrom_len[[chrom]]
      v <- as.numeric(sums[[gname]][[chrom]])
      nb <- length(v)
      lens <- rep(bin_size, nb)
      lens[nb] <- len - bin_size * (nb - 1L)
      v <- v / lens * scale
      if (!is.null(blacklist)) v[.blacklist_bins(blacklist, chrom, bin_size, nb)] <- 0
      S4Vectors::Rle(values = v, lengths = as.integer(lens))
    })
    names(rles) <- names(sums[[gname]])
    file <- file.path(out_dir, paste0(.safe_name(gname), "__", .safe_name(mark), ".bw"))
    tryCatch(
      rtracklayer::export.bw(IRanges::RleList(rles, compress = FALSE), con = file),
      error = function(e) {
        stop("could not write ", file, ": ", conditionMessage(e),
             if (.Platform$OS.type == "windows") {
               " (rtracklayer's bigWig support does not work on Windows)"
             }, call. = FALSE)
      })
    out[[gname]] <- data.frame(group = gname, mark = mark, file = file,
                               n_cells = unname(n_cells[[gname]]),
                               n_fragments = unname(n_frag[[gname]]), scale = scale,
                               stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# Bins overlapping the blacklist regions of one chromosome.
.blacklist_bins <- function(blacklist, chrom, bin_size, n_bins) {
  b <- blacklist[as.character(GenomicRanges::seqnames(blacklist)) == chrom]
  if (!length(b)) return(integer(0))
  s <- (GenomicRanges::start(b) - 1L) %/% bin_size + 1L
  e <- (GenomicRanges::end(b) - 1L) %/% bin_size + 1L
  idx <- unique(unlist(mapply(seq.int, s, e, SIMPLIFY = FALSE)))
  idx[idx >= 1L & idx <= n_bins]
}
