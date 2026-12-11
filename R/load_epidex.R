#' Load epidex output into a Seurat object
#'
#' Reads the pipeline's h5mu file (all marks, all samples) and the cell
#' whitelist with rhdf5, without Python, and returns one Seurat object with one
#' Signac `ChromatinAssay` per mark. With `stats = TRUE` it also adds per-cell
#' statistics from epidex's statistics files.
#'
#' **Folders moved by `move_results.sh`.** That script moves the bin-size
#' dependent outputs (matrices, whitelist, `statistics/cells/`, ...) and leaves
#' `statistics/*.readstats.csv`, the BAMs and the fragment files in the original
#' folder. It writes `MOVED.txt` with a `from:` line naming that folder. When
#' `outdir` holds `MOVED.txt`, the read statistics are looked up in the folder it
#' names, which is also stored for [sepi_add_epidex_fragments()]. `readstats`
#' and `source_dir` override it (needed when the original folder was renamed or
#' moved again).
#'
#' **Statistics added with `stats = TRUE`**, as metadata columns:
#' - `frac_blacklisted_<mark>`: share of the cell's reads of that mark that fell
#'   in blacklisted regions (`statistics/cells/<genome>/*.cell_counts.tsv.gz`).
#' - `dup_rate`: 1 - unique / valid reads, summed over the cell's rows of
#'   `statistics/*.readstats.csv`.
#' - `homotone_frac`: share of valid reads whose two ends carry the same mark.
#' - `well`: the cell's well (`"mixed"` if it has several).
#'
#' @param outdir The pipeline's output folder, or the destination of
#'   `move_results.sh`.
#' @param genome `genome.name` in the pipeline's configuration (e.g. `"hg38"`).
#' @param experiment The experiment name (e.g. `"SCMID-Zwart001"`).
#' @param mode `"all"` or `"homotone"`, as in the file names.
#' @param marks Marks to load; `NULL` for all marks in the h5mu.
#' @param cells `"whitelist"` (the pipeline's cell call), `"all"` (every barcode,
#'   large) or a character vector of cell names.
#' @param min_counts With `cells = "all"`: keep the barcodes whose counts summed
#'   over the loaded marks reach this number. Barcodes are chosen from the
#'   `cell_counts` table when present, before the matrices are read. Useful to
#'   see the whole background peak below the whitelist cutoff.
#' @param exclude_samples Samples whose cells are dropped before the matrices are
#'   read (e.g. `"toRemove"`).
#' @param drop_contigs Regular expression; bins on matching contigs are dropped
#'   (see [sepi_create()]). `NULL` keeps every contig.
#' @param stats Add the per-cell statistics described above.
#' @param source_dir The original output folder, holding `statistics/*.readstats.csv`
#'   and the fragment files. `NULL`: from `MOVED.txt`, otherwise `outdir`.
#' @param readstats Path of the `readstats.csv` file; overrides the lookup.
#' @param n_cores Number of marks read in parallel (forked processes; each holds
#'   one mark's matrix in memory).
#' @param BPPARAM A BiocParallel parameter object; overrides `n_cores`.
#' @param verbose Report progress.
#' @return A Seurat object with `sample` and `experiment` metadata columns, and
#'   the folders, genome, experiment, mode, bin size and marks in
#'   `sepi_misc(object, "epidex")`.
#' @examples
#' dir <- file.path(tempdir(), "sim_load")
#' sim <- sepi_simulate(n_barcodes = 300, outdir = dir, verbose = FALSE)
#' obj <- sepi_load_epidex(dir, genome = "toy", experiment = "SIM001")
#' head(obj[[]])
#' @export
sepi_load_epidex <- function(outdir, genome, experiment, mode = "all", marks = NULL,
                             cells = "whitelist", min_counts = NULL, exclude_samples = NULL,
                             drop_contigs = "_", stats = TRUE, source_dir = NULL,
                             readstats = NULL, n_cores = 1, BPPARAM = NULL, verbose = TRUE) {
  outdir <- normalizePath(outdir, mustWork = TRUE, winslash = "/")
  src <- .epidex_source_dir(outdir, source_dir, verbose = verbose)
  h5mu <- .epidex_files(outdir, genome, experiment, mode)$h5mu
  if (!file.exists(h5mu)) stop("no h5mu at ", h5mu, call. = FALSE)

  available <- .h5mu_marks(h5mu)
  if (is.null(marks)) {
    marks <- available
  } else {
    unknown <- setdiff(marks, available)
    if (length(unknown)) {
      stop("not in ", basename(h5mu), ": ", paste(unknown, collapse = ", "),
           " (available: ", paste(available, collapse = ", "), ")", call. = FALSE)
    }
  }

  need_cc <- isTRUE(stats) || (identical(cells, "all") && !is.null(min_counts))
  cell_counts <- if (need_cc) .read_cell_counts(outdir, src, genome, verbose = verbose) else NULL

  if (identical(cells, "whitelist")) {
    cells <- .epidex_whitelist(outdir, src, genome, experiment)
  } else if (identical(cells, "all")) {
    if (!is.null(min_counts) && !is.null(cell_counts)) {
      mc <- cell_counts[cell_counts$placement == "matrix" & cell_counts$epitope %in% marks, ]
      tot <- rowsum(as.numeric(mc$count), mc$cell)[, 1]
      cells <- names(tot)[tot >= min_counts]
    } else {
      cells <- unique(unlist(lapply(marks, function(m) .h5_index(h5mu, paste0("mod/", m, "/obs")))))
      if (!is.null(min_counts)) {
        tot <- .h5mu_totals(h5mu, marks)
        cells <- cells[!is.na(tot[cells]) & tot[cells] >= min_counts]
      }
    }
  } else {
    cells <- unique(as.character(cells))
  }
  if (!is.null(exclude_samples)) {
    drop <- .field(cells, 2) %in% exclude_samples
    .msg(verbose, "Excluding ", sum(drop), " cells of sample(s) ",
         paste(exclude_samples, collapse = ", "))
    cells <- cells[!drop]
  }
  if (!length(cells)) stop("no cells left to load.", call. = FALSE)
  .msg(verbose, length(cells), " cells, ", length(marks), " marks")

  counts <- .par_lapply(marks, .read_mark_padded, h5mu = h5mu, cells = cells,
                        n_cores = n_cores, BPPARAM = BPPARAM)
  names(counts) <- marks
  obj <- sepi_create(counts, sample = NULL, project = experiment, drop_contigs = drop_contigs,
                     verbose = verbose)
  rm(counts)
  obj$experiment <- .field(colnames(obj), 1)

  rs_path <- NA_character_
  if (isTRUE(stats)) {
    rs_path <- .find_readstats(src, genome, readstats, verbose = verbose)
    if (!is.na(rs_path)) .msg(verbose, "Read statistics from ", rs_path)
    st <- .epidex_cell_stats(cell_counts, .read_readstats(rs_path), experiment,
                             colnames(obj), marks)
    if (ncol(st)) obj <- SeuratObject::AddMetaData(obj, st)
  }

  bin_size <- tryCatch(as.integer(rhdf5::h5read(h5mu, paste0("mod/", marks[1], "/uns/bin_size"))),
                       error = function(e) NA_integer_)
  # epidex's h5mu may lack uns/bin_size (its h5ad files have it): use the width of the bins
  if (length(bin_size) != 1L || is.na(bin_size)) bin_size <- .bin_size(obj, marks[1])
  obj <- .update_misc(obj, "epidex", list(outdir = outdir, source_dir = src, genome = genome,
                                          experiment = experiment, mode = mode,
                                          bin_size = bin_size, marks = marks, h5mu = h5mu,
                                          readstats = rs_path))
  .msg(verbose, "Bin size ", bin_size, "; fragments from ",
       if (is.na(src)) "(unknown: give 'outdir' to sepi_add_epidex_fragments())" else src)
  obj
}

.read_mark_padded <- function(mark, h5mu, cells) {
  .pad_cells(sepi_read_epidex_matrix(h5mu, paste0("mod/", mark))$counts, cells)
}
