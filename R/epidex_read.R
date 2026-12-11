## Reading epidex output: AnnData/MuData with rhdf5, file layout, statistics --

# rhdf5 reads HDF5 booleans (as Python writes them) as a FALSE/TRUE factor.
.as_r_vector <- function(x) {
  if (is.factor(x) && all(levels(x) %in% c("FALSE", "TRUE"))) {
    return(as.character(x) == "TRUE")
  }
  as.vector(x)
}

# A string attribute as a plain character vector: h5py writes scalars, rhdf5
# reads arrays back with a dim attribute, which breaks identical().
.h5_attr <- function(attrs, name) {
  x <- attrs[[name]]
  if (is.null(x)) NULL else as.character(as.vector(x))
}

.h5_index <- function(file, path) {
  a <- rhdf5::h5readAttributes(file, path)
  as.character(rhdf5::h5read(file, paste0(path, "/", .h5_attr(a, "_index"))))
}

# obs or var of an AnnData: a data.frame with the index as row names.
.read_h5_df <- function(file, path) {
  a <- rhdf5::h5readAttributes(file, path)
  df <- data.frame(row.names = .h5_index(file, path))
  for (col in .h5_attr(a, "column-order")) {
    p <- paste0(path, "/", col)
    enc <- .h5_attr(rhdf5::h5readAttributes(file, p), "encoding-type")
    if (identical(enc, "categorical")) {
      codes <- as.integer(rhdf5::h5read(file, paste0(p, "/codes")))
      lvls <- as.character(rhdf5::h5read(file, paste0(p, "/categories")))
      v <- rep(NA_character_, length(codes))
      v[codes >= 0] <- lvls[codes[codes >= 0] + 1L]   # code -1 = missing
      v <- factor(v, levels = lvls)
    } else if (!is.null(enc) && startsWith(enc, "nullable-")) {
      v <- .as_r_vector(rhdf5::h5read(file, paste0(p, "/values")))
      v[.as_r_vector(rhdf5::h5read(file, paste0(p, "/mask"))) %in% TRUE] <- NA
    } else {
      v <- .as_r_vector(rhdf5::h5read(file, p))
    }
    df[[col]] <- v
  }
  df
}


#' Read one count matrix of an AnnData or MuData file
#'
#' Reads one `.h5ad` file, or one modality of an `.h5mu` file, with rhdf5 (no
#' Python needed).
#'
#' @param file Path of the `.h5ad` or `.h5mu` file.
#' @param path `""` for an `.h5ad` file; `"mod/<mark>"` for one modality of an
#'   `.h5mu` file.
#' @return A list: `counts` (bins x cells `dgCMatrix`), `obs` (cell table) and
#'   `var` (bin table), with the AnnData indexes as names.
#' @examples
#' dir <- file.path(tempdir(), "sim_read")
#' sim <- sepi_simulate(n_barcodes = 300, outdir = dir, verbose = FALSE)
#' h5mu <- file.path(dir, "outs", "toy", "h5mu", "SIM001__all.h5mu")
#' x <- sepi_read_epidex_matrix(h5mu, "mod/H3K27ac")
#' dim(x$counts)
#' @export
sepi_read_epidex_matrix <- function(file, path = "") {
  if (!file.exists(file)) stop("no file at ", file, call. = FALSE)
  g <- function(x) if (nzchar(path)) paste0(path, "/", x) else x
  obs <- .read_h5_df(file, g("obs"))
  var <- .read_h5_df(file, g("var"))
  rd <- function(x) {
    as.vector(rhdf5::h5read(file, g(paste0("X/", x)), bit64conversion = "double"))
  }
  x <- as.numeric(rd("data"))
  i <- as.integer(rd("indices"))
  p <- as.integer(rd("indptr"))
  encoding <- .h5_attr(rhdf5::h5readAttributes(file, g("X")), "encoding-type")
  if (identical(encoding, "csr_matrix")) {
    # A CSR cells x bins matrix is a CSC bins x cells one: read it as such.
    counts <- Matrix::sparseMatrix(i = i + 1L, p = p, x = x,
                                   dims = c(nrow(var), nrow(obs)),
                                   dimnames = list(rownames(var), rownames(obs)))
  } else if (identical(encoding, "csc_matrix")) {
    counts <- Matrix::t(Matrix::sparseMatrix(i = i + 1L, p = p, x = x,
                                             dims = c(nrow(obs), nrow(var)),
                                             dimnames = list(rownames(obs), rownames(var))))
  } else {
    stop("unexpected matrix encoding in ", file, ": ", encoding, call. = FALSE)
  }
  list(counts = counts, obs = obs, var = var)
}

# The marks in an .h5mu, in the file's own order.
.h5mu_marks <- function(h5mu) {
  marks <- .h5_attr(rhdf5::h5readAttributes(h5mu, "mod"), "mod-order")
  if (is.null(marks)) {
    listing <- rhdf5::h5ls(h5mu, recursive = 2)
    marks <- listing$name[listing$group == "/mod" & listing$otype == "H5I_GROUP"]
  }
  as.character(marks)
}

# Counts per barcode summed over marks, read mark by mark (bounded memory).
.h5mu_totals <- function(h5mu, marks) {
  tot <- numeric(0)
  for (m in marks) {
    x <- Matrix::colSums(sepi_read_epidex_matrix(h5mu, paste0("mod/", m))$counts)
    new <- setdiff(names(x), names(tot))
    tot[new] <- 0
    tot[names(x)] <- tot[names(x)] + x
  }
  tot
}

# Cells as the columns of a sparse matrix: zero columns for cells without
# counts, columns not in `cells` dropped, columns in the order of `cells`.
.pad_cells <- function(counts, cells) {
  missing <- setdiff(cells, colnames(counts))
  if (length(missing)) {
    empty <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                  dims = c(nrow(counts), length(missing)),
                                  dimnames = list(rownames(counts), missing))
    counts <- cbind(counts, empty)
  }
  counts[, cells, drop = FALSE]
}

# Any matrix to a dgCMatrix.
.as_dgc <- function(x) {
  if (inherits(x, "dgCMatrix")) return(x)
  if (!methods::is(x, "Matrix")) x <- Matrix::Matrix(as.matrix(x), sparse = TRUE)
  methods::as(methods::as(methods::as(x, "dMatrix"), "generalMatrix"), "CsparseMatrix")
}


# fread for plain or gzipped files without the R.utils package: fread hands
# .gz files to R.utils, so they are read through a base-R gzfile connection
# (which also reads bgzipped files) and parsed from text.
.fread_file <- function(path, ...) {
  if (grepl("\\.(gz|bgz)$", path, ignore.case = TRUE)) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)
    lines <- readLines(con)
    if (!length(lines)) return(data.table::data.table())
    return(data.table::fread(text = lines, ...))
  }
  data.table::fread(path, ...)
}

## epidex output layout ------------------------------------------------------

.epidex_files <- function(outdir, genome, experiment, mode = "all") {
  outs <- file.path(outdir, "outs", genome)
  list(
    h5mu      = file.path(outs, "h5mu", sprintf("%s__%s.h5mu", experiment, mode)),
    cells     = file.path(outs, "cells", sprintf("%s.epi.cells.txt", experiment)),
    fragments = file.path(outs, "fragments")
  )
}

# The original output folder: `source_dir` when given, otherwise the 'from:'
# line of MOVED.txt (written by move_results.sh), otherwise outdir itself.
# NA when MOVED.txt names a folder that no longer exists.
.epidex_source_dir <- function(outdir, source_dir = NULL, verbose = TRUE) {
  if (!is.null(source_dir)) return(normalizePath(source_dir, mustWork = TRUE, winslash = "/"))
  moved <- file.path(outdir, "MOVED.txt")
  if (!file.exists(moved)) return(outdir)
  lines <- readLines(moved, warn = FALSE)
  from <- grep("^from:", lines, value = TRUE)
  if (!length(from)) return(outdir)
  from <- trimws(sub("^from:", "", from[1]))
  if (nzchar(from) && dir.exists(from)) {
    .msg(verbose, "MOVED.txt: the original output folder is ", from)
    return(normalizePath(from, winslash = "/"))
  }
  message("MOVED.txt names ", from, " as the original output folder, but it no longer ",
          "exists. Give 'readstats =' (and 'source_dir =' for the fragment files) to use them.")
  NA_character_
}

# The first existing file among the candidates in outdir, then source_dir.
.first_existing <- function(paths) {
  paths <- paths[!is.na(paths)]
  hit <- paths[file.exists(paths)]
  if (length(hit)) hit[1] else NA_character_
}

.epidex_whitelist <- function(outdir, source_dir, genome, experiment) {
  rel <- file.path("outs", genome, "cells", sprintf("%s.epi.cells.txt", experiment))
  path <- .first_existing(c(file.path(outdir, rel),
                            if (!is.na(source_dir)) file.path(source_dir, rel)))
  if (is.na(path)) stop("no cell whitelist at ", file.path(outdir, rel), call. = FALSE)
  cells <- readLines(path, warn = FALSE)
  cells[nzchar(cells)]
}

.read_cell_counts <- function(outdir, source_dir, genome, verbose = TRUE) {
  rel <- file.path("statistics", "cells", genome)
  dirs <- c(outdir, if (!is.na(source_dir)) source_dir)
  files <- character(0)
  for (d in dirs) {
    files <- Sys.glob(file.path(d, rel, "*.cell_counts.tsv.gz"))
    if (length(files)) break
  }
  if (!length(files)) {
    .msg(verbose, "No cell_counts.tsv.gz in ", file.path(outdir, rel), ": no blacklisted fractions.")
    return(NULL)
  }
  .msg(verbose, "Cell counts from ", dirname(files[1]))
  tabs <- lapply(files, function(f) {
    as.data.frame(.fread_file(f, colClasses = list(character = c("cell", "sample",
                                                                        "epitope", "placement"))))
  })
  do.call(rbind, tabs)
}

.find_readstats <- function(source_dir, genome, readstats = NULL, verbose = TRUE) {
  if (!is.null(readstats)) {
    if (!file.exists(readstats)) stop("no readstats file at ", readstats, call. = FALSE)
    return(normalizePath(readstats, winslash = "/"))
  }
  if (is.na(source_dir)) return(NA_character_)
  files <- Sys.glob(file.path(source_dir, "statistics", "*.readstats.csv"))
  if (!length(files)) {
    .msg(verbose, "No readstats.csv in ", file.path(source_dir, "statistics"),
         ": no duplication rate, homotone fraction or well.")
    return(NA_character_)
  }
  if (length(files) > 1L) {
    pref <- files[grepl(paste0("__gDNA__", genome, "\\.readstats\\.csv$"), files)]
    if (length(pref)) files <- pref
    if (length(files) > 1L) {
      message("Several readstats files: using ", basename(files[1]),
              " (give 'readstats =' to choose).")
    }
  }
  files[1]
}

.read_readstats <- function(path) {
  if (is.na(path)) return(NULL)
  as.data.frame(.fread_file(path, colClasses = list(character = c("sample", "barcode", "well",
                                                                         "epitope1", "epitope2"))))
}

# Per-cell statistics from epidex's cell_counts table (cell, sample, epitope,
# placement, count) and readstats table (sample, barcode, well, epitope1,
# epitope2, total_reads, mapped_reads, valid_reads, unique_reads).
.epidex_cell_stats <- function(cell_counts, readstats, experiment, cells, marks) {
  out <- data.frame(row.names = cells)
  fill <- function(x, default) {
    y <- stats::setNames(rep(default, length(cells)), cells)
    if (length(x)) y[names(x)] <- x
    y
  }
  if (!is.null(cell_counts) && nrow(cell_counts)) {
    cc <- cell_counts[cell_counts$cell %in% cells, , drop = FALSE]
    for (m in marks) {
      sel <- cc$epitope == m
      blk <- sel & cc$placement == "blacklisted"
      tot <- fill(rowsum(as.numeric(cc$count[sel]), cc$cell[sel])[, 1], 0)
      bl <- fill(rowsum(as.numeric(cc$count[blk]), cc$cell[blk])[, 1], 0)
      out[[paste0("frac_blacklisted_", m)]] <- unname(ifelse(tot > 0, bl / tot, NA_real_))
    }
  }
  if (!is.null(readstats) && nrow(readstats)) {
    rs <- readstats
    rs$cell <- paste(experiment, rs$sample, rs$barcode, sep = "|")
    rs <- rs[rs$cell %in% cells, , drop = FALSE]
    if (nrow(rs)) {
      valid <- as.numeric(rs$valid_reads)
      v <- fill(rowsum(valid, rs$cell)[, 1], NA_real_)
      u <- fill(rowsum(as.numeric(rs$unique_reads), rs$cell)[, 1], NA_real_)
      h <- fill(rowsum(valid * (rs$epitope1 == rs$epitope2), rs$cell)[, 1], NA_real_)
      ok <- !is.na(v) & v > 0
      out$dup_rate <- unname(ifelse(ok, 1 - u / v, NA_real_))
      out$homotone_frac <- unname(ifelse(ok, h / v, NA_real_))
      wl <- tapply(rs$well, rs$cell, function(w) {
        w <- unique(w)
        if (length(w) == 1L) w else "mixed"
      })
      out$well <- unname(fill(stats::setNames(as.character(wl), names(wl)), NA_character_))
    }
  }
  out
}
