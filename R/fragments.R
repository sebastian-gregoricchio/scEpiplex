## Fragment files ---------------------------------------------------------------

# Writes the .tbi index Signac needs when it is missing.
.ensure_tabix <- function(path, make_index = TRUE, verbose = TRUE) {
  if (file.exists(paste0(path, ".tbi"))) return(invisible(path))
  if (!make_index) {
    stop("no .tbi index for ", path, ": run 'tabix -p bed' on it, or use make_index = TRUE.",
         call. = FALSE)
  }
  .msg(verbose, "  indexing ", basename(path))
  Rsamtools::indexTabix(path, format = "bed")
  invisible(path)
}

# Attaches fragment files (named list mark -> paths) to the marks' assays; the
# cell barcodes in the files must be the object's cell names.
.attach_fragments <- function(object, fragments, verbose = TRUE) {
  marks <- .resolve_marks(object, names(fragments))
  default_assay <- SeuratObject::DefaultAssay(object)
  cells <- colnames(object)
  for (m in marks) {
    frags <- lapply(fragments[[m]], function(f) {
      .ensure_tabix(f, make_index = TRUE, verbose = verbose)
      .check_fragment_style(f, object, m, verbose)
      Signac::CreateFragmentObject(path = f, cells = stats::setNames(cells, cells),
                                   validate.fragments = FALSE, verbose = FALSE)
    })
    SeuratObject::DefaultAssay(object) <- m
    Signac::Fragments(object) <- NULL
    Signac::Fragments(object) <- frags
  }
  SeuratObject::DefaultAssay(object) <- default_assay
  object
}

# Message when the fragment file and the object name chromosomes differly
# (the bigwig export converts the names; Signac's plotting functions do not).
.check_fragment_style <- function(path, object, mark, verbose) {
  file_style <- .chr_style(Rsamtools::seqnamesTabix(Rsamtools::TabixFile(path)))
  obj_style <- .chr_style(.feature_chrom(rownames(object[[mark]])))
  if (!is.na(file_style) && !is.na(obj_style) && file_style != obj_style) {
    .msg(verbose, "  ", basename(path), " uses ", file_style, " chromosome names, the object ",
         obj_style, ": sepi_export_bigwigs() converts them, Signac's CoveragePlot() does not.")
  }
  invisible()
}


#' Attach epidex fragment files to the marks' assays
#'
#' Attaches each mark's fragment files to its assay, one Signac `Fragment`
#' object per file. Works with `split_outputs: true` (one file per sample and
#' mark, `<experiment>__<sample>__<mark>__<mode>.fragments.tsv.gz`) and `false`
#' (one file per mark, `<experiment>__<mark>__<mode>.fragments.tsv.gz`). Calling
#' it again replaces the files instead of adding them twice.
#'
#' Signac needs a `.tbi` index next to each file; epidex writes `.csi` unless
#' `fragment_index` is `tbi`. `make_index = TRUE` writes the missing `.tbi`
#' files.
#'
#' @param object A Seurat object made by [sepi_load_epidex()].
#' @param outdir The output folder holding `outs/<genome>/fragments/`. `NULL`
#'   uses the original output folder found at loading: for a folder moved by
#'   `move_results.sh` that is the folder named in `MOVED.txt`, since the
#'   fragment files are not moved.
#' @param genome,experiment,mode As in the pipeline's configuration; `NULL`
#'   takes the values used at loading.
#' @param marks Marks to attach; `NULL` for all.
#' @param make_index Write missing `.tbi` indexes with `Rsamtools::indexTabix()`.
#' @param verbose Report progress.
#' @return The object with fragment files attached.
#' @examples
#' dir <- file.path(tempdir(), "sim_frag")
#' sim <- sepi_simulate(n_barcodes = 300, outdir = dir, verbose = FALSE)
#' sim <- sepi_add_epidex_fragments(sim)
#' length(Signac::Fragments(sim[["H3K27ac"]]))
#' @export
sepi_add_epidex_fragments <- function(object, outdir = NULL, genome = NULL, experiment = NULL,
                                      mode = NULL, marks = NULL, make_index = FALSE,
                                      verbose = TRUE) {
  .check_seurat(object)
  ep <- .get_misc(object)$epidex
  outdir <- outdir %||% ep$source_dir %||% ep$outdir
  genome <- genome %||% ep$genome
  experiment <- experiment %||% ep$experiment
  mode <- mode %||% ep$mode %||% "all"
  if (is.null(outdir) || is.na(outdir) || is.null(genome) || is.null(experiment)) {
    stop("give 'outdir', 'genome' and 'experiment' (they were not recorded at loading).",
         call. = FALSE)
  }
  marks <- .resolve_marks(object, marks)
  frag_dir <- .epidex_files(outdir, genome, experiment, mode)$fragments
  sample <- object$sample %||% .field(colnames(object), 2)
  default_assay <- SeuratObject::DefaultAssay(object)

  for (m in marks) {
    tail <- sprintf("__%s__%s.fragments.tsv.gz", m, mode)
    merged <- file.path(frag_dir, paste0(experiment, tail))
    files <- if (file.exists(merged)) merged else
      Sys.glob(file.path(frag_dir, paste0(experiment, "__*", tail)))
    if (!length(files)) {
      warning("no fragment files for ", m, " in ", frag_dir, call. = FALSE)
      next
    }
    frags <- list()
    for (f in files) {
      .ensure_tabix(f, make_index = make_index, verbose = verbose)
      if (identical(f, merged)) {
        keep <- colnames(object)
      } else {
        base <- basename(f)
        smp <- substring(base, nchar(experiment) + 3L, nchar(base) - nchar(tail))
        keep <- colnames(object)[sample == smp]
      }
      if (!length(keep)) next
      frags[[length(frags) + 1L]] <- Signac::CreateFragmentObject(
        path = f, cells = stats::setNames(keep, keep),
        validate.fragments = FALSE, verbose = FALSE)
    }
    SeuratObject::DefaultAssay(object) <- m
    Signac::Fragments(object) <- NULL
    if (length(frags)) Signac::Fragments(object) <- frags
    .msg(verbose, "  ", m, ": ", length(frags), " fragment file(s)")
  }
  SeuratObject::DefaultAssay(object) <- default_assay
  object
}


# Paths of a mark's fragment files and, per file, the map from the barcodes in
# the file to the object's cell names. NULL when no file is attached.
.fragment_info <- function(object, mark) {
  frags <- Signac::Fragments(object[[mark]])
  if (!length(frags)) return(NULL)
  lapply(frags, function(f) {
    cells <- Signac::GetFragmentData(f, slot = "cells")
    list(path = Signac::GetFragmentData(f, slot = "path"),
         map = stats::setNames(names(cells), unname(cells)))
  })
}

# Fragments of one chromosome from a tabix-indexed file: start (0-based), end,
# cell barcode. NULL when the chromosome has none.
.read_fragments_chrom <- function(path, chrom) {
  tf <- Rsamtools::TabixFile(path)
  if (!chrom %in% Rsamtools::seqnamesTabix(tf)) return(NULL)
  param <- GenomicRanges::GRanges(chrom, IRanges::IRanges(1L, 536870912L))
  lines <- Rsamtools::scanTabix(tf, param = param)[[1]]
  if (!length(lines)) return(NULL)
  d <- data.table::fread(text = lines, sep = "\t", header = FALSE, select = 1:4,
                         colClasses = list(character = c(1L, 4L), numeric = c(2L, 3L)))
  data.frame(start = as.numeric(d[[2]]), end = as.numeric(d[[3]]), cell = as.character(d[[4]]),
             stringsAsFactors = FALSE)
}
