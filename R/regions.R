## Region names, chromosome naming styles and region inputs ------------------

# Region strings to GRanges. Two forms are accepted:
#   "chrom:start-end"  epidex / AnnData bins, 0-based start (converted to 1-based)
#   "chrom-start-end"  Signac feature names, 1-based start
.strings_to_granges <- function(x) {
  x <- as.character(x)
  n <- length(x)
  chr <- character(n)
  st <- integer(n)
  en <- integer(n)
  colon <- grepl("^.+:[0-9]+-[0-9]+$", x)
  if (any(colon)) {
    m <- regmatches(x[colon], regexec("^(.+):([0-9]+)-([0-9]+)$", x[colon]))
    chr[colon] <- vapply(m, `[`, "", 2)
    st[colon] <- as.integer(vapply(m, `[`, "", 3)) + 1L
    en[colon] <- as.integer(vapply(m, `[`, "", 4))
  }
  dash <- !colon
  if (any(dash)) {
    m <- regmatches(x[dash], regexec("^(.+)-([0-9]+)-([0-9]+)$", x[dash]))
    bad <- lengths(m) != 4L
    if (any(bad)) {
      stop("unexpected region names, e.g. '", x[dash][bad][1],
           "' (expected 'chrom:start-end' or 'chrom-start-end').", call. = FALSE)
    }
    chr[dash] <- vapply(m, `[`, "", 2)
    st[dash] <- as.integer(vapply(m, `[`, "", 3))
    en[dash] <- as.integer(vapply(m, `[`, "", 4))
  }
  GenomicRanges::GRanges(seqnames = chr, ranges = IRanges::IRanges(start = st, end = en))
}

# Chromosome of Signac feature names "chrom-start-end".
.feature_chrom <- function(x) sub("-[0-9]+-[0-9]+$", "", as.character(x))


## Chromosome naming styles ------------------------------------------------

# "UCSC" (chr1, chrM) or "Ensembl" (1, MT), decided by the majority of names.
.chr_style <- function(x) {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(NA_character_)
  if (mean(startsWith(x, "chr")) >= 0.5) "UCSC" else "Ensembl"
}

.convert_seqnames <- function(x, style) {
  x <- as.character(x)
  if (identical(style, "UCSC")) {
    out <- ifelse(startsWith(x, "chr"), x, paste0("chr", x))
    out[out == "chrMT"] <- "chrM"
  } else {
    out <- sub("^chr", "", x)
    out[out == "M"] <- "MT"
  }
  out
}

# Puts chromosome names x (one per region) in the style of `target` (the
# object's chromosomes), with a message when converted, a warning for names
# still unmatched and an error when nothing matches. Returns the converted
# names and which of them are in `target`.
.harmonize_seqnames <- function(x, target, what = "regions", verbose = TRUE) {
  x <- as.character(x)
  sx <- .chr_style(x)
  st <- .chr_style(target)
  if (!is.na(sx) && !is.na(st) && sx != st) {
    new <- .convert_seqnames(x, st)
    .msg(verbose, "Chromosome names of the ", what, " converted from ", sx,
         " style ('", x[1], "') to ", st, " style ('", new[1], "') to match the object.")
    x <- new
  }
  ok <- x %in% target
  if (!any(ok)) {
    stop("none of the chromosome names of the ", what, " match the object's (e.g. '",
         x[1], "' vs '", target[1], "').", call. = FALSE)
  }
  if (!all(ok)) {
    miss <- unique(x[!ok])
    warning(sum(!ok), " ", what, " on ", length(miss), " chromosome(s) not in the object ",
            "were dropped: ", paste(utils::head(miss, 10), collapse = ", "),
            if (length(miss) > 10) ", ..." else "", call. = FALSE)
  }
  list(names = x, keep = ok)
}

.harmonize_granges <- function(gr, target, what = "regions", verbose = TRUE) {
  h <- .harmonize_seqnames(as.character(GenomicRanges::seqnames(gr)), target, what, verbose)
  GenomicRanges::GRanges(seqnames = h$names[h$keep],
                         ranges = IRanges::IRanges(start = GenomicRanges::start(gr)[h$keep],
                                                   end = GenomicRanges::end(gr)[h$keep]))
}


## Region inputs -------------------------------------------------------------

# Chromosome sizes from a two-column file (chromosome, length) or a named vector.
.read_chrom_sizes <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.character(x) && length(x) == 1L && is.null(names(x))) {
    if (!file.exists(x)) stop("no chromosome sizes file at ", x, call. = FALSE)
    d <- as.data.frame(data.table::fread(x, header = FALSE, select = 1:2,
                                         colClasses = list(character = 1L)))
    return(stats::setNames(as.numeric(d[[2]]), d[[1]]))
  }
  if (is.numeric(x) && !is.null(names(x))) return(x)
  stop("'chrom_sizes' must be the path of a two-column file (chromosome, length) or a ",
       "named numeric vector.", call. = FALSE)
}

# Regions from a GRanges object or a BED file.
.read_regions <- function(x, what = "regions") {
  if (is.null(x)) return(NULL)
  if (methods::is(x, "GRanges")) return(x)
  if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) stop("no ", what, " file at ", x, call. = FALSE)
    return(rtracklayer::import(x, format = "BED"))
  }
  stop("'", what, "' must be a GRanges object or the path of a BED file.", call. = FALSE)
}

# Sums bins (rows of a bins x cells matrix) into coarser bins of new_size bp.
.rebin <- function(counts, new_size) {
  gr <- .strings_to_granges(rownames(counts))
  start0 <- GenomicRanges::start(gr) - 1L
  chrom <- as.character(GenomicRanges::seqnames(gr))
  key <- paste0(chrom, "-", (start0 %/% new_size) * new_size + 1L, "-",
                (start0 %/% new_size + 1L) * new_size)
  f <- factor(key, levels = unique(key))
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                              dims = c(length(f), nlevels(f)),
                              dimnames = list(NULL, levels(f)))
  Matrix::t(ind) %*% counts
}
