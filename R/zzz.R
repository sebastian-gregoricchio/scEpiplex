.onLoad <- function(libname, pkgname) {
  # Completion of plot names after `$` on sepi_plots objects (RStudio and the
  # console call utils:::.DollarNames). registerS3method works whether or not
  # utils exports the generic.
  registerS3method(".DollarNames", "sepi_plots", .sepi_dollar_names,
                   envir = asNamespace("utils"))
  invisible()
}

.sepi_dollar_names <- function(x, pattern = "") {
  grep(pattern, x@names, value = TRUE)
}
