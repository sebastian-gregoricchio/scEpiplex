# Names used in formulas (stats::aggregate) and in non-standard evaluation, so
# that R CMD check does not report them as "no visible binding for global
# variable". Plain top-level call, not roxygen: it does not touch NAMESPACE.

utils::globalVariables(c(
  "reproducibility", "recall", "coverage", "group", "mark", "bin_size", "n",
  "x", "y", "value"
))
