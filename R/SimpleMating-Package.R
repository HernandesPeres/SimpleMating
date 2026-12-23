#' @keywords internal
#' @useDynLib SimpleMating, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"

# Unload the compiled code (C++) when the package is unloaded, e.g. by
# detach(unload = TRUE) or when the package is reinstalled. Otherwise the
# old library stays in memory and a new version of the R code would be used
# with the old C++ code in the same R session.
.onUnload <- function(libpath) {
  library.dynam.unload("SimpleMating", libpath)
}
