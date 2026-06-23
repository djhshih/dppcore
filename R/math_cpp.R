#' Log determinant via Rcpp
#'
#' @param X Numeric matrix.
#' @return Numeric scalar log-determinant.
ldet_cpp <- function(X) {
  ldet_cpp_impl(X)
}
