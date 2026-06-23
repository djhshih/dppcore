ldet <- function(X) {
  ldet_cpp_impl(X)
}

ldet_original <- function(X) {
  if (length(X) == 1) {
    log(X)
  } else {
    as.numeric(determinant(X, logarithm=TRUE)$modulus);
  }
}
