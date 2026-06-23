ldet <- ldet_cpp;

ldet_original <- function(X) {
  if (length(X) == 1) {
    log(X)
  } else {
    as.numeric(determinant(X, logarithm=TRUE)$modulus);
  }
}
