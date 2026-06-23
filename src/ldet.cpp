#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]

double log_det_spd(const mat& S) {
  mat U;
  bool ok = chol(U, S);
  if (!ok) stop("Cholesky decomposition failed");
  return 2.0 * sum(log(U.diag()));
}

// [[Rcpp::export]]
double ldet_cpp_impl(const arma::mat& X) {
  if (X.n_elem == 1) return std::log(X(0,0));
  return log_det_spd(X);
}
