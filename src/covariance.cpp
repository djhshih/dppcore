#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]

inline double quality_scalar(const rowvec& x, double tau, bool use_tau) {
  if (!use_tau) return 1.0;
  int D = x.n_elem;
  return std::pow(2.0 * M_PI, -0.5 * D) * std::pow(tau, 0.5 * D) * std::exp(-0.5 * tau * dot(x, x));
}

inline double similarity_scalar(const rowvec& x, const rowvec& y, double rho) {
  rowvec d = x - y;
  return std::exp(-0.5 * rho * dot(d, d));
}

inline double covariance_scalar(const rowvec& x, const rowvec& y, double rho, double tau, bool use_tau) {
  return quality_scalar(x, tau, use_tau) * similarity_scalar(x, y, rho) * quality_scalar(y, tau, use_tau);
}

// [[Rcpp::export]]
arma::mat cov_matrix_rows_cpp_impl(const arma::mat& X, double rho, Nullable<double> tau_ = R_NilValue) {
  int K = X.n_rows;
  arma::mat C(K, K, fill::ones);
  bool use_tau = tau_.isNotNull();
  double tau = use_tau ? as<double>(tau_) : 0.0;
  for (int i = 0; i < K - 1; ++i) {
    rowvec xi = X.row(i);
    for (int j = i + 1; j < K; ++j) {
      double cij = covariance_scalar(xi, X.row(j), rho, tau, use_tau);
      C(i, j) = cij;
      C(j, i) = cij;
    }
  }
  return C;
}

// [[Rcpp::export]]
arma::mat cov_matrix_cols_cpp_impl(const arma::mat& X, double rho, Nullable<double> tau_ = R_NilValue) {
  int K = X.n_cols;
  arma::mat C(K, K, fill::ones);
  bool use_tau = tau_.isNotNull();
  double tau = use_tau ? as<double>(tau_) : 0.0;
  for (int i = 0; i < K - 1; ++i) {
    rowvec xi = X.col(i).t();
    for (int j = i + 1; j < K; ++j) {
      double cij = covariance_scalar(xi, X.col(j).t(), rho, tau, use_tau);
      C(i, j) = cij;
      C(j, i) = cij;
    }
  }
  return C;
}

// [[Rcpp::export]]
arma::rowvec cov_f_rvec_mat_cpp_impl(const arma::rowvec& rvec, const arma::mat& mat, double rho, Nullable<double> tau_ = R_NilValue) {
  int K = mat.n_rows;
  arma::rowvec out(K);
  bool use_tau = tau_.isNotNull();
  double tau = use_tau ? as<double>(tau_) : 0.0;
  for (int i = 0; i < K; ++i) {
    out(i) = covariance_scalar(rvec, mat.row(i), rho, tau, use_tau);
  }
  return out;
}

// [[Rcpp::export]]
arma::rowvec cov_f_cvec_mat_cpp_impl(const arma::colvec& cvec, const arma::mat& mat, double rho, Nullable<double> tau_ = R_NilValue) {
  int K = mat.n_cols;
  arma::rowvec out(K);
  bool use_tau = tau_.isNotNull();
  double tau = use_tau ? as<double>(tau_) : 0.0;
  rowvec rv = cvec.t();
  for (int i = 0; i < K; ++i) {
    out(i) = covariance_scalar(rv, mat.col(i).t(), rho, tau, use_tau);
  }
  return out;
}
