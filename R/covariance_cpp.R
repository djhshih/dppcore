#' Extract optional tau hyperparameter
#'
#' @param hparams Hyperparameter list.
#' @return The tau value or NULL.
.get_tau_arg <- function(hparams) {
  if (!is.null(hparams$tau)) hparams$tau else NULL
}

#' Covariance matrix over rows via Rcpp
#'
#' @param X Numeric matrix.
#' @param hparams Hyperparameter list containing rho and optionally tau.
#' @return Numeric covariance matrix.
cov_matrix_rows_cpp <- function(X, hparams) {
  cov_matrix_rows_cpp_impl(X, hparams$rho, .get_tau_arg(hparams))
}

#' Covariance matrix over columns via Rcpp
#'
#' @param X Numeric matrix.
#' @param hparams Hyperparameter list containing rho and optionally tau.
#' @return Numeric covariance matrix.
cov_matrix_cols_cpp <- function(X, hparams) {
  cov_matrix_cols_cpp_impl(X, hparams$rho, .get_tau_arg(hparams))
}

#' Covariance of one row vector against matrix rows via Rcpp
#'
#' @param rvec Numeric row vector.
#' @param mat Numeric matrix.
#' @param hparams Hyperparameter list containing rho and optionally tau.
#' @return 1 x nrow(mat) matrix.
cov_f_rvec_mat_cpp <- function(rvec, mat, hparams) {
  matrix(cov_f_rvec_mat_cpp_impl(rvec, mat, hparams$rho, .get_tau_arg(hparams)), nrow = 1)
}

#' Covariance of one column vector against matrix columns via Rcpp
#'
#' @param cvec Numeric column vector.
#' @param mat Numeric matrix.
#' @param hparams Hyperparameter list containing rho and optionally tau.
#' @return 1 x ncol(mat) matrix.
cov_f_cvec_mat_cpp <- function(cvec, mat, hparams) {
  matrix(cov_f_cvec_mat_cpp_impl(cvec, mat, hparams$rho, .get_tau_arg(hparams)), nrow = 1)
}
