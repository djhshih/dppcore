.get_tau_arg <- function(hparams) {
  if (!is.null(hparams$tau)) hparams$tau else NULL
}

cov_matrix_rows_cpp <- function(X, hparams) {
  cov_matrix_rows_cpp_impl(X, hparams$rho, .get_tau_arg(hparams))
}

cov_matrix_cols_cpp <- function(X, hparams) {
  cov_matrix_cols_cpp_impl(X, hparams$rho, .get_tau_arg(hparams))
}

cov_f_rvec_mat_cpp <- function(rvec, mat, hparams) {
  matrix(cov_f_rvec_mat_cpp_impl(rvec, mat, hparams$rho, .get_tau_arg(hparams)), nrow = 1)
}

cov_f_cvec_mat_cpp <- function(cvec, mat, hparams) {
  matrix(cov_f_cvec_mat_cpp_impl(cvec, mat, hparams$rho, .get_tau_arg(hparams)), nrow = 1)
}
