# Apply covariance function on all pairs of rows of X
# C[x, x] = 1  since x - x = 0
cov_matrix_rows <- function(X, hparams) {
  cov_matrix_rows_cpp(X, hparams)
}

# Covariance function for a row vector against each row of a matrix.
cov_f_rvec_mat <- function(rvec, mat, hparams) {
  cov_f_rvec_mat_cpp(rvec, mat, hparams)
}

# Apply covariance function on all pairs of columns of X
# C[x, x] = 1  since x - x = 0
cov_matrix_cols <- function(X, hparams) {
  cov_matrix_cols_cpp(X, hparams)
}

# Covariance function for a column vector against each column of a matrix.
cov_f_cvec_mat <- function(cvec, mat, hparams) {
  cov_f_cvec_mat_cpp(cvec, mat, hparams)
}

quality_function <- function(x, hparams, sumf) {
  tau <- hparams$tau;
  if (is.null(tau)) {
    stop("required hparam missing: tau")
  } else {
    if (is.matrix(x)) {
      J <- ncol(x);
    } else {
      J <- length(x);
    }
    (2*pi)^(-J/2) * tau^(J/2) * exp( -0.5 * tau * sumf(x*x) )
  }
}

covariance_function <- function(x, y, hparams, sumf=sum) {
  quality_function(x, hparams, sumf) * similarity_kernel(x, y, hparams, sumf) * quality_function(y, hparams, sumf)
}

# Similiarty kernel with the covariance function
similarity_kernel <- function(x, y, hparams, sumf) {
  if (!is.null(hparams$rho)) {
    exp( -sumf( 0.5 * hparams$rho * (x - y)^2 ) )
  } else if (!is.null(hparams$theta)) {
    warning("hparams theta is deprecated: please use lambda instead")
    exp( -sumf( ((x - y) / hparams$theta)^2 ) )
  } else {
    stop("required hparam missing: rho")
  }
}
