# Apply covariance function on all pairs of rows of X
# C[x, x] = 1  since x - x = 0
cov_matrix_rows_original <- function(X, hparams) {
  K <- nrow(X);
  C <- matrix(1.0, K, K);

  # TODO Optimize in Rcpp
  if (K > 1) {
    # matrix is symmetric
    for (i in 1:(K-1)) {
      for (j in (i+1):K) {
        cij <- covariance_function(X[i,], X[j,], hparams)
        C[i,j] <- C[j,i] <- cij;
      }
    }
  }

  C
}

# Covariance function for a row vector against each row of a matrix.
cov_f_rvec_mat_original <- function(rvec, mat, hparams) {
  # replicate row vector by row-wise to match dimension of mat
  rmat <- matrix(rvec, nrow(mat), ncol(mat), byrow=TRUE);
  matrix(
    covariance_function(rmat, mat, hparams, sum=rowSums),
    nrow=1
  )
}

# Apply covariance function on all pairs of columns of X
# C[x, x] = 1  since x - x = 0
cov_matrix_cols_original <- function(X, hparams) {
  K <- ncol(X);
  C <- matrix(1.0, K, K);

  # TODO Optimize in Rcpp
  if (K > 1) {
    # matrix is symmetric
    for (i in 1:(K-1)) {
      for (j in (i+1):K) {
        cij <- covariance_function(X[,i], X[,j], hparams)
        C[i,j] <- C[j,i] <- cij;
      }
    }
  }

  C
}

# Covariance function for a column vector against each column of a matrix.
cov_f_cvec_mat_original <- function(cvec, mat, hparams) {
  # replicate column vector will automaticlaly be replicated column-wise to
  # match dimension of the matrix
  matrix(
    covariance_function_original(cvec, mat, hparams, sum=colSums),
    nrow=1
  )
}

quality_function_original <- function(x, hparams, sumf) {
  tau <- hparams$tau;
  if (is.null(tau)) {
    1
  } else {
    if (is.matrix(x)) {
      D <- ncol(x);
    } else {
      D <- length(x);
    }
    (2*pi)^(-D/2) * tau^(D/2) * exp( -0.5 * tau * sumf(x*x) )
  }
}

covariance_function_original <- function(x, y, hparams, sumf=sum) {
  quality_function_original(x, hparams, sumf) * similarity_kernel_original(x, y, hparams, sumf) * quality_function_original(y, hparams, sumf)
}

# Similiarty kernel with the covariance function
similarity_kernel_original <- function(x, y, hparams, sumf) {
  if (!is.null(hparams$rho)) {
    exp( -sumf( 0.5 * hparams$rho * (x - y)^2 ) )
  } else if (!is.null(hparams$theta)) {
    warning("hparams theta is deprecated: please use lambda instead")
    exp( -sumf( ((x - y) / hparams$theta)^2 ) )
  } else {
    stop("required hparam missing: rho")
  }
}
