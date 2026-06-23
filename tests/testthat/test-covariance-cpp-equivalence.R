test_that("covariance row/col matrix helpers match original R", {
  cases <- list(
    list(seed = 2, nr = 4, nc = 3, hparams = list(rho = 0.7, tau = 1.2)),
    list(seed = 3, nr = 6, nc = 1, hparams = list(rho = 0.2, tau = 0.5)),
    list(seed = 4, nr = 5, nc = 2, hparams = list(rho = 0.4, tau = 2.0))
  )

  for (case in cases) {
    set.seed(case$seed)
    X <- matrix(rnorm(case$nr * case$nc), nrow = case$nr, ncol = case$nc)

    expect_equal(
      dppcore:::cov_matrix_rows_cpp(X, case$hparams),
      cov_matrix_rows_original(X, case$hparams),
      tolerance = 1e-12
    )

    expect_equal(
      dppcore:::cov_matrix_cols_cpp(X, case$hparams),
      cov_matrix_cols_original(X, case$hparams),
      tolerance = 1e-12
    )
  }
})

test_that("covariance row/col vector-against-matrix helpers match original R", {
  cases <- list(
    list(seed = 11, nr = 5, nc = 2, hparams = list(rho = 0.4, tau = 0.8)),
    list(seed = 12, nr = 4, nc = 3, hparams = list(rho = 0.7, tau = 1.2))
  )

  for (case in cases) {
    set.seed(case$seed)
    X <- matrix(rnorm(case$nr * case$nc), nrow = case$nr, ncol = case$nc)
    rvec <- matrix(rnorm(case$nc), nrow = 1)
    cvec <- matrix(rnorm(case$nr), ncol = 1)

    expect_equal(
      dppcore:::cov_f_rvec_mat_cpp(rvec, X, case$hparams),
      cov_f_rvec_mat_original(as.numeric(rvec), X, case$hparams),
      tolerance = 1e-12
    )

    expect_equal(
      dppcore:::cov_f_cvec_mat_cpp(cvec, X, case$hparams),
      t(vapply(
        seq_len(ncol(X)),
        function(i) covariance_function(as.numeric(cvec), X[, i], case$hparams),
        numeric(1)
      )),
      tolerance = 1e-12
    )
  }
})

test_that("public covariance dispatch matches original R implementation", {
  set.seed(21)
  X <- matrix(rnorm(15), nrow = 5, ncol = 3)
  hparams_list <- list(
    list(rho = 0.25, tau = 0.9),
    list(rho = 0.8, tau = 1.7)
  )

  for (hparams in hparams_list) {
    expect_equal(cov_matrix_rows(X, hparams), cov_matrix_rows_original(X, hparams), tolerance = 1e-12)
    expect_equal(cov_matrix_cols(X, hparams), cov_matrix_cols_original(X, hparams), tolerance = 1e-12)
    expect_equal(cov_f_rvec_mat(X[1, , drop = FALSE], X, hparams), cov_f_rvec_mat_original(X[1, ], X, hparams), tolerance = 1e-12)
    expect_equal(
      cov_f_cvec_mat(X[, 1, drop = FALSE], X, hparams),
      t(vapply(seq_len(ncol(X)), function(i) covariance_function(X[, 1], X[, i], hparams), numeric(1))),
      tolerance = 1e-12
    )
  }
})

test_that("scalar covariance and ldet C++ implementations match R", {
  set.seed(31)
  X <- matrix(rnorm(12), nrow = 4, ncol = 3)
  hparams <- list(rho = 0.6, tau = 1.1)

  row_cov <- dppcore:::cov_matrix_rows_cpp(X, hparams)
  for (i in seq_len(nrow(X))) {
    for (j in seq_len(nrow(X))) {
      expected <- if (i == j) 1 else covariance_function(X[i, ], X[j, ], hparams)
      expect_equal(row_cov[i, j], expected, tolerance = 1e-12)
    }
  }

  spd <- crossprod(X) + diag(0.5, ncol(X))
  expect_equal(dppcore:::ldet_cpp(spd), as.numeric(dppcore:::ldet_original(spd)), tolerance = 1e-12)
  expect_equal(dppcore:::ldet_cpp(matrix(2.5, 1, 1)), as.numeric(dppcore:::ldet_original(matrix(2.5, 1, 1))), tolerance = 1e-12)
})
