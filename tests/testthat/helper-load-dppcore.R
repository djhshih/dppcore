pkgload::load_all(
  normalizePath(file.path(".", "..", ".."), mustWork = TRUE),
  export_all = FALSE,
  helpers = FALSE,
  quiet = TRUE
)
source(file.path(normalizePath(file.path(".", "..", ".."), mustWork = TRUE), "R", "covariance_original.R"), local = globalenv())
