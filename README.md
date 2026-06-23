# dppcore

This repository contains R implementations and Rcpp/C++ implementations of core covariance and log-determinant helpers.

## Requirements

You need:
- `R`
- `Rcpp` package
- `RcppArmadillo` package
- `testthat` package
- `pkgload` package
- C++ toolchain for R
- BLAS/LAPACK available to R

Install required R packages with

```r
install.packages(c("Rcpp", "RcppArmadillo", "testthat", "pkgload"))
```

## Repository layout

- `R/`: R source files
- `src/`: C++ source files
- `tests/testthat/`: test suite

## Compile the C++ code

### Option 1: build through package loading

From the repository root:

```sh
R
```

Then in R:

```r
pkgload::load_all(".")
```

This will compile and load the package, including the code in `src/`.

### Option 2: install the package locally

From the repository root:

```sh
R CMD INSTALL .
```

This compiles the C++ code and installs the package into your current R library.

### Option 3: regenerate Rcpp exports before install

If you change `// [[Rcpp::export]]` declarations in `src/*.cpp`, run:

```sh
./setup.sh
```

Then install again:

```sh
R CMD INSTALL .
```

## Run tests

### Run tests via testthat directly

From the repository root:

```sh
./test.sh
```

### Run package tests after install

If installed as a package:

```r
testthat::test_package("dppcore")
```

## Clean generated export files

To remove generated Rcpp export files:

```sh
./clean.sh
```

## Notes

- `src/Makevars` links BLAS/LAPACK and compiler flags needed by the Armadillo-based code.
- Tests compare the R and Rcpp implementations for equivalence.
- The helper file in `tests/testthat/` uses `pkgload::load_all()` so tests compile and load the local package code automatically.
