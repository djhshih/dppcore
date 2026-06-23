#!/bin/sh

R --vanilla -q -e 'testthat::test_dir("tests/testthat")'
