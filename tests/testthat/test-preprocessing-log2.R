test_that("CORE-MATH log2 preserves exact values and matrix attributes", {
  x <- matrix(c(1, 2, 3, 4, 8, .Machine$double.xmin), 2,
    dimnames = list(c("a", "b"), c("first", "second", "third"))
  )
  expected <- x
  expected[] <- c(0, 1, 0x1.95c01a39fbd68p+0, 2, 3, -1022)
  expect_identical(.ps_pp_log2(x), expected)
  expect_identical(.ps_pp_log2(c(NA_real_, NaN, Inf, 0)), c(NA_real_, NaN, Inf, -Inf))
})

test_that("linear expression rounds the input before applying log2", {
  x <- matrix(c(0, 2^-53, 1, 2, 3, 7), 2,
    dimnames = list(c("a", "b"), c("first", "second", "third"))
  )
  expected <- x
  expected[] <- c(0, 0, 1, 0x1.95c01a39fbd68p+0, 2, 3)
  expect_identical(.ps_fap_bulk_log2_plus_1(x), expected)
  expect_identical(as.matrix(.ps_fap_bulk_log2_plus_1(Matrix::Matrix(x, sparse = FALSE))), expected)
  expect_identical(as.matrix(.ps_fap_bulk_log2_plus_1(Matrix::Matrix(x, sparse = TRUE))), expected)
})
