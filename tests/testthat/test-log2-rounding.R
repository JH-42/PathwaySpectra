test_that("log2 rounds difficult inputs to the nearest binary64 value", {
  # Reference values computed with MPFR.
  input <- c(0x1.9068e631d1d55p+0, 0x1.9091e8671fb08p+0, 0x1.90564eb47015dp+0)
  expected <- c(0x1.4a6921a4cc769p-1, 0x1.4ab4c471ac03cp-1, 0x1.4a46d4bb4f1b7p-1)
  expect_identical(.ps_pp_log2(input), expected)
  expect_identical(.ps_fap_bulk_log2_plus_1(input - 1), expected)
})
