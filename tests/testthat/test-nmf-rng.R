test_that("HALS leaves the caller's RNG unchanged across RNG kinds and failures", {
  original <- .ps_sw_save_rng()
  on.exit(.ps_sw_restore_rng(original))
  set.seed(25L, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  state <- .ps_sw_save_rng()
  baseline <- fit_small_bulk()
  expect_identical(.ps_sw_save_rng(), state)

  suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Kinderman-Ramage", "Rounding"))
  state <- .ps_sw_save_rng()
  other <- fit_small_bulk()
  expect_identical(.ps_sw_save_rng(), state)
  expect_identical(other$analysis_activity, baseline$analysis_activity)

  expect_error(.ps_fnmf_fit_nmf(stop("interrupted"), 2, 0.08, 5, "HALS", 1),
               "interrupted")
  expect_identical(.ps_sw_save_rng(), state)
  .ps_sw_restore_seed(NULL)
  fit_small_bulk()
  expect_null(.ps_sw_save_seed())
})
