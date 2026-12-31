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

test_that("same-seed workers get independent cleanup markers and preserve cached normals", {
  original <- .ps_sw_save_rng()
  on.exit(.ps_sw_restore_rng(original))
  write_fixture <- function(path) {
    writeLines(c(
      'work <- commandArgs(TRUE)[[1L]]',
      'tags <- grep("^PROCESSX_", names(Sys.getenv()), value = TRUE)',
      'reply <- list(value = tags, id = 1L, warnings = list())',
      'saveRDS(reply, file.path(work, "reply-1.rds"), compress = FALSE)',
      'writeLines("ready", file.path(work, "ready"))',
      'input <- file("stdin", "r")',
      'readLines(input, n = 1L)'
    ), path)
  }
  open <- .ps_sw_open_solver_worker
  environment(open) <- list2env(
    list(.ps_sw_write_worker_script = write_fixture), parent = environment(open)
  )
  read_marker <- function() {
    worker <- open("bppnnls", 1L, NULL, list())
    on.exit(worker$close())
    tags <- setdiff(worker$run(list()), names(Sys.getenv()))
    # Compare the random part even when the launches cross a second boundary.
    sub("_[0-9]+$", "", tags)
  }

  set.seed(93L, kind = "Mersenne-Twister", normal.kind = "Box-Muller")
  expected <- rnorm(2L)
  markers <- replicate(2L, {
    set.seed(93L)
    invisible(rnorm(1L))
    state <- .ps_sw_save_rng()
    marker <- read_marker()
    expect_identical(.ps_sw_save_rng(), state)
    expect_identical(rnorm(1L), expected[2L])
    marker
  })
  expect_length(unique(markers), 2L)

  kind <- RNGkind()
  .ps_sw_restore_seed(NULL)
  read_marker()
  expect_null(.ps_sw_save_seed())
  expect_identical(RNGkind(), kind)
})
