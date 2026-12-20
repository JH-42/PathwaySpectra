test_that("the sparse solve retains the same coefficients across block splits", {
  dictionary <- Matrix::sparseMatrix(
    i = c(1, 2, 2, 3), j = c(1, 1, 2, 2), x = rep(1, 4),
    dimnames = list(c("g1", "g2", "g3"), c("A", "B"))
  )
  activity <- rbind(first = c(A = 2, B = 0), second = c(A = 1, B = 3),
                    third = c(A = 2, B = 0), fourth = c(A = 0, B = 0))
  expression <- as.matrix(dictionary %*% t(activity))
  full <- .ps_fd_sparse_blocks(expression, list(1:4), dictionary)
  split <- .ps_fd_sparse_blocks(expression, list(1:2, 3:4), dictionary)
  expect_identical(split, full)
  expect_identical(attr(full, "nnls_provenance")$backend, "sparse_active")
  expect_true(attr(full, "nnls_provenance")$kkt$pass)
  attr(full, "nnls_provenance") <- NULL
  expect_equal(full, activity)
})

test_that("a rejected sparse KKT check retries the whole fit with BPP", {
  old <- options(PathwaySpectra.experimental_sparse_active = FALSE)
  on.exit(options(old))
  baseline <- fit_small_bulk()
  expect_identical(baseline$fit$provenance$direct_nnls$backend, "bppnnls")

  options(PathwaySpectra.experimental_sparse_active = TRUE)
  sparse <- fit_small_bulk()
  expect_identical(sparse$fit$provenance$direct_nnls$backend, "sparse_active")
  expect_identical(sparse$fit$unknown_core, baseline$fit$unknown_core)
  expect_equal(sparse$analysis_activity, baseline$analysis_activity, tolerance = 1e-11)

  check <- .ps_nc_check_nnls_kkt
  first <- TRUE
  testthat::local_mocked_bindings(
    .ps_nc_check_nnls_kkt = function(...) {
      result <- check(...)
      if (first) result$pass <- FALSE
      first <<- FALSE
      result
    },
    .package = "PathwaySpectra"
  )
  expect_warning(retry <- fit_small_bulk(), "Reverting to direct PS NNLS: Sparse solution failed KKT")
  log <- retry$fit$provenance$direct_nnls
  expect_identical(log$backend, "bppnnls")
  expect_identical(log$sparse_error, "Sparse solution failed KKT")
  expect_true(log$kkt$pass)
  expect_identical(retry$analysis_activity, baseline$analysis_activity)
})

test_that("direct fitting reports a solver failure without changing projection fallback", {
  direct <- .ps_fd_solve_direct_nnls
  mocks <- list(
    .ps_nc_try_nnls = function(...) {
      list(value = NULL, error = "simulated direct worker failure", reason = "BACKEND_FAILURE")
    },
    .ps_nc_retry_nnls = function(...) {
      list(value = matrix(2, 1, 1), error = NULL, kkt = list(pass = TRUE))
    }
  )
  environment(direct) <- list2env(mocks, parent = environment(direct))
  expression <- matrix(c(2, 4), 2, 1, dimnames = list(c("g1", "g2"), "sample"))
  dictionary <- matrix(c(1, 2), 2, 1, dimnames = list(rownames(expression), "Known"))

  expect_error(direct(expression, dictionary, allow_fallback = FALSE),
               "Direct NNLS fit failed: simulated direct worker failure")
  projected <- direct(expression, dictionary, return_provenance = TRUE)
  expect_identical(attr(projected, "nnls_provenance")$backend, "bppnnls_prod")
  expect_identical(projected[1, 1], 2)
})

test_that("a native NNLS worker exit recovers the coefficients with the alternate solver", {
  dictionary <- diag(2)
  dimnames(dictionary) <- list(c("g1", "g2"), c("A", "B"))
  expression <- cbind(first = c(g1 = 2, g2 = 4), second = c(g1 = 3, g2 = 0))
  failed_worker <- list(run = function(args) {
    .ps_sw_stop_solver_worker("simulated native worker exit", worker_exit = TRUE)
  })

  recovered <- .ps_fd_solve_direct_nnls(expression, dictionary, worker = failed_worker,
                                       return_provenance = TRUE)
  provenance <- attr(recovered, "nnls_provenance")
  attr(recovered, "nnls_provenance") <- NULL

  expect_identical(recovered, rbind(first = c(A = 2, B = 4), second = c(A = 3, B = 0)))
  expect_identical(provenance$backend, "bppnnls_prod")
  expect_identical(provenance$fallback_reason, "NATIVE_WORKER_EXIT")
  expect_identical(provenance$fallback_error, "simulated native worker exit")
  expect_true(provenance$kkt$pass)
})

test_that("projection closes the failed worker before starting another backend", {
  solve <- .ps_fd_solve_direct_nnls
  active <- 0L
  events <- character()
  worker <- function(operation, cores, fixed_args) {
    expect_identical(active, 0L)
    active <<- active + 1L
    events <<- c(events, paste("start", operation))
    list(close = function() {
      active <<- active - 1L
      events <<- c(events, paste("close", operation))
    })
  }
  good <- list(value = matrix(2, 1, 1), error = NULL, kkt = list(pass = TRUE))
  bad <- list(value = NULL, error = "worker failed", reason = "BACKEND_FAILURE")
  environment(solve) <- list2env(list(
    .ps_sw_start_solver_worker = worker,
    .ps_nc_try_nnls = function(...) bad,
    .ps_nc_retry_nnls = function(C, X, cores, first_error, operation, worker = NULL, gram = NULL) {
      if (is.null(worker)) {
        expect_identical(active, 0L)
        events <<- c(events, "run direct replacement")
      }
      good
    }
  ), parent = environment(solve))
  state <- new.env(parent = emptyenv())
  state$backend <- "bppnnls"
  state$direct_worker <- worker("bppnnls", 1L, list())
  C <- matrix(c(1, 2), ncol = 1, dimnames = list(c("a", "b"), "p"))
  X <- matrix(c(2, 4), ncol = 1, dimnames = list(c("a", "b"), "s"))
  solve(X, C, gram = crossprod(C), worker_state = state)
  solve(X, C, gram = crossprod(C), worker_state = state)
  expect_identical(events, c("start bppnnls", "close bppnnls",
    "start bppnnls_prod", "close bppnnls_prod", "run direct replacement"))
  expect_identical(active, 0L)
})

