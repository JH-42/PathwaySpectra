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

