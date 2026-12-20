

test_that("ordered HALS runs inside the package worker with the same initial values", {
  x <- methods::as(matrix(c(1, 2, 0, 2, 0, 1, 3, 0, 1, 0, 2, 1), 4), "CsparseMatrix")
  set.seed(42L)
  w <- matrix(runif(8), ncol = 2)
  h <- matrix(runif(6), ncol = 2)
  direct <- .Call(C_ps_hals_ordered, x@x, x@i, x@p, w, h, 30L)
  fitted <- .ps_fnmf_fit_nmf(x, 2L, 0.8, 42L, "HALS", 3L)
  expect_identical(fitted$backend, "portable_hals")
  expect_identical(fitted$backend_ncores_passed, 1L)
  expect_identical(unname(fitted$W), direct$W)
  residual <- as.matrix(x) - tcrossprod(direct$W, direct$H)
  expect_equal(direct$objErr, sum(residual^2), tolerance = 1e-12)
})

test_that("named algorithm choices preserve the solver and thread budget", {
  algorithms <- c(first = "HALS", second = "anlsbpp")
  for (algo in algorithms) {
    named <- algorithms[algorithms == algo]
    expect_identical(.ps_sw_solver_threads("nmf", 2L, named),
                     .ps_sw_solver_threads("nmf", 2L, algo))
  }
  expect_identical(.ps_nmf_algorithm_key("H-A-L-S"), "h-a-l-s")
  expect_identical(.ps_nmf_algorithm_key("HALS "), "hals ")

  input <- small_bulk_input()
  fit <- suppressMessages(ps_fit_bulk(
    input$expression, input$gene_sets, k = 2L,
    nmf_algo = algorithms["first"], num_cores = 2L
  ))
  expect_identical(fit$fit$parameters$nmf_algo, "HALS")
  expect_identical(fit$fit$parameters$nmf_threads, 1L)
  expect_identical(fit$fit$provenance$nmf_backend, "portable_hals")
})

test_that("a fixed rank records no variance-filtering step", {
  input <- matrix(seq_len(30), 10L)
  rank <- .ps_fd_select_rank(input, 2L)
  expect_identical(rank$k, 2L)
  expect_identical(rank$k_selection$selector_input_n_genes_after_zero_variance, NA_integer_)
})

test_that("worker status 15 restarts once without changing the request or its RNG state", {
  start <- .ps_sw_start_solver_worker
  launches <- active <- 0L
  requests <- list()
  mocked_open <- function(operation, cores, algorithm, fixed_args) {
    expect_identical(active, 0L)
    active <<- active + 1L
    launches <<- launches + 1L
    attempt <- launches
    list(
      policy = list(cores = cores),
      close = function() active <<- active - 1L,
      run = function(args) {
        requests[[attempt]] <<- list(args = args, seed = .Random.seed)
        if (attempt == 1L) {
          .ps_sw_stop_solver_worker("Worker stopped after starting request 1.",
                                    worker_exit = TRUE, exit_status = 15L)
        }
        "done"
      }
    )
  }
  environment(start) <- list2env(
    list(.ps_sw_open_solver_worker = mocked_open), parent = environment(start)
  )
  seed <- .ps_sw_save_seed()
  on.exit(.ps_sw_restore_seed(seed))
  set.seed(109L)
  worker <- start("nmf", 1L)
  result <- suppressMessages(worker$run(list(matrix(1:4, nrow = 2L))))
  worker$close()
  expect_identical(result, "done")
  expect_identical(launches, 2L)
  expect_identical(requests[[1]], requests[[2]])
  expect_identical(active, 0L)
})

test_that("an interrupted child retries with the same seed across the process boundary", {
  seed <- .ps_sw_save_seed()
  on.exit(.ps_sw_restore_seed(seed))
  set.seed(47L)
  original <- .Random.seed
  launches <- 0L
  write_fixture <- function(path) {
    launches <<- launches + 1L
    before <- c(
      'work <- commandArgs(TRUE)[[1L]]',
      'writeLines("ready", file.path(work, "ready"))',
      'input <- file("stdin", "r")',
      'id <- as.integer(readLines(input, n = 1L))',
      'job <- readRDS(file.path(work, paste0("request-", id, ".rds")))'
    )
    after <- if (launches == 1L) c(
      'assign(".Random.seed", job$seed, envir = .GlobalEnv)',
      'invisible(stats::runif(8L))',
      'cat("Testing exit after the request started.\\n", file = stderr())',
      'flush(stderr())',
      'quit(save = "no", status = 15L, runLast = FALSE)'
    ) else c(
      'ans <- list(value = job$args, id = id, seed = job$seed, warnings = list())',
      'path <- file.path(work, paste0("reply-", id, ".rds"))',
      'saveRDS(ans, paste0(path, ".tmp"), compress = FALSE)',
      'file.rename(paste0(path, ".tmp"), path)'
    )
    writeLines(c(before, after), path)
  }
  open <- .ps_sw_open_solver_worker
  environment(open) <- list2env(
    list(.ps_sw_write_worker_script = write_fixture), parent = environment(open)
  )
  start <- .ps_sw_start_solver_worker
  environment(start) <- list2env(
    list(.ps_sw_open_solver_worker = open), parent = environment(start)
  )
  worker <- start("nmf", 1L, "hals")
  on.exit(worker$close(), add = TRUE)
  value <- NULL
  expect_message(value <- worker$run(list(input = 9L)), "Testing exit after")
  expect_identical(value, list(input = 9L))
  expect_identical(.Random.seed, original)
  expect_identical(launches, 2L)
})
