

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
