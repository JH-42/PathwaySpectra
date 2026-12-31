###########################################
############## NMF discovery ##############
###########################################

.ps_nmf_algorithm_key <- function(algorithm) {
  tolower(unname(algorithm))
}

# Factorize the discovery expression in the isolated solver worker.
.ps_fnmf_fit_nmf <- function(expr_matrix, k, contribution_threshold, seed, nmf_algo,
                             num_cores) {
  rng <- .ps_sw_save_rng()
  on.exit(.ps_sw_restore_rng(rng), add = TRUE)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  if (inherits(expr_matrix, "dgCMatrix")) {
    expr_sparse <- expr_matrix
  } else {
    expr_sparse <- methods::as(expr_matrix, "CsparseMatrix")
  }
  args <- list(expr_sparse, k = k, algo = nmf_algo, niter = 30L)
  if (identical(.ps_nmf_algorithm_key(nmf_algo), "hals")) {
    # Initialize in the seeded parent process for all HALS workers.
    args$Winit <- matrix(stats::runif(nrow(expr_sparse) * k), ncol = k)
    args$Hinit <- matrix(stats::runif(ncol(expr_sparse) * k), ncol = k)
  }
  native <- .ps_sw_call_solver(
    "nmf", as.integer(num_cores),
    args,
    algorithm = nmf_algo, return_policy = TRUE
  )
  W <- native$value$W
  colnames(W) <- paste0("Module_", seq_len(k))
  rownames(W) <- rownames(expr_matrix)

  cores <- vector("list", ncol(W))
  for (i in seq_len(ncol(W))) {
    weights <- W[, i]
    ordered <- order(weights, decreasing = TRUE)
    mass <- cumsum(weights[ordered]) / (sum(weights[ordered]) + 1e-8)
    top_n <- which(mass >= contribution_threshold)[1L]
    if (is.na(top_n)) top_n <- length(ordered)
    top_n <- min(length(ordered), max(5L, top_n))
    cores[[i]] <- rownames(W)[ordered[seq_len(top_n)]]
  }
  names(cores) <- paste0("Unknown_Module_", seq_along(cores))
  list(W = W, gene_sets = cores, backend_ncores_passed = native$policy$backend_ncores,
       backend = native$policy$backend)
}

.ps_nr_variable_gene_rows <- function(expr_matrix) {
  variance <- .ps_fd_bounded_row_variance(expr_matrix)
  keep <- is.finite(variance) & variance > 0
  if (!any(keep)) stop("No genes with finite, positive variance remain.")
  keep
}

.ps_nr_estimate_dg_rank <- function(expr_matrix, keep) {
  X <- t(as.matrix(expr_matrix[keep, , drop = FALSE]))
  X <- sweep(X, 2, colMeans(X), "-")

  m <- nrow(X)
  p <- ncol(X)
  beta  <- min(m, p) / max(m, p)
  sv    <- svd(X, nu = 0, nv = 0)$d
  omega <- 0.56 * beta^3 - 0.95 * beta^2 + 1.82 * beta + 1.43
  sigma_med <- stats::median(sv)
  thresh    <- omega * sigma_med
  k <- max(2L, sum(sv > thresh))
  list(k = k, beta = beta, omega = omega, threshold = thresh,
       sigma_median = sigma_med, sv = sv)
}

#############################################################
############## Solver workers and random seeds ##############
#############################################################

# Run one native solver at a time in a fresh process with an explicit budget.
.ps_sw_solver_threads <- function(operation, cores, algorithm = NULL) {
  requested_cores <- as.integer(cores)
  algorithm_key <- .ps_nmf_algorithm_key(algorithm)
  # HALS factors can depend on the floating-point reduction order.
  cores <- if (operation == "nmf" && identical(algorithm_key, "hals")) {
    1L
  } else {
    requested_cores
  }
  outer <- operation != "nmf" || identical(algorithm_key, "anlsbpp")
  inner <- if (outer) 1L else cores
  env <- c(
    OMP_NUM_THREADS = as.character(inner), OMP_THREAD_LIMIT = as.character(cores),
    OMP_DYNAMIC = "FALSE", OMP_MAX_ACTIVE_LEVELS = "1", OMP_NESTED = "FALSE",
    OPENBLAS_NUM_THREADS = as.character(inner),
    OPENBLAS_DEFAULT_NUM_THREADS = as.character(inner),
    GOTO_NUM_THREADS = as.character(inner),
    MKL_NUM_THREADS = as.character(inner), MKL_DYNAMIC = "FALSE",
    MKL_DOMAIN_NUM_THREADS = paste0("MKL_DOMAIN_ALL=", inner),
    BLIS_NUM_THREADS = as.character(inner), VECLIB_MAXIMUM_THREADS = as.character(inner),
    R_DEFAULT_PACKAGES = "NULL"
  )
  list(operation = operation, requested_cores = requested_cores, backend_ncores = cores,
       strategy = if (outer) "native_tasks" else "native_kernels",
       startup_environment = env, measured_backend_threads = NA_integer_)
}

.ps_sw_stop_solver_worker <- function(message, worker_exit = FALSE, exit_status = NA_integer_) {
  classes <- if (worker_exit)
    c("ps_native_worker_exit", "ps_native_control_error") else "ps_native_control_error"
  if (isTRUE(exit_status == 15L)) classes <- c("ps_native_worker_status15", classes)
  .ps_u_stop_error(message, classes, exit_status = exit_status)
}

# RNGkind() can create a seed, so record its absence first.
.ps_sw_save_rng <- function() {
  list(seed = .ps_sw_save_seed(), kind = RNGkind())
}

.ps_sw_restore_rng <- function(rng) {
  if (!identical(RNGkind(), rng$kind)) {
    suppressWarnings(do.call(RNGkind, as.list(rng$kind)))
  }
  .ps_sw_restore_seed(rng$seed)
}

.ps_sw_save_seed <- function() {
  get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
}

.ps_sw_restore_seed <- function(seed) {
  if (identical(.ps_sw_save_seed(), seed)) return(invisible(NULL))
  if (is.null(seed)) {
    rm(".Random.seed", envir = .GlobalEnv)
  } else {
    assign(".Random.seed", seed, envir = .GlobalEnv)
  }
  invisible(NULL)
}

# Load the exact library selected by the parent, including staged installations.
.ps_sw_run_worker_loop <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  work <- args[[1L]]
  config <- readRDS(file.path(work, "config.rds"))
  if (!identical(Sys.getlocale("LC_CTYPE"), config$locale_ctype)) {
    applied <- suppressWarnings(Sys.setlocale("LC_CTYPE", config$locale_ctype))
    if (!identical(applied, config$locale_ctype)) stop("Cannot match parent LC_CTYPE.")
  }
  .libPaths(config$library_paths)
  loadNamespace("Matrix")
  if (identical(config$backend, "portable_hals")) {
    dll <- dyn.load(config$package_path)
    kernel <- getDLLRegisteredRoutines(dll)$.Call$ps_hals_ordered
    stopifnot(inherits(kernel, "NativeSymbolInfo"))
    solver <- function(x, k, algo, niter, Winit, Hinit, nCores) {
      stopifnot(nCores == 1L, ncol(Winit) == k, ncol(Hinit) == k,
                nrow(Winit) == nrow(x), nrow(Hinit) == ncol(x))
      x <- methods::as(x, "dgCMatrix")
      y <- .Call(kernel, x@x, x@i, x@p, Winit, Hinit, as.integer(niter))
      if (!is.finite(y$objErr) || any(!is.finite(y$W)) || any(!is.finite(y$H))) {
        stop("Non-finite result from ordered HALS.")
      }
      y
    }
  } else {
    native <- loadNamespace("RcppPlanc", lib.loc = dirname(config$package_path))
    path <- normalizePath(getNamespaceInfo(native, "path"), winslash = "/", mustWork = TRUE)
    version <- as.character(getNamespaceVersion(native))
    stopifnot(identical(path, config$package_path), identical(version, config$package_version))
    solver <- switch(config$operation,
      nmf = RcppPlanc::nmf,
      bppnnls = RcppPlanc::bppnnls,
      bppnnls_prod = RcppPlanc::bppnnls_prod,
      stop("Unsupported native worker operation.")
    )
  }
  writeLines("ready", file.path(work, "ready"))
  cat("Ready: ", config$operation, "\n", sep = "", file = stderr())
  flush(stderr())
  input <- file("stdin", open = "r")
  on.exit(close(input), add = TRUE)

  repeat {
    line <- readLines(input, n = 1L)
    if (!length(line) || identical(line, "stop")) break
    id <- as.integer(line)
    stopifnot(!is.na(id), id > 0L)
    job <- readRDS(file.path(work, paste0("request-", id, ".rds")))
    stopifnot(identical(job$id, id))
    if (config$operation == "nmf") {
      if (!identical(RNGkind(), job$rng_kind)) {
        suppressWarnings(do.call(RNGkind, as.list(job$rng_kind)))
      }
      assign(".Random.seed", job$seed, envir = .GlobalEnv)
    }
    cat("Starting request ", id, ": ", config$operation, "\n", sep = "", file = stderr())
    flush(stderr())
    warnings <- list()
    result <- tryCatch(
      list(value = withCallingHandlers(
        do.call(solver, c(config$fixed_args, job$args, list(nCores = config$cores))),
        warning = function(w) {
          warnings[[length(warnings) + 1L]] <<- conditionMessage(w)
          invokeRestart("muffleWarning")
        }
      )),
      error = function(e) list(error = errorCondition(
        conditionMessage(e), class = setdiff(class(e), c("error", "condition")), call = NULL
      ))
    )
    if (config$operation == "nmf") {
      result$seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    }
    result$warnings <- warnings
    result$id <- id
    reply <- file.path(work, paste0("reply-", id, ".rds"))
    saveRDS(result, paste0(reply, ".tmp"), compress = FALSE)
    if (!file.rename(paste0(reply, ".tmp"), reply)) stop("Cannot commit worker reply.")
    cat("Completed request ", id, "\n", sep = "", file = stderr())
    flush(stderr())
    rm(job, result)
  }
  invisible(NULL)
}

.ps_sw_write_worker_script <- function(path) {
  code <- c(".ps_sw_run_worker_loop <-", deparse(.ps_sw_run_worker_loop, width.cutoff = 100L),
            ".ps_sw_run_worker_loop()")
  writeLines(code, path, useBytes = TRUE)
}

.ps_sw_read_worker_reply <- function(path) {
  # A committed reply can be briefly unavailable to open on Windows.
  deadline <- proc.time()[["elapsed"]] + 5
  repeat {
    detail <- NULL
    connection <- tryCatch(withCallingHandlers(
      file(path, open = "rb"), warning = function(w) {
        detail <<- conditionMessage(w)
        invokeRestart("muffleWarning")
      }
    ), error = identity)
    if (inherits(connection, "connection")) break
    if (!file.exists(path) || proc.time()[["elapsed"]] >= deadline) {
      if (!is.null(detail)) warning(detail, call. = FALSE)
      stop(connection)
    }
    Sys.sleep(0.05)
  }
  on.exit(close(connection), add = TRUE)
  # The worker serializes replies without compression. Decode once after opening.
  readRDS(connection)
}

# processx 3.8.2 samples tree markers from R's RNG at one-second resolution.
.ps_sw_launch_process <- function(work, ...) {
  seed <- .ps_sw_save_seed()
  on.exit(.ps_sw_restore_seed(seed))

  # 10407 encodes L'Ecuyer-CMRG, Inversion and Rejection. Assigning the state
  # directly avoids clearing the caller's Box-Muller cache with set.seed().
  bytes <- digest::digest(list(Sys.getpid(), work), algo = "sha256", raw = TRUE)
  words <- readBin(bytes, integer(), n = 6L, size = 2L, signed = FALSE)
  .ps_sw_restore_seed(c(10407L, words + 1L))
  processx::process$new(...)
}

.ps_sw_open_solver_worker <- function(operation, cores, algorithm, fixed_args) {
  startup_rng <- .ps_sw_save_rng()
  on.exit(.ps_sw_restore_rng(startup_rng), add = TRUE)
  policy <- .ps_sw_solver_threads(operation, cores, algorithm)
  if (operation == "nmf" && identical(.ps_nmf_algorithm_key(algorithm), "hals")) {
    policy$backend <- "portable_hals"
    native <- asNamespace("PathwaySpectra")
    package_path <- C_ps_hals_ordered$dll[["path"]]
  } else {
    policy$backend <- "RcppPlanc"
    native <- asNamespace("RcppPlanc")
    package_path <- normalizePath(getNamespaceInfo(native, "path"), winslash = "/", mustWork = TRUE)
  }
  policy$backend_path <- package_path
  policy$backend_version <- as.character(getNamespaceVersion(native))

  work <- tempfile("PathwaySpectra-native-")
  if (!dir.create(work, mode = "0700")) {
    .ps_sw_stop_solver_worker("Cannot create the PathwaySpectra native worker directory.")
  }
  process <- NULL
  close_worker <- function() {
    seed <- .ps_sw_save_seed()
    on.exit(.ps_sw_restore_seed(seed), add = TRUE)
    if (!is.null(process) && process$is_alive()) {
      try(process$write_input("stop\n"), silent = TRUE)
      process$wait(1000L)
      if (process$is_alive()) process$kill_tree()
      process$wait()
    }
    unlink(work, recursive = TRUE)
    invisible(NULL)
  }
  started <- FALSE
  on.exit(if (!started) close_worker(), add = TRUE)

  script <- file.path(work, "worker.R")
  stderr <- file.path(work, "stderr.txt")
  config <- list(operation = operation, backend = policy$backend,
                 cores = policy$backend_ncores, fixed_args = fixed_args,
                 library_paths = .libPaths(), package_path = package_path,
                 package_version = policy$backend_version,
                 locale_ctype = Sys.getlocale("LC_CTYPE"))
  setup <- function(expr) {
    tryCatch(expr, error = function(e) {
      .ps_sw_stop_solver_worker(paste0("Native worker ", operation, ": ", conditionMessage(e)))
    })
  }
  setup({
    .ps_sw_write_worker_script(script)
    saveRDS(config, file.path(work, "config.rds"), compress = FALSE)
  })
  rm(config, fixed_args)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  parent_env <- Sys.getenv()
  # LC_ALL would override the parent's actual runtime LC_CTYPE at child startup.
  env <- c(policy$startup_environment, LC_CTYPE = Sys.getlocale("LC_CTYPE"))
  replaced <- c(names(env), "LC_ALL", "BLIS_JC_NT", "BLIS_PC_NT",
                "BLIS_IC_NT", "BLIS_JR_NT", "BLIS_IR_NT")
  env <- c(parent_env[!toupper(names(parent_env)) %in% replaced], env)
  process <- setup(.ps_sw_launch_process(
    work, rscript, c("--vanilla", script, work), stdin = "|",
    stdout = file.path(work, "stdout.txt"), stderr = stderr,
    env = env, cleanup_tree = TRUE,
    windows_hide_window = TRUE
  ))
  fail_exit <- function(phase) {
    status <- process$get_exit_status()
    detail <- if (file.exists(stderr)) {
      con <- file(stderr, open = "rb")
      on.exit(close(con), add = TRUE)
      seek(con, max(0, file.size(stderr) - 4096))
      rawToChar(readBin(con, what = "raw", n = 4096L))
    } else ""
    note <- if (nzchar(detail)) paste0("\nLast worker stderr:\n", detail) else ""
    .ps_sw_stop_solver_worker(
      paste0("Native worker ", operation, " exited with status ", status, " ", phase, ".", note),
      worker_exit = started, exit_status = status
    )
  }
  await <- function(path, deadline = Inf) {
    while (!file.exists(path)) {
      if (!process$is_alive()) {
        if (file.exists(path)) break
        fail_exit("before completing its reply")
      }
      if (proc.time()[["elapsed"]] > deadline) {
        .ps_sw_stop_solver_worker(paste0("Native worker ", operation, " did not finish startup."))
      }
      process$wait(25L)
    }
  }
  await(file.path(work, "ready"), proc.time()[["elapsed"]] + 60)
  id <- 0L
  run <- function(args) {
    seed <- .ps_sw_save_seed()
    delivered <- FALSE
    on.exit(if (!delivered) .ps_sw_restore_seed(seed), add = TRUE)
    job <- list(args = args)
    if (operation == "nmf") {
      job$rng_kind <- RNGkind()
      job$seed <- seed
    }
    id <<- id + 1L
    job$id <- id
    request <- file.path(work, paste0("request-", id, ".rds"))
    reply <- file.path(work, paste0("reply-", id, ".rds"))
    on.exit(unlink(c(request, reply)), add = TRUE)
    if (!process$is_alive()) {
      fail_exit("before the request")
    }
    tryCatch({
      saveRDS(job, request, compress = FALSE)
      pending <- process$write_input(paste0(id, "\n"))
      if (length(pending)) stop("Incomplete worker request signal.")
    }, error = function(e) {
      if (!process$is_alive()) {
        fail_exit("while sending the request")
      }
      .ps_sw_stop_solver_worker(paste0("Native worker ", operation, ": ", conditionMessage(e)))
    })
    await(reply)
    result <- setup(.ps_sw_read_worker_reply(reply))
    if (!is.list(result) || !identical(result$id, id) ||
        !xor("value" %in% names(result), inherits(result$error, "condition")) ||
        !is.list(result$warnings) ||
        (operation == "nmf" && (!is.integer(result$seed) || length(result$seed) < 2L))) {
      .ps_sw_stop_solver_worker(paste0("Invalid reply from native worker ", operation, "."))
    }
    .ps_sw_restore_seed(if (operation == "nmf") result$seed else seed)
    delivered <- TRUE
    for (w in result$warnings) warning(w, call. = FALSE)
    if (!is.null(result$error)) stop(result$error)
    result$value
  }
  started <- TRUE
  list(run = run, close = close_worker, policy = policy)
}

.ps_sw_start_solver_worker <- function(operation, cores, algorithm = NULL, fixed_args = list()) {
  start <- function() .ps_sw_open_solver_worker(operation, cores, algorithm, fixed_args)
  log_retry <- function(e) message(conditionMessage(e), "\nRestarting the native worker once.")
  active <- tryCatch(start(), ps_native_worker_status15 = function(e) {
    log_retry(e)
    start()
  })
  run <- function(args) {
    tryCatch(active$run(args), ps_native_worker_status15 = function(e) {
      active$close()
      log_retry(e)
      active <<- start()
      active$run(args)
    })
  }
  close <- function() active$close()
  list(run = run, close = close, policy = active$policy)
}

.ps_sw_call_solver <- function(operation, cores, args, algorithm = NULL,
                            return_policy = FALSE) {
  worker <- .ps_sw_start_solver_worker(operation, cores, algorithm)
  on.exit(worker$close(), add = TRUE)
  value <- worker$run(args)
  if (return_policy) list(value = value, policy = worker$policy) else value
}

###################################################################
############## Gene set filtering and rank selection ##############
###################################################################

.ps_fd_jaccard <- function(a, b) {
  denominator <- length(union(a, b))
  if (!denominator) 0 else length(intersect(a, b)) / denominator
}

.ps_fd_deduplicate_gene_sets <- function(gene_sets, threshold = 0.95) {
  if (!length(gene_sets)) {
    return(list(
      kept = gene_sets,
      audit = data.frame(
        module = character(), action = character(), representative = character(),
        maximum_jaccard = numeric(), stringsAsFactors = FALSE
      )
    ))
  }
  kept <- list()
  rows <- list()
  for (name in names(gene_sets)) {
    current <- unique(gene_sets[[name]])
    similarities <- if (length(kept)) {
      vapply(kept, .ps_fd_jaccard, numeric(1), b = current)
    } else numeric()
    maximum <- if (length(similarities)) max(similarities) else 0
    if (length(similarities) && maximum >= threshold) {
      representative <- names(similarities)[which.max(similarities)]
      action <- "drop_duplicate"
    } else {
      kept[[name]] <- current
      representative <- name
      action <- "keep"
    }
    rows[[length(rows) + 1L]] <- data.frame(
      module = name,
      action = action,
      representative = representative,
      maximum_jaccard = maximum,
      stringsAsFactors = FALSE
    )
  }
  list(kept = kept, audit = do.call(rbind, rows))
}

# Select the discovery rank within the limits of the expression matrix.
.ps_fd_select_rank <- function(discovery_expression, k) {
  bounded_dg_requested <- is.null(k) || identical(k, "bounded_dg")
  k_request <- if (bounded_dg_requested) {
    "bounded_dg"
  } else as.character(as.integer(k))
  k_diagnostic <- NULL
  k_selection <- NULL
  if (bounded_dg_requested) {
    keep <- .ps_nr_variable_gene_rows(discovery_expression)
    dg <- .ps_nr_estimate_dg_rank(discovery_expression, keep)
    k_signal <- sum(dg$sv > dg$threshold)
    dg_audit <- list(
      diagnostic = dg,
      audit = list(
        selector_input = "discovery_expression_actual_nmf_input",
        selector_input_n_genes_before_zero_variance = nrow(discovery_expression),
        selector_input_n_genes_after_zero_variance = sum(keep),
        selector_input_n_units = ncol(discovery_expression),
        n_singular_values = length(dg$sv),
        n_sv_above_threshold = as.integer(k_signal),
        dg_k_min2 = as.integer(dg$k),
        beta = unname(dg$beta),
        omega = unname(dg$omega),
        threshold = unname(dg$threshold),
        sigma_median = unname(dg$sigma_median)
      )
    )
    k_diagnostic <- dg_audit$diagnostic
    n_units <- ncol(discovery_expression)
    n_dg_genes <- dg_audit$audit$selector_input_n_genes_after_zero_variance
    k_cap <- max(2L, min(
      50L, floor(0.8 * n_units), n_dg_genes - 1L, n_units - 1L
    ))
    k_floor <- min(5L, k_cap)
    k_raw <- as.integer(k_diagnostic$k)
    k <- min(max(k_raw, k_floor), k_cap)
    k_selection <- c(
      list(
        method = "bounded_dg_floor5_cap50_frac0.8",
        requested = "bounded_dg",
        k_signal = dg_audit$audit$n_sv_above_threshold,
        k_raw = k_raw,
        k_floor = as.integer(k_floor),
        k_cap = as.integer(k_cap),
        k_selected = as.integer(k),
        floor_bound = isTRUE(k_raw < k_floor),
        cap_bound = isTRUE(k_raw > k_cap),
        k_max_cap = 50L,
        k_max_fraction = 0.8
      ),
      dg_audit$audit
    )
  }
  k_max <- min(nrow(discovery_expression) - 1L, ncol(discovery_expression) - 1L)
  if (k_max < 2L) stop("NMF discovery requires at least three genes and units")
  k <- max(2L, min(as.integer(k), k_max))
  if (is.null(k_selection)) {
    fixed_k_clipped <- as.integer(k_request) != as.integer(k)
    if (fixed_k_clipped) {
      warning("Requested fixed NMF rank ", k_request, " was clipped to ", k,
              " by the actual discovery matrix dimensions (maximum ",
              k_max, ").", call. = FALSE)
    }
    k_selection <- list(
      method = "fixed_integer",
      requested = k_request,
      k_selected = as.integer(k),
      dimensional_cap = as.integer(k_max),
      clipped = fixed_k_clipped,
      selector_input = "discovery_expression_actual_nmf_input",
      selector_input_n_genes_before_zero_variance = nrow(discovery_expression),
      selector_input_n_genes_after_zero_variance = NA_integer_,
      selector_input_n_units = ncol(discovery_expression)
    )
  }
  list(k = k, k_request = k_request, k_diagnostic = k_diagnostic, k_selection = k_selection)
}
