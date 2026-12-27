#####################################################
############## NNLS checks and retries ##############
#####################################################

.ps_nc_check_nnls_kkt <- function(C, X, coef, gram = NULL) {
  G <- if (is.null(gram)) as.matrix(Matrix::crossprod(C)) else gram
  B <- as.matrix(Matrix::crossprod(C, X))
  gradient <- G %*% coef - B
  scales <- pmax(apply(abs(B), 2L, max), apply(abs(G) %*% abs(coef), 2L, max), .Machine$double.xmin)
  projected <- ifelse(coef > 0, gradient, pmin(gradient, 0))
  relative <- apply(abs(projected), 2L, max) / scales
  primal <- apply(coef, 2L, min) >= -1e-10 * pmax(1, apply(abs(coef), 2L, max))
  sample_pass <- primal & is.finite(relative) & relative <= 1e-7
  list(pass = all(sample_pass), tolerance = 1e-7, nonnegative_tolerance = 1e-10,
       max_relative_projected_gradient = max(relative),
       per_sample_relative_projected_gradient = relative,
       per_sample_pass = sample_pass, primal_pass = all(primal))
}

.ps_nc_try_nnls <- function(operation, cores, args, C, X, gram = NULL, worker = NULL,
                             kkt_dictionary = NULL) {
  tryCatch({
    value <- if (is.null(worker)) .ps_sw_call_solver(operation, cores, args) else worker$run(args)
    if (!is.matrix(value) || !identical(dim(value), c(ncol(C), ncol(X))) || any(!is.finite(value)))
      stop("INVALID_COEFFICIENTS: dimensions or finite values")
    if (any(value < 0)) stop("INVALID_COEFFICIENTS: negative values")
    kkt <- .ps_nc_check_nnls_kkt(if (is.null(kkt_dictionary)) C else kkt_dictionary, X, value, gram)
    if (!isTRUE(kkt$pass)) stop("KKT_FAILURE: projected gradient exceeds tolerance")
    list(value = value, error = NULL, kkt = kkt, reason = NA_character_)
  }, error = function(e) {
    if (inherits(e, "ps_native_control_error") && !inherits(e, "ps_native_worker_exit")) stop(e)
    list(value = NULL, error = conditionMessage(e), kkt = NULL,
         reason = if (inherits(e, "ps_native_worker_exit")) "NATIVE_WORKER_EXIT" else
           "BACKEND_OR_VALIDATION_FAILURE")
  })
}

.ps_nc_retry_nnls <- function(C, X, cores, first_error, operation, worker = NULL, gram = NULL) {
  if (operation == "bppnnls_prod") {
    G <- if (is.null(gram)) as.matrix(Matrix::crossprod(C)) else gram
    B <- as.matrix(Matrix::crossprod(C, X))
    result <- .ps_nc_try_nnls(operation, cores, if (is.null(worker)) list(G, B) else list(B),
                               C, X, gram = gram, worker = worker)
  } else {
    C <- as.matrix(C)
    X <- as.matrix(X)
    result <- .ps_nc_try_nnls(operation, cores, list(C, X), C, X)
  }
  if (!is.null(result$error)) stop("Both NNLS backends failed; first: ", first_error,
                                    "; alternate: ", result$error, call. = FALSE)
  result
}

###############################################################
############## Dictionary weights and allocation ##############
###############################################################

# Accumulate gene overlap counts before weighting each row of the binary dictionary.
.ps_da_build_dictionary <- function(gene_sets, genes, overlap_alpha = 0) {
  genes <- as.character(genes)
  hits <- .ps_gs_map(gene_sets, genes)
  keep <- lengths(hits) > 0L
  if (!any(keep)) {
    stop("No pathway has a matching gene in the expression matrix.")
  }
  if (!all(keep)) {
    message("Removed ", sum(!keep), " pathways with no matching genes.")
    hits <- hits[keep]
  }
  out <- Matrix::sparseMatrix(
    i = match(unlist(hits, use.names = FALSE), genes),
    j = rep.int(seq_along(hits), lengths(hits)),
    x = 1, dims = c(length(genes), length(hits)),
    dimnames = list(genes, names(hits))
  )
  observed_counts <- as.numeric(Matrix::rowSums(out > 0))
  names(observed_counts) <- genes
  counts <- observed_counts
  counts[counts < 1] <- 1

  if (overlap_alpha > 0) {
    out <- Matrix::Diagonal(x = 1 / (counts ^ overlap_alpha)) %*% out
    dimnames(out) <- list(genes, colnames(out))
  }
  # A finite exponent can underflow a positive column to zero.
  if (any(!is.finite(out@x)) ||
      any(as.numeric(Matrix::colSums(out != 0)) == 0)) {
    stop("Dictionary contains an empty or non-finite column after overlap weighting.")
  }
  attr(out, "overlap_counts") <- counts
  out
}


# Convert coefficients to fitted L1 contribution using the dictionary column mass.
.ps_da_contribution_mass <- function(activity_matrix, dictionary) {
  activity_matrix <- as.matrix(activity_matrix)
  dictionary <- dictionary[, colnames(activity_matrix), drop = FALSE]
  l1 <- as.numeric(Matrix::colSums(abs(dictionary)))
  names(l1) <- colnames(activity_matrix)
  if (any(!is.finite(l1))) {
    stop("dictionary column L1 mass is non-finite.")
  }
  out <- sweep(activity_matrix, 2, l1, "*")
  if (any(!is.finite(out))) {
    stop("contribution mass is non-finite.")
  }
  out
}

# Cap fitted gene contributions proportionally at the observed expression.
# The remainder is the nonnegative residual.
.ps_da_closed_allocation <- function(
    expr_matrix,
    activity_matrix,
    dictionary,
    residual_name = "Unallocated_Residual",
    chunk_size = 256L
) {
  activity_matrix <- as.matrix(activity_matrix)[colnames(expr_matrix), , drop = FALSE]
  D0 <- dictionary[, colnames(activity_matrix), drop = FALSE]
  # Extra expression genes remain on X's axis and contribute to residual mass.
  extra_expression_genes <- setdiff(rownames(expr_matrix), rownames(D0))
  shared_genes <- intersect(rownames(expr_matrix), rownames(D0))
  D <- Matrix::Matrix(
    0,
    nrow = nrow(expr_matrix),
    ncol = ncol(activity_matrix),
    sparse = TRUE,
    dimnames = list(rownames(expr_matrix), colnames(activity_matrix))
  )
  if (length(shared_genes)) {
    D[shared_genes, ] <- D0[shared_genes, , drop = FALSE]
  }

  n <- nrow(activity_matrix)
  p <- ncol(activity_matrix)
  component_mass <- matrix(
    0, nrow = n, ncol = p,
    dimnames = dimnames(activity_matrix)
  )
  input_l1 <- fitted_l1 <- allocated_fit_l1 <- positive_residual_l1 <-
    overshoot_l1 <- numeric(n)
  chunks <- split(seq_len(n), ceiling(seq_len(n) / chunk_size))
  for (idx in chunks) {
    sample_names <- rownames(activity_matrix)[idx]
    X <- as.matrix(expr_matrix[, sample_names, drop = FALSE])
    A <- activity_matrix[idx, , drop = FALSE]
    fitted <- as.matrix(D %*% t(A))
    scale <- matrix(0, nrow = nrow(fitted), ncol = ncol(fitted),
                    dimnames = dimnames(fitted))
    positive_fit <- fitted > 0
    scale[positive_fit] <- pmin(1, X[positive_fit] / fitted[positive_fit])
    allocated_column_l1 <- as.matrix(Matrix::crossprod(D, scale))
    component_mass[idx, ] <- A * t(allocated_column_l1)

    input_l1[idx] <- colSums(X)
    fitted_l1[idx] <- colSums(fitted)
    allocated_fit_l1[idx] <- rowSums(component_mass[idx, , drop = FALSE])
    positive_residual_l1[idx] <- colSums(pmax(X - fitted, 0))
    overshoot_l1[idx] <- colSums(pmax(fitted - X, 0))
  }

  residual_l1 <- input_l1 - allocated_fit_l1
  tolerance <- 100 * .Machine$double.eps * pmax(1, input_l1)
  if (any(residual_l1 < -tolerance)) {
    stop("Closed allocation failed: fitted allocated mass exceeded input mass.")
  }
  residual_l1 <- pmax(residual_l1, 0)
  mass_matrix <- cbind(component_mass, residual_l1)
  colnames(mass_matrix)[ncol(mass_matrix)] <- residual_name
  total <- rowSums(mass_matrix)
  proportion_matrix <- matrix(
    0, nrow = nrow(mass_matrix), ncol = ncol(mass_matrix),
    dimnames = dimnames(mass_matrix)
  )
  positive_total <- total > 0
  if (any(positive_total)) {
    proportion_matrix[positive_total, ] <- sweep(
      mass_matrix[positive_total, , drop = FALSE],
      1, total[positive_total], "/"
    ) * 100
  }
  exact_positive <- is.finite(input_l1) & input_l1 > 0
  allocated_fraction_exact_positive <- residual_fraction_exact_positive <-
    rep(NA_real_, length(input_l1))
  if (any(exact_positive)) {
    allocated_fraction_exact_positive[exact_positive] <-
      allocated_fit_l1[exact_positive] / input_l1[exact_positive]
    residual_fraction_exact_positive[exact_positive] <-
      residual_l1[exact_positive] / input_l1[exact_positive]
  }
  diagnostics <- data.frame(
    sample = rownames(activity_matrix),
    input_l1 = input_l1,
    fitted_reconstruction_l1 = fitted_l1,
    allocated_fit_l1 = allocated_fit_l1,
    unallocated_residual_l1 = residual_l1,
    positive_residual_l1 = positive_residual_l1,
    overshoot_l1 = overshoot_l1,
    allocated_fraction = allocated_fit_l1 / pmax(input_l1, .Machine$double.eps),
    residual_fraction = residual_l1 / pmax(input_l1, .Machine$double.eps),
    diagnostic_fraction_denominator = pmax(input_l1, .Machine$double.eps),
    diagnostic_fraction_status = ifelse(
      !is.finite(input_l1), "nonfinite_input_not_estimable",
      ifelse(input_l1 == 0, "zero_input_not_estimable",
             ifelse(input_l1 < .Machine$double.eps,
                    "small_positive_stabilized", "exact_positive"))
    ),
    allocated_fraction_exact_positive = allocated_fraction_exact_positive,
    residual_fraction_exact_positive = residual_fraction_exact_positive,
    closure_error = total - input_l1,
    stringsAsFactors = FALSE
  )
  definition <- list(
    expression_scale = "input_matrix_scale",
    component_rule = "gene-wise fitted contributions capped proportionally at observed expression",
    residual_rule = "observed L1 mass not allocated to capped fitted components",
    residual_name = residual_name,
    another_solver_fit = FALSE
  )
  if (length(extra_expression_genes)) {
    definition$extra_expression_genes <- extra_expression_genes
  }
  list(
    mass_matrix = mass_matrix,
    proportion_matrix = proportion_matrix,
    diagnostics = diagnostics,
    definition = definition
  )
}

#################################################
############## Direct NNLS fitting ##############
#################################################

.ps_fd_solve_direct_nnls <- function(expression, dictionary, num_cores = 1L,
                                     worker = NULL, gram = NULL, return_provenance = FALSE,
                                     worker_state = NULL, allow_fallback = TRUE) {
  X <- as.matrix(expression)
  storage.mode(X) <- "double"
  C <- as.matrix(dictionary)
  storage.mode(C) <- "double"
  kkt_dictionary <- if (inherits(dictionary, "sparseMatrix")) dictionary else C
  if (is.null(gram) && inherits(dictionary, "sparseMatrix"))
    gram <- as.matrix(Matrix::crossprod(C))
  if (!is.null(worker_state) && isTRUE(worker_state$needs_direct_start)) {
    worker_state$direct_worker <- .ps_sw_start_solver_worker("bppnnls", num_cores, fixed_args = list(C))
    worker_state$needs_direct_start <- FALSE
  }
  if (!is.null(worker_state) && !is.null(worker_state$direct_worker)) worker <- worker_state$direct_worker
  use_alternate <- !is.null(worker_state) && identical(worker_state$backend, "bppnnls_prod")
  if (use_alternate) {
    backend <- "bppnnls_prod"
    args <- list(as.matrix(Matrix::crossprod(C, X)))
    worker <- worker_state$worker
  } else {
    backend <- "bppnnls"
    args <- if (is.null(worker)) list(C, X) else list(X)
  }
  attempt <- .ps_nc_try_nnls(backend, num_cores, args, C, X, gram = gram,
    worker = worker, kkt_dictionary = kkt_dictionary)
  failure_reason <- attempt$reason
  failure_message <- attempt$error
  if (!is.null(failure_message) && !allow_fallback) {
    stop("Direct NNLS fit failed: ", failure_message, call. = FALSE)
  }
  if (is.null(failure_message) && use_alternate) {
    failure_reason <- worker_state$first_reason
    failure_message <- worker_state$first_error
  } else if (!is.null(failure_message) && use_alternate) {
    worker_state$worker$close()
    worker_state$worker <- NULL
    worker_state$backend <- "bppnnls"
    worker_state$needs_direct_start <- TRUE
    backend <- "bppnnls"
    attempt <- .ps_nc_retry_nnls(C, X, num_cores, failure_message, backend)
  } else if (!is.null(failure_message)) {
    alt_worker <- NULL
    if (!is.null(worker_state)) {
      if (!is.null(worker_state$direct_worker)) {
        worker_state$direct_worker$close()
        worker_state$direct_worker <- NULL
      }
      worker_state$worker <- .ps_sw_start_solver_worker("bppnnls_prod", num_cores, fixed_args = list(gram))
      worker_state$backend <- "bppnnls_prod"
      worker_state$first_error <- attempt$error
      worker_state$first_reason <- attempt$reason
      alt_worker <- worker_state$worker
    }
    attempt <- .ps_nc_retry_nnls(C, X, num_cores, failure_message, "bppnnls_prod",
                                  worker = alt_worker, gram = gram)
    backend <- "bppnnls_prod"
  }
  out <- t(attempt$value)
  dimnames(out) <- list(colnames(expression), colnames(dictionary))
  if (return_provenance) attr(out, "nnls_provenance") <- list(backend = backend,
    fallback_reason = failure_reason, fallback_error = failure_message, kkt = attempt$kkt)
  out
}

.ps_fd_direct_blocks <- function(expression, blocks, dictionary, num_cores) {
  sparse_error <- NULL
  if (isTRUE(getOption("PathwaySpectra.experimental_sparse_active", FALSE))) {
    attempt <- tryCatch(.ps_fd_sparse_blocks(expression, blocks, dictionary), error = identity)
    if (!inherits(attempt, "error")) return(attempt)
    sparse_error <- conditionMessage(attempt)
    warning("Reverting to direct PS NNLS: ", sparse_error, call. = FALSE)
  }

  # Retry all blocks together so a fit never mixes solvers.
  activity <- .ps_fd_fit_nnls_blocks(
    expression, blocks,
    function(x) .ps_fd_solve_direct_nnls(
      x, dictionary, num_cores = num_cores, return_provenance = TRUE,
      allow_fallback = FALSE
    ),
    "nnls_provenance", "backend", "bppnnls"
  )
  if (!is.null(sparse_error)) {
    attr(activity, "nnls_provenance")$sparse_error <- sparse_error
  }
  activity
}

# Each column is an independent fit. Blocking bounds the dense right-hand side.
.ps_fd_split_nnls_blocks <- function(expression) {
  n_units <- ncol(expression)
  rhs_limit <- max(2L, min(1024L, floor(128 * 2^20 / (8 * nrow(expression)))))
  n_blocks <- ceiling(n_units / rhs_limit)
  # Balance contiguous blocks so a large fit does not end in a one-column solve.
  sizes <- rep.int(n_units %/% n_blocks, n_blocks)
  sizes[seq_len(n_units %% n_blocks)] <- sizes[seq_len(n_units %% n_blocks)] + 1L
  ends <- cumsum(sizes)
  Map(seq.int, ends - sizes + 1L, ends)
}

.ps_fd_fit_nnls_blocks <- function(expression, blocks, solve, provenance_name,
                                backend_name, required_backend) {
  estimates <- if (length(blocks) == 1L) {
    list(solve(expression))
  } else {
    lapply(blocks, function(index) solve(expression[, index, drop = FALSE]))
  }
  provenance <- lapply(estimates, attr, which = provenance_name, exact = TRUE)
  unexpected <- which(!vapply(provenance, function(report) {
    identical(report[[backend_name]], required_backend)
  }, logical(1)))
  if (length(unexpected)) {
    index <- unexpected[[1L]]
    reason <- provenance[[index]]$fallback_error
    stop("NNLS fit block ", index, " did not return the required ", required_backend,
         " solution.", if (!is.null(reason) && !is.na(reason)) paste0(" ", reason),
         call. = FALSE)
  }
  if (length(blocks) == 1L) return(estimates[[1L]])

  reference <- provenance[[1L]]
  contract <- setdiff(names(reference), "kkt")
  if (!all(vapply(provenance, function(report) {
        identical(report[contract], reference[contract]) && isTRUE(report$kkt$pass)
      }, logical(1)))) {
    stop("NNLS fit blocks returned inconsistent solver or KKT diagnostics.", call. = FALSE)
  }

  checks <- lapply(provenance, `[[`, "kkt")
  kkt <- reference$kkt
  kkt$per_sample_relative_projected_gradient <- do.call(
    c, lapply(checks, `[[`, "per_sample_relative_projected_gradient")
  )
  kkt$per_sample_pass <- do.call(c, lapply(checks, `[[`, "per_sample_pass"))
  kkt$max_relative_projected_gradient <- max(kkt$per_sample_relative_projected_gradient)
  kkt$primal_pass <- all(vapply(checks, `[[`, logical(1), "primal_pass"))
  kkt$pass <- all(kkt$per_sample_pass)
  reference$kkt <- kkt

  output <- do.call(rbind, estimates)
  attr(output, provenance_name) <- reference
  output
}

####################################################
############## Sparse active-set NNLS ##############
####################################################

.ps_fd_sparse_blocks <- function(expression, blocks, dictionary) {
  if (!inherits(dictionary, "dgCMatrix")) stop("Expected a sparse CSC dictionary.")
  gram <- Matrix::crossprod(dictionary)
  factors <- new.env(parent = emptyenv())
  .ps_fd_fit_nnls_blocks(
    expression, blocks,
    function(x) .ps_fd_sparse_nnls(x, dictionary, gram, factors),
    "nnls_provenance", "backend", "sparse_active"
  )
}

.ps_fd_sparse_nnls <- function(x, dictionary, gram, factors) {
  n_samples <- ncol(x)
  n_programs <- ncol(dictionary)
  if (max(nrow(x), n_programs) * as.double(n_samples) > .Machine$integer.max) {
    stop("Sparse NNLS block exceeds native indexing limits.")
  }
  rhs <- as.matrix(Matrix::crossprod(dictionary, x))
  warm <- .C(
    C_solvecd, nrow(dictionary), n_programs, n_samples, dictionary@p, dictionary@i,
    dictionary@x, as.double(t(as.matrix(x))), A = double(n_samples * n_programs),
    0L, 160L, 1e-12
  )
  coef <- t(matrix(warm$A, n_samples, n_programs))
  active <- coef > 0
  pending <- seq_len(n_samples)
  scale <- pmax(apply(abs(rhs), 2, max), .Machine$double.xmin)
  tolerance <- 64 * .Machine$double.eps * scale

  # Repeat the restricted solve only for samples whose active set changed.
  for (iteration in seq_len(24L)) {
    for (sample_id in pending) {
      support <- which(active[, sample_id])
      coef[, sample_id] <- 0
      if (!length(support)) next
      factor <- .ps_fd_support_factor(gram, support, factors)
      target <- rhs[support, sample_id, drop = FALSE]
      coef[support, sample_id] <- as.numeric(Matrix::solve(factor, target, system = "A"))
    }
    gradient <- as.matrix(gram %*% coef) - rhs
    updated <- (coef > 0) | (!active & gradient < rep(-tolerance, each = n_programs))
    pending <- which(colSums(updated != active) > 0L)
    active <- updated
    if (!length(pending)) break
  }

  if (length(pending) || any(!is.finite(coef)) || any(coef < 0)) stop("Unstable support")
  cutoff <- 64 * .Machine$double.eps * apply(coef, 2, max)
  coef[coef <= rep(cutoff, each = n_programs)] <- 0
  kkt <- .ps_nc_check_nnls_kkt(dictionary, x, coef, gram = gram)
  if (!isTRUE(kkt$pass)) stop("Sparse solution failed KKT")
  activity <- t(coef)
  dimnames(activity) <- list(colnames(x), colnames(dictionary))
  attr(activity, "nnls_provenance") <- list(
    backend = "sparse_active", fallback_reason = NULL, fallback_error = NULL, kkt = kkt
  )
  activity
}

.ps_fd_support_factor <- function(gram, support, factors) {
  # Within one fit, reuse a factor only when the actual indices also match.
  key <- digest::digest(support, algo = "xxhash64")
  cached <- factors[[key]]
  if (!is.null(cached) && identical(cached$idx, support)) return(cached$factor)

  factor <- Matrix::Cholesky(gram[support, support, drop = FALSE], LDL = FALSE, super = FALSE)
  if (length(factors) < 96L) factors[[key]] <- list(idx = support, factor = factor)
  factor
}
