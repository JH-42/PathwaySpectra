##########################################
############## Input checks ##############
##########################################

.ps_fd_check_counts <- function(counts, label = "counts") {
  if ((!is.matrix(counts) && !inherits(counts, "Matrix")) ||
      is.null(rownames(counts)) || is.null(colnames(counts))) {
    stop(label, " must be a genes-by-units matrix with row and column names")
  }
  if (anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts))) {
    stop(label, " row and column names must be unique")
  }
  if (!nrow(counts) || !ncol(counts)) stop(label, " must be non-empty")
  values <- if (inherits(counts, "Matrix") && "x" %in% methods::slotNames(counts)) {
    methods::slot(counts, "x")
  } else {
    as.numeric(counts)
  }
  if (any(!is.finite(values)) || any(values < 0)) {
    stop(label, " must contain finite non-negative raw counts")
  }
  if (length(values) && any(abs(values - round(values)) > .ps_raw_count_tolerance)) {
    stop(label, " must be integer-like raw counts, not normalized expression")
  }
  library_size <- as.numeric(Matrix::colSums(counts))
  if (any(!is.finite(library_size) | library_size <= 0)) {
    stop(label, " contains an empty analysis unit")
  }
  counts
}

.ps_fd_check_log_expression <- function(
    expression,
    label = "log2(CPM/TPM + 1) expression"
) {
  if ((!is.matrix(expression) && !inherits(expression, "Matrix")) ||
      is.null(rownames(expression)) || is.null(colnames(expression))) {
    stop(label, " must be a genes-by-samples matrix with row and column names")
  }
  if (anyDuplicated(rownames(expression)) || anyDuplicated(colnames(expression))) {
    stop(label, " row and column names must be unique")
  }
  if (!nrow(expression) || !ncol(expression)) stop(label, " must be non-empty")
  values <- if (inherits(expression, "Matrix") &&
                "x" %in% methods::slotNames(expression)) {
    methods::slot(expression, "x")
  } else {
    as.numeric(expression)
  }
  if (any(!is.finite(values)) || any(values < 0)) {
    stop(label, " must contain finite non-negative log-expression values")
  }
  sample_mass <- as.numeric(Matrix::colSums(expression))
  empty <- !is.finite(sample_mass) | sample_mass <= 0
  if (any(empty)) {
    stop(label, " contains an empty sample: ",
         paste(utils::head(colnames(expression)[empty], 5L), collapse = ", "),
         ".", call. = FALSE)
  }
  expression
}

.ps_fd_align_unit_ids <- function(x, unit_ids, label) {
  if (length(x) != length(unit_ids)) {
    stop(label, " must have one value per count-matrix column")
  }
  if (!is.null(names(x))) {
    missing <- setdiff(unit_ids, names(x))
    if (length(missing)) stop(label, " is missing named units")
    x <- x[unit_ids]
  }
  x <- as.character(x)
  if (anyNA(x) || any(!nzchar(x))) stop(label, " contains missing or empty values")
  stats::setNames(x, unit_ids)
}

.ps_fd_check_sample_patients <- function(sample_id, patient_id) {
  sample_patient <- tapply(patient_id, sample_id, function(x) unique(x))
  if (any(lengths(sample_patient) != 1L)) {
    stop("each sample must map to exactly one patient")
  }
  invisible(TRUE)
}

.ps_fd_check_known_gene_sets <- function(known_gene_sets) {
  reserved <- grepl("^(Unknown(_Core)?_|Background_noncore$|Unallocated_Residual$|Noise)",
                    names(known_gene_sets))
  if (any(reserved)) {
    stop("Known pathway names use a reserved tau component name: ",
         paste(names(known_gene_sets)[reserved], collapse = ", "))
  }
  out <- lapply(known_gene_sets, function(x) unique(as.character(x[!is.na(x) & nzchar(x)])))
  out
}

####################################################
############## Expression preparation ##############
####################################################

.ps_fd_bounded_row_variance <- function(x, max_dense_bytes = 64 * 1024^2) {
  nr <- nrow(x)
  result <- stats::setNames(numeric(nr), rownames(x))
  if (!nr) return(result)
  bytes_per_row <- 8 * max(1, as.double(ncol(x)))
  block_rows <- as.integer(min(nr, max(1, floor(max_dense_bytes / bytes_per_row))))
  for (start in seq.int(1L, nr, by = block_rows)) {
    end <- min(nr, start + block_rows - 1L)
    block <- as.matrix(x[start:end, , drop = FALSE])
    result[start:end] <- apply(block, 1, stats::var)
    rm(block)
  }
  result
}

.ps_fd_hvg_names <- function(variance, genes, n) {
  ranked <- order(-variance, genes, method = "radix")
  genes[ranked[seq_len(min(as.integer(n), length(ranked)))]]
}

.ps_fd_log_cpm <- function(counts, scale_factor = 1e6) {
  lib <- if (inherits(counts, "Matrix")) Matrix::colSums(counts) else colSums(counts)
  out <- Matrix::Matrix(counts, sparse = TRUE) %*%
    Matrix::Diagonal(x = as.numeric(scale_factor) / as.numeric(lib))
  dimnames(out) <- dimnames(counts)
  out@x <- .ps_pp_log2(out@x + 1)
  out
}

.ps_fd_projection_expression <- function(
    counts,
    normalization_genes,
    solver_genes,
    scale_factor = 1e6
) {
  normalization_genes <- unique(as.character(normalization_genes))
  solver_genes <- unique(as.character(solver_genes))
  shared_normalization <- intersect(normalization_genes, rownames(counts))
  if (!length(shared_normalization)) {
    stop("Provide projection counts containing genes used to normalize the original fit.")
  }
  library_size <- Matrix::colSums(
    Matrix::Matrix(counts[shared_normalization, , drop = FALSE], sparse = TRUE)
  )
  if (any(!is.finite(library_size) | library_size <= 0)) {
    stop("Each projected sample must have a positive total count across the genes used for normalization.")
  }
  expression <- Matrix::Matrix(
    0, nrow = length(solver_genes), ncol = ncol(counts), sparse = TRUE,
    dimnames = list(solver_genes, colnames(counts))
  )
  shared_solver <- intersect(solver_genes, rownames(counts))
  if (length(shared_solver)) {
    observed <- Matrix::Matrix(counts[shared_solver, , drop = FALSE], sparse = TRUE) %*%
      Matrix::Diagonal(x = as.numeric(scale_factor) / as.numeric(library_size))
    observed@x <- .ps_pp_log2(observed@x + 1)
    if (identical(shared_solver, solver_genes) &&
        inherits(expression, "dgCMatrix") && inherits(observed, "dgCMatrix")) {
      # Match sparse count rows to the dictionary's gene order.
      dimnames(observed) <- dimnames(expression)
      expression <- Matrix::drop0(observed)
    } else {
      expression[shared_solver, ] <- observed
    }
  }
  list(
    expression = expression,
    shared_solver_genes = shared_solver,
    missing_solver_genes = setdiff(solver_genes, rownames(counts)),
    shared_normalization_genes = shared_normalization,
    missing_normalization_genes = setdiff(normalization_genes, rownames(counts)),
    ignored_input_genes = setdiff(rownames(counts), normalization_genes),
    library_size = as.numeric(library_size)
  )
}

.ps_fd_check_gene_detection <- function(
    counts,
    sample_id,
    minimum_count,
    minimum_fraction,
    minimum_samples
) {
  samples <- sort(unique(sample_id))
  fraction_matrix <- matrix(
    0, nrow = nrow(counts), ncol = length(samples),
    dimnames = list(rownames(counts), samples)
  )
  for (i in seq_along(samples)) {
    idx <- which(sample_id == samples[i])
    fraction_matrix[, i] <- as.numeric(
      Matrix::rowMeans(counts[, idx, drop = FALSE] >= minimum_count)
    )
  }
  detected_samples <- rowSums(fraction_matrix >= minimum_fraction)
  effective_minimum_samples <- min(as.integer(minimum_samples), length(samples))
  pass <- detected_samples >= effective_minimum_samples
  detection_min <- apply(fraction_matrix, 1, min)
  detection_max <- apply(fraction_matrix, 1, max)
  detection_mean <- rowMeans(fraction_matrix)
  list(
    pass = stats::setNames(pass, rownames(counts)),
    fraction = fraction_matrix,
    diagnostics = data.frame(
      gene = rownames(counts),
      n_samples_detected = as.integer(detected_samples),
      detection_fraction_min = detection_min,
      detection_fraction_mean = detection_mean,
      detection_fraction_max = detection_max,
      detection_pass = pass,
      stringsAsFactors = FALSE
    ),
    effective_minimum_samples = effective_minimum_samples
  )
}

##########################################################
############## Component roles and coverage ##############
##########################################################

.ps_fd_make_component_roles <- function(known, unknown) {
  data.frame(
    component = c(names(known), names(unknown), "Background_noncore", "Unallocated_Residual"),
    role = c(
      rep("known", length(known)), rep("unknown", length(unknown)),
      "background", "unallocated"
    ),
    fitted = c(
      rep(TRUE, length(known) + length(unknown) + 1L), FALSE
    ),
    eligible_known_denominator = c(
      rep(TRUE, length(known)), rep(FALSE, length(unknown) + 2L)
    ),
    stringsAsFactors = FALSE
  )
}

.ps_fd_known_gene_coverage <- function(
    fit,
    projected_gene_names,
    minimum_required
) {
  identity <- fit$known_gene_sets_identity
  active <- fit$known_gene_sets_active
  if (!is.list(identity) || is.null(names(identity)) ||
      !is.list(active) || is.null(names(active))) {
    stop("The fit must include the original and active member genes for each Known pathway.")
  }
  minimum_required <- as.numeric(minimum_required)[1L]
  if (!is.finite(minimum_required) || minimum_required <= 0 ||
      minimum_required > 1) {
    stop("minimum_required must be in (0, 1]")
  }
  projected_gene_names <- unique(as.character(projected_gene_names))
  components <- names(identity)
  rows <- lapply(components, function(component) {
    identity_genes <- unique(as.character(identity[[component]]))
    active_genes <- if (component %in% names(active)) {
      unique(as.character(active[[component]]))
    } else character()
    projected_genes <- intersect(active_genes, projected_gene_names)
    fraction <- if (length(active_genes)) {
      length(projected_genes) / length(active_genes)
    } else 0
    estimable <- length(active_genes) > 0L && fraction >= minimum_required
    data.frame(
      component = component,
      identity_genes = length(identity_genes),
      active_fit_genes = length(active_genes),
      projected_genes = length(projected_genes),
      coverage_fraction = fraction,
      minimum_required = minimum_required,
      estimable = estimable,
      status = if (!length(active_genes)) {
        "inactive_in_fit"
      } else if (estimable) {
        "estimable"
      } else {
        "below_minimum"
      },
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.ps_fd_allocation_coords <- function(raw_activity, contribution, closed, roles) {
  known_columns <- roles$component[roles$role == "known"]
  missing_raw <- setdiff(known_columns, colnames(raw_activity))
  missing_contribution <- setdiff(known_columns, colnames(contribution))
  if (length(missing_raw) || length(missing_contribution)) {
    stop("Known pathway names in the fit and projected matrices differ.")
  }
  coefficient_share <- .ps_ks_compute_known_share(raw_activity, known_columns)
  contribution_share <- .ps_ks_compute_known_share(contribution, known_columns)

  closed_known <- closed$proportion_matrix[, known_columns, drop = FALSE]
  list(
    coefficient_within_known = coefficient_share$share_percent,
    contribution_within_known = contribution_share$share_percent,
    closed_input_known = closed_known,
    closed_input_ledger = closed$proportion_matrix,
    known_columns = known_columns,
    units = "percent",
    nonalpha_coefficient_within_known = coefficient_share,
    nonalpha_contribution_within_known = contribution_share
  )
}

###################################################
############## Dictionary projection ##############
###################################################

# Project counts using the fitted normalization and dictionary. No discovery runs here.
.ps_fd_project_dictionary <- function(
    counts,
    fit,
    sample_id = NULL,
    patient_id = sample_id,
    unit_id = colnames(counts),
    chunk_size = 256L,
    num_cores = 1L,
    minimum_gene_coverage = 0.80,
    unit_type = c("generic", "cell", "metacell", "sample", "patient_pseudobulk")
) {
  unit_type <- match.arg(unit_type)
  counts <- .ps_fd_check_counts(counts)
  if (!inherits(fit, "ps_tau_sc_fit") || is.null(fit$dictionary_matrix) ||
      !is.data.frame(fit$component_roles) || is.null(fit$solver_genes) ||
      is.null(fit$parameters$cpm_scale)) {
    stop("Supply a ps_tau_sc_fit object with its dictionary, component roles, solver genes and normalization scale.")
  }
  if (!identical(rownames(fit$dictionary_matrix), as.character(fit$solver_genes))) {
    stop("The fitted dictionary rows must match the solver genes in order.")
  }
  fitted_components <- colnames(fit$dictionary_matrix)
  role_components <- fit$component_roles$component
  if (is.null(fitted_components) || is.null(fit$component_roles$role) ||
      anyDuplicated(fitted_components) || anyDuplicated(role_components) ||
      !setequal(role_components, c(fitted_components, "Unallocated_Residual"))) {
    stop("The component roles must match the fitted dictionary columns and Unallocated_Residual.")
  }
  chunk_size <- as.integer(chunk_size)[1L]
  num_cores <- as.integer(num_cores)[1L]
  if (is.na(chunk_size) || chunk_size < 1L || is.na(num_cores) || num_cores < 1L) {
    stop("chunk_size and num_cores must be positive integers")
  }
  minimum_gene_coverage <- as.numeric(minimum_gene_coverage)[1L]
  if (!is.finite(minimum_gene_coverage) || minimum_gene_coverage <= 0 ||
      minimum_gene_coverage > 1) {
    stop("minimum_gene_coverage must be in (0, 1]")
  }
  unit_id <- as.character(unit_id)
  if (length(unit_id) != ncol(counts) || anyNA(unit_id) || any(!nzchar(unit_id)) ||
      anyDuplicated(unit_id)) {
    stop("unit_id must contain one unique non-empty value per count column")
  }
  colnames(counts) <- unit_id
  sample_id <- if (is.null(sample_id)) {
    stats::setNames(unit_id, unit_id)
  } else .ps_fd_align_unit_ids(sample_id, unit_id, "sample_id")
  patient_id <- if (is.null(patient_id)) {
    stats::setNames(sample_id, unit_id)
  } else .ps_fd_align_unit_ids(patient_id, unit_id, "patient_id")
  .ps_fd_check_sample_patients(sample_id, patient_id)

  normalization_genes <- fit$normalization_genes
  if (is.null(normalization_genes)) {
    stop("Use a fit that includes the genes used for normalization.")
  }
  prepared <- .ps_fd_projection_expression(
    counts = counts,
    normalization_genes = normalization_genes,
    solver_genes = fit$solver_genes,
    scale_factor = fit$parameters$cpm_scale
  )
  normalization_coverage <- length(prepared$shared_normalization_genes) /
    length(normalization_genes)
  solver_coverage <- length(prepared$shared_solver_genes) / length(fit$solver_genes)
  if (normalization_coverage < minimum_gene_coverage ||
      solver_coverage < minimum_gene_coverage) {
    stop("projection gene coverage is below minimum_gene_coverage")
  }
  expression <- prepared$expression
  chunks <- split(seq_len(ncol(expression)),
                  ceiling(seq_len(ncol(expression)) / as.integer(chunk_size)))
  dictionary <- as.matrix(fit$dictionary_matrix)
  storage.mode(dictionary) <- "double"
  gram <- crossprod(dictionary)
  worker_state <- new.env(parent = emptyenv())
  worker_state$backend <- "bppnnls"
  worker_state$direct_worker <- .ps_sw_start_solver_worker(
    "bppnnls", num_cores, fixed_args = list(dictionary)
  )
  thread_policy <- worker_state$direct_worker$policy
  close_workers <- function() {
    for (name in c("worker", "direct_worker")) {
      active <- worker_state[[name]]
      if (!is.null(active)) active$close()
      worker_state[[name]] <- NULL
    }
  }
  on.exit(close_workers(), add = TRUE)
  chunk_results <- lapply(chunks, function(index) {
    .ps_fd_solve_direct_nnls(
      expression[, index, drop = FALSE], fit$dictionary_matrix,
      num_cores = num_cores, gram = gram, return_provenance = TRUE,
      worker_state = worker_state
    )
  })
  nnls_chunks <- lapply(chunk_results, attr, which = "nnls_provenance")
  activity <- do.call(rbind, chunk_results)
  close_workers()
  contribution <- .ps_da_contribution_mass(activity, fit$dictionary_matrix)
  closed <- .ps_da_closed_allocation(
    expression, activity, fit$dictionary_matrix,
    residual_name = "Unallocated_Residual"
  )
  coordinates <- .ps_fd_allocation_coords(
    activity, contribution, closed, fit$component_roles
  )
  known_projection_coverage <- .ps_fd_known_gene_coverage(
    fit = fit,
    projected_gene_names = rownames(counts),
    minimum_required = minimum_gene_coverage
  )
  unit_metadata <- data.frame(
    unit_id = unit_id,
    sample_id = unname(sample_id[unit_id]),
    patient_id = unname(patient_id[unit_id]),
    stringsAsFactors = FALSE,
    row.names = unit_id
  )
  unit_metadata$unit_type <- unit_type
  out <- list(
    schema = "PathwaySpectra_singlecell_projection_v1",
    raw_activity_matrix = activity,
    contribution_mass_matrix = contribution,
    closed_allocation_mass_matrix = closed$mass_matrix,
    closed_allocation_proportion_matrix = closed$proportion_matrix,
    closed_allocation_diagnostics = closed$diagnostics,
    closed_allocation_definition = closed$definition,
    coordinates = coordinates,
    unit_metadata = unit_metadata,
    normalized_solver_expression = expression,
    coverage = list(
      shared_solver_genes = prepared$shared_solver_genes,
      missing_solver_genes = prepared$missing_solver_genes,
      fraction_solver_genes_present = solver_coverage,
      fraction_normalization_genes_present = normalization_coverage,
      minimum_gene_coverage = minimum_gene_coverage,
      shared_normalization_genes = prepared$shared_normalization_genes,
      missing_normalization_genes = prepared$missing_normalization_genes,
      ignored_input_genes = prepared$ignored_input_genes,
      normalization_library_size = prepared$library_size
    ),
    known_projection_coverage = known_projection_coverage,
    component_roles = fit$component_roles,
    provenance = list(
      fitted_schema = fit$schema,
      solver_revision = as.character(utils::packageVersion("PathwaySpectra")),
      native_nnls_threads = thread_policy,
      nnls_chunks = nnls_chunks,
      nnls_chunk_thread_policies = lapply(nnls_chunks, function(x)
        .ps_sw_solver_threads(x$backend, num_cores)),
      unit_type = unit_type,
      nmf_refit = FALSE,
      engine = "direct",
      ridge = 0,
      resampling = "none"
    )
  )
  class(out) <- c("ps_tau_sc_projection", "list")
  out
}

################################################
############## Dictionary fitting ##############
################################################

.ps_fd_match_error <- function(...) {
  reason <- paste0(..., " Check species and gene_id_type.")
  stop(errorCondition(reason, class = c("ps_gene_match_error", "simpleError")))
}

# Require at least 10 solver genes and 5 discovery genes. Keep a nonempty background
# and check full column rank before direct NNLS.
.ps_fd_fit_dictionary <- function(
    counts,
    sample_id,
    patient_id = sample_id,
    known_gene_sets,
    k,
    tau,
    n_hvg,
    min_core_genes,
    dedup_jaccard,
    detection_min_count,
    detection_min_fraction,
    detection_min_samples,
    exclude_nmf_regex,
    seed,
    nmf_algo,
    overlap_alpha,
    num_cores,
    novelty_overlap_threshold,
    novelty_fdr,
    auto_tolerance,
    metacell_membership = NULL,
    metacell_metadata = NULL,
    input_scale = c("raw_counts", "log_expression"),
    reactome = FALSE,
    msigdb = FALSE
) {
  if (reactome && !isTRUE(getOption("PathwaySpectra.experimental_sparse_active", FALSE))) {
    message(
      "Reactome fits can take longer with the default NNLS solver. ",
      "To try the faster sparse solver, set ",
      "options(PathwaySpectra.experimental_sparse_active = TRUE) before fitting."
    )
  }
  input_scale <- match.arg(input_scale)
  fixed_recipe_requested <- list(tau=tau,min_core_genes=min_core_genes,
                                 dedup_jaccard=dedup_jaccard)
  tau <- 0.08
  min_core_genes <- 5L
  dedup_jaccard <- 0.95
  counts <- if (identical(input_scale, "raw_counts")) {
    .ps_fd_check_counts(counts)
  } else {
    .ps_fd_check_log_expression(counts)
  }
  unit_ids <- colnames(counts)
  sample_id <- .ps_fd_align_unit_ids(sample_id, unit_ids, "sample_id")
  patient_id <- .ps_fd_align_unit_ids(patient_id, unit_ids, "patient_id")
  known_identity <- .ps_fd_check_known_gene_sets(known_gene_sets)

  detection <- .ps_fd_check_gene_detection(
    counts, sample_id,
    minimum_count = detection_min_count,
    minimum_fraction = detection_min_fraction,
    minimum_samples = detection_min_samples
  )
  solver_genes <- rownames(counts)[detection$pass[rownames(counts)]]
  if (length(solver_genes) < max(10L, min_core_genes)) {
    stop("At least ", max(10L, min_core_genes), " genes must pass detection QC. ",
         length(solver_genes), " passed.", call. = FALSE)
  }
  known_active <- .ps_gs_map(known_identity, solver_genes)
  if (msigdb) {
    # Compare case only for diagnosis. Small panels can match few genes exactly.
    wanted <- unique(unlist(known_identity, use.names = FALSE))
    exact <- sum(wanted %in% solver_genes)
    loose <- sum(toupper(wanted) %in% toupper(solver_genes))
    if (loose >= 10L && exact < loose / 2) {
      .ps_fd_match_error(
        "Only ", exact, " of ", length(wanted),
        " gene-set genes match the expression row names after detection QC, but ",
        loose, " match when letter case is ignored."
      )
    }
  }
  inactive_known <- names(known_active)[!lengths(known_active)]
  known_active <- known_active[lengths(known_active) > 0L]
  if (!length(known_active)) {
    reason <- paste0("No Known pathway has genes passing detection QC. Checked ",
                     length(known_identity), " pathways.")
    if (msigdb) .ps_fd_match_error(reason)
    stop(reason, call. = FALSE)
  }

  normalized_all <- if (identical(input_scale, "raw_counts")) {
    .ps_fd_log_cpm(counts, scale_factor = 1e6)
  } else {
    Matrix::Matrix(counts, sparse = TRUE)
  }
  solver_expression <- normalized_all[solver_genes, , drop = FALSE]
  # Release the full normalized matrix after taking the solver subset.
  rm(normalized_all)
  invisible(gc())
  gene_variance <- .ps_fd_bounded_row_variance(solver_expression)
  hvg_genes <- .ps_fd_hvg_names(gene_variance, rownames(solver_expression), n_hvg)
  known_active_union <- unique(unlist(known_active, use.names = FALSE))
  discovery_genes <- unique(c(hvg_genes, known_active_union))
  excluded_nmf <- character()
  if (!is.null(exclude_nmf_regex) && nzchar(exclude_nmf_regex)) {
    excluded_nmf <- discovery_genes[grepl(exclude_nmf_regex, discovery_genes)]
    discovery_genes <- setdiff(discovery_genes, excluded_nmf)
  }
  if (length(discovery_genes) < max(5L, min_core_genes)) {
    stop("At least ", max(5L, min_core_genes), " genes must remain for NMF discovery. ",
         length(discovery_genes), " remain.", call. = FALSE)
  }
  discovery_expression <- solver_expression[discovery_genes, , drop = FALSE]
  rank <- .ps_fd_select_rank(discovery_expression, k)
  k <- rank$k
  k_request <- rank$k_request
  k_diagnostic <- rank$k_diagnostic
  k_selection <- rank$k_selection

  # Reclaim normalization intermediates before the native factorization.
  invisible(gc())
  nmf <- .ps_fnmf_fit_nmf(
    discovery_expression,
    k = k,
    contribution_threshold = tau,
    seed = as.integer(seed),
    nmf_algo = nmf_algo,
    num_cores = as.integer(num_cores)
  )
  nmf_threads <- nmf$backend_ncores_passed
  nmf_backend <- nmf$backend
  nmf$backend <- NULL
  nmf$backend_ncores_passed <- NULL
  rm(discovery_expression)
  invisible(gc())
  known_discovery <- .ps_gs_map(known_active, discovery_genes)
  known_discovery <- known_discovery[lengths(known_discovery) > 0L]
  novelty <- .ps_gs_match_unknown_modules(
    nmf_gene_sets = nmf$gene_sets,
    known_gene_sets = known_discovery,
    overlap_threshold = novelty_overlap_threshold,
    stat_threshold = novelty_fdr,
    gene_universe = discovery_genes
  )
  tau_cores <- nmf$gene_sets
  selected_cores <- tau_cores[names(novelty)]
  selected_source_modules <- character()
  if (length(selected_cores)) {
    core_names <- sprintf("Unknown_Core_%03d", seq_along(selected_cores))
    selected_source_modules <- stats::setNames(names(selected_cores), core_names)
    names(selected_cores) <- core_names
  }
  deduplicated <- .ps_fd_deduplicate_gene_sets(selected_cores, dedup_jaccard)
  unknown_core <- deduplicated$kept
  unknown_source_map <- data.frame(
    unknown_core = names(unknown_core),
    source_module = unname(selected_source_modules[names(unknown_core)]),
    w_column = sub(
      "^Unknown_", "", unname(selected_source_modules[names(unknown_core)])
    ),
    stringsAsFactors = FALSE
  )
  background_genes <- setdiff(
    solver_genes,
    unique(c(known_active_union, unlist(unknown_core, use.names = FALSE)))
  )
  if (!length(background_genes))
    stop("No genes remain for Background_noncore after assigning ",
         length(solver_genes), " solver genes.", call. = FALSE)
  if (reactome) {
    started <- proc.time()[["elapsed"]]
    cleanup <- .ps_fd_cached("reactome", known_active, function() {
      .ps_r_reduce_exact(known_active, fallback = .ps_r_reduce_reactome)
    })
    known_active <- cleanup$known
    merged_identity <- lapply(cleanup$merged_groups, function(group)
      unique(unlist(known_identity[group], use.names = FALSE)))
    known_identity <- c(known_identity, merged_identity)
    cleanup$known <- NULL
    cleanup$seconds <- proc.time()[["elapsed"]] - started
    if (length(cleanup$merged_groups) || length(cleanup$removed)) {
      warning(sprintf(paste0("Reactome: merged %d group(s) and removed %d dependent gene set(s). ",
        "See psobj$fit$reactome_cleanup$merged_groups and psobj$fit$reactome_cleanup$removed."),
        length(cleanup$merged_groups), length(cleanup$removed)), call. = FALSE)
    }
  }
  combined <- c(known_active, unknown_core, list(Background_noncore = background_genes))
  if (anyDuplicated(names(combined))) stop("combined dictionary names are not unique")
  dictionary <- .ps_fd_checked_dictionary(combined, solver_genes, overlap_alpha)
  overlap_counts <- attr(dictionary, "overlap_counts")
  # Reclaim discovery intermediates before fitting Activity.
  invisible(gc())
  nnls_blocks <- .ps_fd_split_nnls_blocks(solver_expression)
  direct_activity <- .ps_fd_direct_blocks(solver_expression, nnls_blocks, dictionary, num_cores)
  direct_nnls_provenance <- attr(direct_activity, "nnls_provenance")
  attr(direct_activity, "nnls_provenance") <- NULL
  contribution <- .ps_da_contribution_mass(direct_activity, dictionary)
  closed <- .ps_da_closed_allocation(
    solver_expression, direct_activity, dictionary,
    residual_name = "Unallocated_Residual"
  )
  roles <- .ps_fd_make_component_roles(known_active, unknown_core)
  coordinates <- .ps_fd_allocation_coords(
    direct_activity, contribution, closed, roles
  )
  if (max(abs(closed$diagnostics$closure_error)) >
      1000 * .Machine$double.eps * max(1, max(closed$diagnostics$input_l1))) {
    stop("closed allocation did not reach machine precision")
  }

  if (is.null(metacell_metadata)) {
    metacell_metadata <- data.frame(
      metacell_id = unit_ids,
      sample_id = unname(sample_id),
      patient_id = unname(patient_id),
      stringsAsFactors = FALSE,
      row.names = unit_ids
    )
  }
  metacell_metadata$unit_type <- if (identical(input_scale, "raw_counts")) {
    "metacell"
  } else "bulk_sample"
  active_gene_counts <- stats::setNames(
    rep(0L, length(known_identity)), names(known_identity)
  )
  active_gene_counts[names(known_active)] <- lengths(known_active)
  if (reactome) {
    retained_groups <- intersect(names(cleanup$merged_groups), names(known_active))
    for (group in retained_groups) {
      active_gene_counts[cleanup$merged_groups[[group]]] <- active_gene_counts[[group]]
    }
  }
  out <- list(
    schema = if (identical(input_scale, "raw_counts")) {
      "PathwaySpectra_singlecell_fit_v1"
    } else "PathwaySpectra_bulk_log_expression_fit_v1",
    schema_version = "1.1",
    input_rule = if (identical(input_scale, "raw_counts")) {
      "Raw counts normalized per profile to log2(CPM + 1)."
    } else "Supplied log2(CPM or TPM + 1) values used directly.",
    normalization_genes = rownames(counts),
    known_gene_sets_identity = known_identity,
    known_gene_sets_active = known_active,
    known_component_status = data.frame(
      component = names(known_identity),
      identity_genes = lengths(known_identity),
      active_genes = unname(active_gene_counts[names(known_identity)]),
      active = unname(active_gene_counts[names(known_identity)] > 0L),
      stringsAsFactors = FALSE
    ),
    solver_genes = solver_genes,
    hvg_genes = hvg_genes,
    discovery_genes = discovery_genes,
    metacell_membership = metacell_membership,
    metacell_metadata = metacell_metadata,
    nmf = nmf,
    novelty_audit = list(
      kept_modules = names(novelty),
      unknown_source_map = unknown_source_map,
      top_subset = attr(novelty, "top_subset"),
      source = "nmf$gene_sets",
      full_gene_sets_used_for_nnls = FALSE,
      overlap_threshold = novelty_overlap_threshold,
      structural_fdr_threshold = novelty_fdr,
      structural_hypergeometric_bh_used = TRUE,
      total_discovery_genes = length(discovery_genes),
      known_discovery_sizes = lengths(known_discovery)
    ),
    unknown_core = unknown_core,
    unknown_source_map = unknown_source_map,
    dedup_audit = deduplicated$audit,
    background_genes = background_genes,
    gene_sets_combined = combined,
    component_roles = roles,
    dictionary_matrix = dictionary,
    overlap_counts = overlap_counts,
    raw_activity_matrix = direct_activity,
    contribution_mass_matrix = contribution,
    closed_allocation_mass_matrix = closed$mass_matrix,
    closed_allocation_proportion_matrix = closed$proportion_matrix,
    closed_allocation_diagnostics = closed$diagnostics,
    closed_allocation_definition = closed$definition,
    coordinates = coordinates,
    coefficient_within_known = coordinates$coefficient_within_known,
    contribution_within_known = coordinates$contribution_within_known,
    training_counts = if (identical(input_scale, "raw_counts")) counts else NULL,
    training_expression = solver_expression,
    unit_metadata = metacell_metadata,
    parameters = list(
      tau = 0.08,
      n_hvg = as.integer(n_hvg),
      k = k,
      k_requested = k_request,
      k_method = k_selection$method,
      k_diagnostic = k_diagnostic,
      k_selection = k_selection,
      min_core_genes = as.integer(min_core_genes),
      dedup_jaccard = dedup_jaccard,
      detection_min_count = if (identical(input_scale, "raw_counts")) {
        detection_min_count
      } else NA_real_,
      detection_min_expression = if (identical(input_scale, "log_expression")) {
        detection_min_count
      } else NA_real_,
      detection_min_fraction = detection_min_fraction,
      detection_min_samples = as.integer(detection_min_samples),
      effective_detection_min_samples = detection$effective_minimum_samples,
      exclude_nmf_regex = exclude_nmf_regex,
      cpm_scale = if (identical(input_scale, "raw_counts")) 1e6 else NA_real_,
      log_transform = if (identical(input_scale, "raw_counts")) {
        "log2(CPM+1)"
      } else "none_input_already_log2_CPM_or_TPM_plus_1",
      input_scale = input_scale,
      engine = "direct",
      ridge = 0,
      auto_engine_check = TRUE,
      auto_tolerance = auto_tolerance,
      overlap_alpha = overlap_alpha,
      noise = FALSE,
      novelty_source = "nmf$gene_sets_only",
      seed = as.integer(seed),
      nmf_algo = nmf_algo,
      num_cores_requested = as.integer(num_cores),
      nmf_threads = nmf_threads
    ),
    provenance = list(
      api = "ps_tau_sc_fit",
      solver_revision = as.character(utils::packageVersion("PathwaySpectra")),
      nmf_backend = nmf_backend,
      direct_nnls = direct_nnls_provenance,
      nnls_rhs_block_sizes = lengths(nnls_blocks),
      native_nnls_threads = if (identical(direct_nnls_provenance$backend, "sparse_active")) {
        list(backend = "sparse_active", requested = num_cores, workers = 1L)
      } else {
        .ps_sw_solver_threads("bppnnls", num_cores)
      },
      fixed_parameters = list(
        tau = list(status = "fixed", value = 0.08,
          requested_value = fixed_recipe_requested$tau, execution_value = tau,
          validation = "Values within numerical tolerance of 0.08 use exactly 0.08.",
          acceptance_tolerance = sqrt(.Machine$double.eps)),
        min_core_genes = list(status = "fixed", value = 5L,
          requested_value = fixed_recipe_requested$min_core_genes, execution_value = min_core_genes,
          validation = "numeric scalar exactly 5; fractional/string inputs rejected"),
        dedup_jaccard = list(status = "fixed", value = 0.95,
          requested_value = fixed_recipe_requested$dedup_jaccard, execution_value = dedup_jaccard,
          validation = "Values within numerical tolerance of 0.95 use exactly 0.95.",
          acceptance_tolerance = sqrt(.Machine$double.eps))),
      package_version = as.character(utils::packageVersion("PathwaySpectra")),
      created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
      outcome_used = FALSE,
      outcome_blind = TRUE,
      inactive_known = inactive_known
    )
  )
  if (reactome) out$reactome_cleanup <- cleanup
  class(out) <- if (identical(input_scale, "raw_counts")) {
    c("ps_tau_sc_fit", "list")
  } else c("ps_tau_bulk_fit", "ps_tau_sc_fit", "list")
  out
}
