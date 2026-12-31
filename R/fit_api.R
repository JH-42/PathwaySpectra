##########################################
############## Bulk fitting ##############
##########################################

#' Fit PathwaySpectra to a bulk expression matrix
#'
#' @param expression Non-negative CPM/TPM or precomputed
#'   `log2(CPM/TPM + 1)` matrix, genes by samples. Convert raw read counts
#'   to CPM first because `ps_fit_bulk()` does not detect them. Negative
#'   edgeR or voom logCPM values are rejected.
#'   The bulk fit assumes one independent biological sample per input column.
#'   Column names identify observations. The fit cannot tell whether two
#'   columns come from the same patient.
#' @param gene_sets MSigDB preset (`"hallmark"`, `"kegg"` for KEGG Legacy,
#'   or `"reactome"`), a local GMT
#'   path, or a named list. Presets use the human MSigDB resource. With
#'   `species = "mouse"`, msigdbr returns mouse ortholog identifiers.
#'   Custom names must avoid the case-sensitive prefixes `Unknown_` and `Noise`
#'   and the exact names `Background_noncore` and `Unallocated_Residual`.
#'   The order of sets and members in a custom GMT or list can change the
#'   starting point of NMF and give differences comparable to changing the
#'   random seed. The order of sample columns has a similar effect.
#'   Save the ordered gene sets, the sample column order and the seed
#'   to reproduce a fit.
#' @param species Either `"human"` or `"mouse"`.
#' @param log Logical. With the default `TRUE`, `expression` is treated as
#'   linear CPM/TPM and transformed once as `log2(expression + 1)`. With
#'   `FALSE`, `expression` is treated as already computed non-negative
#'   `log2(CPM/TPM + 1)` and is used unchanged. Compute CPM or TPM before
#'   supplying bulk expression.
#' @param duplicate_genes Explicit handling of repeated gene names. The default
#'   `"error"` rejects them; `"sum"` adds linear CPM/TPM rows before logging
#'   (requires `log = TRUE`); `"max_mean"` retains the row with the largest
#'   across-sample mean, with ties resolved by first occurrence. Names are
#'   case-sensitive and output order follows each name's first occurrence.
#' @param gene_id_type Output identifier column for presets, `"symbol"`
#'   (default) or `"ensembl"`. This declaration is optional for local GMT files
#'   and named lists.
#'   Matching retains case and Ensembl version suffixes.
#'   For presets, fitting stops if at least 10 dictionary genes match after
#'   ignoring case and fewer than half of those match exactly after detection
#'   QC. Check the species, identifiers and capitalization of the row names.
#' @param ... Named advanced thresholds. The defaults include `n_hvg = 2000`;
#'   all arguments must be named and recognized.
#'   `tau`, `min_core_genes`, and `dedup_jaccard` have fixed values of
#'   `0.08`, `5`, and `0.95`, respectively.
#'   `tau` and `dedup_jaccard` accept numerically equivalent requests using
#'   `all.equal` and use exactly `0.08` and `0.95`. `min_core_genes` must be
#'   one numeric scalar exactly equal to `5`, without integer coercion.
#'   The fit records the requested and used values and how they are checked.
#'   With the default HALS NMF, `num_cores` sets the NNLS and projection
#'   thread budget (default one). HALS always uses a single-thread budget.
#'   `fit$parameters` records `num_cores_requested` and `nmf_threads`.
#'   Bulk `detection_min_expression` is applied after conversion to (or
#'   acceptance of) non-negative log2(CPM/TPM + 1), and each sample's detected
#'   fraction is 0 or 1, not a cell fraction. A `detection_min_samples` request
#'   above the number of samples uses all available samples. If a fixed integer
#'   `k` exceeds the discovery rank limit, the fit caps it with a warning and
#'   records the requested and effective ranks. The default NMF-only
#'   exclusion matches `MT-`, `RPL`, and `RPS` symbol prefixes regardless of
#'   case. Custom patterns use their own case settings. The default pattern
#'   cannot identify these genes from Ensembl IDs.
#'   The default rank selector uses bounded DG, with a nominal lower bound of
#'   5 and nominal upper bounds of 50 and 80 percent of units, adjusted for
#'   the dimensions of the discovery data.
#'   The workflow requires a
#'   non-empty `Background_noncore` and checks that the dictionary has full
#'   column rank before NNLS. At least 10 genes must pass solver detection QC
#'   and at least 5 must remain eligible for NMF discovery. The effective rank
#'   must be at least 2 and below both the number of discovery genes and the
#'   number of units.
#' @details For the Reactome preset, sets with identical detected members are
#' merged and sets that are linear combinations of smaller sets are removed.
#' Inspect `psobj$fit$reactome_cleanup$merged_groups` for the merged groups and
#' `psobj$fit$reactome_cleanup$removed` for the removed sets. Merged names join
#' the original names with `" + "`. In `psobj$fit$known_component_status`,
#' removed sets have `active_genes = 0` even if their genes were detected.
#' When highly overlapping pathways share Activity, the fit may assign most
#' of it to one pathway, so interpret their Activity together.
#' Nested collections such as GO cannot be fit directly when their columns are
#' linearly dependent.
#' Reactome fits can take longer with the default NNLS solver. The optional
#' sparse solver may be faster. To try it, run
#' `options(PathwaySpectra.experimental_sparse_active = TRUE)` before fitting.
#' @return A `psobj`.
#'   Use [ps_known_coefficient_share()] with the fitted object to obtain
#'   Share as reported in the paper. The `psobj$share` matrix reports
#'   each component's share of total input.
#' @section Ordering a custom list:
#'   You can choose a fixed order before a new analysis using:
#'   \preformatted{
#' gene_sets <- gene_sets[sort(names(gene_sets), method = "radix")]
#' gene_sets <- lapply(gene_sets, sort, method = "radix")
#'   }
#' @examples
#' x <- outer(1:48, 1:6, function(i, j) 10 + (i * (j + 1L)) %% 19)
#' dimnames(x) <- list(paste0("g", 1:48), paste0("s", 1:6))
#' sets <- list(A = paste0("g", 1:8), B = paste0("g", 9:16), C = paste0("g", 17:24))
#' fit <- ps_fit_bulk(x, gene_sets = sets, k = 2L)
#' dim(fit$activity)
#' @export
ps_fit_bulk <- function(expression, gene_sets = "hallmark", species = "human",
                        log = TRUE, duplicate_genes = c("error", "sum", "max_mean"),
                        gene_id_type = c("symbol", "ensembl"), ...) {
  .ps_fap_fit_bulk(
    expression, gene_sets, species, log, duplicate_genes, gene_id_type,
    gene_id_type_declared = !missing(gene_id_type), dots = list(...)
  )
}

.ps_fap_fit_bulk <- function(expression, gene_sets, species, log,
                             duplicate_genes = c("error", "sum", "max_mean"),
                             gene_id_type = "symbol", gene_id_type_declared = !missing(gene_id_type),
                             dots = list(), check_pathway = NULL) {
  dots <- .ps_fap_check_extra_options(dots, .ps_bulk_tau_allowed, "ps_fit_bulk")
  names(dots)[names(dots) == "detection_min_expression"] <- "detection_min_count"
  fit_options <- .ps_d_with_defaults(.ps_core_defaults, dots)
  fit_options <- .ps_fap_check_fit_options(fit_options, detection_name = "detection_min_expression")
  if (!is.logical(log) || length(log) != 1L || is.na(log)) {
    stop("Set log=TRUE for unlogged CPM or TPM. Set log=FALSE for values already on the log2(CPM/TPM + 1) scale.",
         call. = FALSE)
  }

  duplicate_genes <- match.arg(duplicate_genes)
  duplicate_info <- .ps_fap_merge_duplicate_genes(expression, duplicate_genes, log)
  expression <- duplicate_info$expression
  .ps_iu_check_spelling(colnames(expression), "Sample")
  if (ncol(expression) < 3L) {
    stop("ps_fit_bulk() needs at least three samples.", call. = FALSE)
  }
  if (duplicate_genes == "sum") {
    .ps_fap_check_bulk_expression(expression, logged = FALSE)
  }
  fit_expression <- if (log) .ps_fap_bulk_log2_plus_1(expression) else expression

  gene_sets_info <- .ps_fap_resolve_gene_sets(
    gene_sets, species, gene_id_type, gene_id_type_declared = gene_id_type_declared
  )
  if (!is.null(check_pathway)) check_pathway(names(gene_sets_info$value))
  gene_sets_info <- .ps_fap_note_gene_id_filter(gene_sets_info, fit_options$exclude_nmf_regex)

  # The dictionary fitter uses the bulk column as both the sample and patient ID.
  units <- colnames(expression)
  unit_ids <- stats::setNames(units, units)
  fit_inputs <- list(
    counts = fit_expression,
    sample_id = unit_ids,
    patient_id = unit_ids,
    known_gene_sets = gene_sets_info$value,
    msigdb = identical(gene_sets_info$source_type, "msigdb"),
    reactome = identical(gene_sets_info$source_type, "msigdb") &&
      identical(gene_sets_info$source, "reactome"),
    metacell_membership = NULL,
    metacell_metadata = data.frame(
      unit_id = units, sample_id = units, patient_id = units,
      unit_type = "bulk_sample", stringsAsFactors = FALSE,
      row.names = units
    ),
    input_scale = "log_expression"
  )
  fit <- do.call(.ps_fd_fit_dictionary, c(fit_inputs, fit_options))

  activity <- fit$raw_activity_matrix
  share <- fit$closed_allocation_proportion_matrix
  analysis_metadata <- fit_inputs$metacell_metadata
  .ps_fap_make_psobj(
    origin_api = "ps_fit_bulk", fit_type = "bulk", fit = fit,
    gene_sets_info = gene_sets_info, analysis_activity = activity,
    analysis_share = share, analysis_expression = fit$training_expression,
    analysis_metadata = analysis_metadata,
    training_scale = if (log) {
      "input_CPM_or_TPM_then_log2_plus_1"
    } else "input_prelogged_CPM_or_TPM_no_retransform",
    extra_provenance = list(
      duplicate_genes = duplicate_info$provenance,
      log_applied = isTRUE(log)
    )
  )
}

#################################################################
############## Fit options and object construction ##############
#################################################################

.ps_fap_check_extra_options <- function(dots, allowed, caller) {
  if (!length(dots)) return(list())
  nm <- names(dots)
  if (is.null(nm) || anyNA(nm) || any(!nzchar(nm))) {
    stop(caller, "() accepts only named arguments in `...`.", call. = FALSE)
  }
  if (anyDuplicated(nm)) {
    stop(caller, "() received duplicated `...` argument(s): ",
         paste(unique(nm[duplicated(nm)]), collapse = ", "), call. = FALSE)
  }
  blocked <- intersect(nm, .ps_simple_forbidden_dots)
  if (length(blocked)) {
    stop(
      caller, "() does not accept these labels or settings in `...`: ",
      paste(blocked, collapse = ", "), ".", call. = FALSE
    )
  }
  unknown <- setdiff(nm, allowed)
  if (length(unknown)) {
    stop(
      caller, "() received unknown argument(s): ", paste(unknown, collapse = ", "),
      ". Allowed names in `...`: ", paste(sort(allowed), collapse = ", "),
      ".", call. = FALSE
    )
  }
  dots
}

.ps_d_with_defaults <- function(defaults, overrides) {
  defaults[names(overrides)] <- overrides
  defaults
}

.ps_fap_check_fit_options <- function(pars, detection_name = "detection_min_count") {
  one_number <- function(x) is.numeric(x) && length(x) == 1L &&
    is.finite(x)
  if (!one_number(pars$tau) ||
      !isTRUE(all.equal(as.numeric(pars$tau), 0.08))) {
    stop("Set tau to 0.08.", call. = FALSE)
  }
  if (!.ps_u_is_positive_integer(pars$min_core_genes) || pars$min_core_genes != 5L) {
    stop("Set min_core_genes to 5.", call. = FALSE)
  }
  if (!one_number(pars$dedup_jaccard) ||
      !isTRUE(all.equal(as.numeric(pars$dedup_jaccard), 0.95))) {
    stop("Set dedup_jaccard to 0.95.", call. = FALSE)
  }
  for (name in c("n_hvg", "num_cores", "detection_min_samples")) {
    if (!.ps_u_is_positive_integer(pars[[name]])) {
      stop(name, " must be one positive integer.", call. = FALSE)
    }
  }
  if (!is.null(pars$k) && !identical(pars$k, "bounded_dg") &&
      (!.ps_u_is_positive_integer(pars$k) || pars$k < 2L)) {
    stop("k must be 'bounded_dg' or one integer >= 2.", call. = FALSE)
  }
  if (!one_number(pars$detection_min_count) || pars$detection_min_count <= 0) {
    stop(detection_name, " must be one finite positive value.", call. = FALSE)
  }
  if (!one_number(pars$detection_min_fraction) || pars$detection_min_fraction <= 0 ||
      pars$detection_min_fraction > 1) {
    stop("detection_min_fraction must be in (0, 1].", call. = FALSE)
  }
  for (name in c("novelty_overlap_threshold", "novelty_fdr")) {
    x <- pars[[name]]
    if (!one_number(x) || x < 0 || x > 1) {
      stop(name, " must be a finite value in [0, 1].", call. = FALSE)
    }
  }
  if (!one_number(pars$auto_tolerance) || pars$auto_tolerance <= 0 ||
      !one_number(pars$overlap_alpha) || pars$overlap_alpha < 0) {
    stop("auto_tolerance must be positive and overlap_alpha non-negative.", call. = FALSE)
  }
  if (!one_number(pars$seed) || !is.character(pars$nmf_algo) ||
      length(pars$nmf_algo) != 1L || is.na(pars$nmf_algo) || !nzchar(pars$nmf_algo)) {
    stop("seed must be finite and nmf_algo must be one non-empty name.", call. = FALSE)
  }
  pars$nmf_algo <- unname(pars$nmf_algo)
  invisible(pars)
}

.ps_fap_make_psobj <- function(origin_api, fit_type, fit, gene_sets_info,
                           analysis_activity, analysis_share,
                           analysis_expression, analysis_metadata,
                           display_activity = analysis_activity,
                           display_share = analysis_share,
                           metadata = analysis_metadata,
                           aggregation = list(), projection = NULL,
                            seurat = NULL, membership = NULL,
                            training_scale, label_conditioned = FALSE,
                            extra_provenance = list()) {
  roles <- .ps_fap_read_component_roles(fit, colnames(analysis_share))
  out <- list(
    schema = "PathwaySpectra_psobj_v1",
    origin_api = origin_api,
    fit_type = fit_type,
    fit = fit,
    activity = display_activity,
    share = display_share,
    analysis_activity = analysis_activity,
    analysis_share = analysis_share,
    analysis_expression = analysis_expression,
    analysis_metadata = analysis_metadata,
    metadata = metadata,
    analysis_unit = fit_type,
    component_roles = roles,
    gene_sets = gene_sets_info$value,
    gene_sets_source = gene_sets_info,
    training_scale = training_scale,
    aggregation = aggregation,
    projection = projection,
    membership = membership,
    seurat = seurat,
    label_conditioned = isTRUE(label_conditioned),
    provenance = c(list(
      created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
      package_version = as.character(utils::packageVersion("PathwaySpectra"))
    ), .ps_fap_gene_set_source(gene_sets_info), extra_provenance)
  )
  class(out) <- c("psobj", "list")
  out
}

################################################################
############## Object summaries and pathway names ##############
################################################################

#' Print a short overview of a PathwaySpectra object
#' @param x A `psobj`.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.psobj <- function(x, ...) {
  cat("PathwaySpectra object\n")
  cat("  origin       : ", x$origin_api, "\n", sep = "")
  cat("  fit type     : ", x$fit_type, "\n", sep = "")
  cat("  analysis units: ", nrow(x$analysis_activity), "\n", sep = "")
  cat("  components   : ", ncol(x$analysis_activity), "\n", sep = "")
  invisible(x)
}

#' Summarize the input units and how they were aggregated
#' @param object A `psobj`.
#' @param ... Ignored.
#' @return A structured summary. The complete table is available in
#'   `analysis_unit_table`.
#' @export
summary.psobj <- function(object, ...) {
  out <- list(
    origin_api = object$origin_api,
    fit_type = object$fit_type,
    analysis_units = nrow(object$analysis_activity),
    display_units = nrow(object$activity),
    components = ncol(object$analysis_activity),
    training_scale = object$training_scale,
    label_conditioned = object$label_conditioned,
    aggregation = object$aggregation,
    analysis_unit_table = object$analysis_metadata,
    provenance = object$provenance
  )
  class(out) <- c("summary.psobj", "list")
  out
}

#' @export
print.summary.psobj <- function(x, ...) {
  cat("PathwaySpectra summary\n")
  cat("  origin: ", x$origin_api, "\n", sep = "")
  cat("  analysis units: ", x$analysis_units, "\n", sep = "")
  cat("  display units: ", x$display_units, "\n", sep = "")
  cat("  components: ", x$components, "\n", sep = "")
  cat("  label conditioned: ", x$label_conditioned, "\n", sep = "")
  invisible(x)
}

#' List pathway names in a PathwaySpectra object
#'
#' Convenience accessor for the components available to the plotting
#' interface, optionally filtered by component role.
#'
#' @param psobj An object returned by one of the public fit or projection
#'   functions.
#' @param type One of `"all"` (default), `"known"`, `"unknown"`,
#'   `"background"` or `"unallocated"`.
#' @return Character vector of pathway names.
#' @examples
#' \dontrun{
#' ps_pathways(psobj, "unknown")
#' }
#' @export
ps_pathways <- function(psobj, type = c(
  "all", "known", "unknown", "background", "unallocated"
)) {
  type <- match.arg(type)
  if (!inherits(psobj, "psobj")) {
    stop("psobj must be returned by a public PathwaySpectra fit or projection function.",
         call. = FALSE)
  }
  pathways <- unique(c(colnames(psobj$activity), colnames(psobj$share)))
  if (!length(pathways)) return(character())
  if (identical(type, "all")) return(pathways)
  pathways[.ps_fap_read_component_roles(psobj$fit, pathways) == type]
}

#############################################
############## Bulk projection ##############
#############################################

#' Score log-scale bulk expression with a fitted dictionary
#'
#' @description Estimate Activity, contribution and allocation for bulk samples
#'   using the dictionary from an existing fit.
#' @param fit A bulk `psobj` containing the fitted dictionary and solver genes.
#' @param expression Finite, non-negative expression on the fitted log scale.
#'   Give genes in rows, units in columns, and unique IDs on each axis.
#' @param input_scale The supported scale is `"supplied_log"`.
#' @param missing_genes Use `"error"` to stop if solver genes are absent. Use
#'   `"research_padding"` to fill missing rows with zero, record which genes
#'   were observed, and report the prediction penalty for missing rows.
#' @param minimum_gene_coverage Optional minimum fraction of solver genes that
#'   must be present, in `(0, 1]`. With `NULL`, coverage is reported without a
#'   filter. A threshold of 0.80 is used to flag individual Known pathways.
#' @param metadata Optional data frame with unique row names matching the
#'   projected unit IDs.
#' @param num_cores Threads for non-negative least squares. Defaults to one.
#' @param gene_exclusions Optional named list of genes to exclude from
#'   individual Known pathways.
#' @details When excluding genes, the function rebuilds Background and overlap
#'   weights from the fitted gene sets and checks the resulting dictionary rank.
#'   Unallocated is the expression remaining after fitting. The Closed
#'   denominator is the supplied solver expression, with zero padding if used.
#' @return A `ps_bulk_projection` containing the dictionary, solver expression,
#'   `raw_activity_matrix`, contribution and allocation matrices, projection
#'   gene coverage, and optional metadata.
#' @export
#' @examples
#' if (interactive() && requireNamespace("edgeR", quietly = TRUE)) {
#'   archive <- tempfile(fileext = ".zip")
#'   inputs <- tempfile("pathwayspectra-lps-")
#'   utils::download.file(
#'     "https://jh-42.github.io/PathwaySpectra/data/lps-help.zip",
#'     archive, mode = "wb"
#'   )
#'   utils::unzip(archive, exdir = inputs)
#'   counts <- as.matrix(read.csv(file.path(inputs, "expression.csv"),
#'     row.names = 1, check.names = FALSE))
#'   sets <- readRDS(file.path(inputs, "gene_sets.rds"))
#'   # Use library-size CPM so each sample is scaled separately.
#'   x <- edgeR::cpm(counts)
#'   fit <- ps_fit_bulk(x[, 1:6], gene_sets = sets, species = "mouse", k = 2L)
#'   projected <- ps_project_bulk(fit, log2(x[, 7:8] + 1))
#'   projected$raw_activity_matrix
#' }
ps_project_bulk <- function(fit, expression, input_scale = "supplied_log",
                            missing_genes = c("error", "research_padding"),
                            minimum_gene_coverage = NULL, metadata = NULL,
                            num_cores = 1L, gene_exclusions = NULL) {
  if (!inherits(fit, "psobj") || !identical(fit$fit_type, "bulk") || !is.list(fit$fit) ||
      is.null(fit$fit$dictionary_matrix))
    stop("Supply a bulk psobj with a fitted dictionary.", call. = FALSE)
  if (!identical(input_scale, "supplied_log"))
    stop("Only input_scale='supplied_log' is accepted; no automatic normalization.", call. = FALSE)
  missing_genes <- match.arg(missing_genes)
  if (!.ps_u_is_positive_integer(num_cores)) {
    stop("num_cores must be a positive integer.", call. = FALSE)
  }
  if (!is.null(minimum_gene_coverage) && (!is.numeric(minimum_gene_coverage) ||
      length(minimum_gene_coverage) != 1L || !is.finite(minimum_gene_coverage) ||
      minimum_gene_coverage <= 0 || minimum_gene_coverage > 1))
    stop("minimum_gene_coverage must be NULL or one value in (0,1].", call. = FALSE)
  expression <- .ps_fd_check_log_expression(expression, "supplied-log bulk expression")
  if (anyNA(rownames(expression)) || anyNA(colnames(expression)) ||
      any(!nzchar(.ps_iu_trim_id(rownames(expression)))) ||
      any(!nzchar(.ps_iu_trim_id(colnames(expression)))))
    stop("Expression axes must contain non-empty, non-missing identifiers.", call. = FALSE)
  .ps_iu_check_spelling(colnames(expression), "Sample")
  parent <- fit$fit
  D_parent <- parent$dictionary_matrix
  if (is.null(rownames(D_parent)) || !identical(rownames(D_parent), parent$solver_genes))
    stop("The parent dictionary and solver gene names must match. Use the original parent fit.", call. = FALSE)
  derived <- .ps_pbul_bulk_dictionary(parent, gene_exclusions)
  D <- derived$dictionary
  roles <- parent$component_roles
  .ps_cg_check_columns(roles, "component_roles")
  solver_roles <- as.character(roles$component[roles$role != "unallocated"])
  if (!identical(colnames(D), solver_roles))
    stop("The saved component roles do not match the dictionary columns.", call. = FALSE)
  required <- rownames(D)
  observed_names <- rownames(expression)
  missing <- setdiff(required, observed_names)
  observed <- required %in% observed_names
  fraction <- mean(observed)
  if (length(missing) && missing_genes == "error")
    stop("Required solver genes are missing. Set missing_genes = 'research_padding' to fill them with zero. Missing genes: ",
         paste(utils::head(missing, 8L), collapse = ", "), call. = FALSE)
  if (!is.null(minimum_gene_coverage) && fraction < minimum_gene_coverage) {
    coverage <- c(fraction, minimum_gene_coverage)
    display <- sprintf("%.8g", coverage)
    if (display[1L] == display[2L]) display <- sprintf("%.17g", coverage)
    stop(sprintf(
      "Matched %d of %d required genes. Coverage is %s, below minimum_gene_coverage = %s.",
      sum(observed), length(required), display[1L], display[2L]
    ), call. = FALSE)
  }
  X <- matrix(0, nrow = length(required), ncol = ncol(expression),
              dimnames = list(required, colnames(expression)))
  shared <- required[observed]
  X[shared, ] <- as.matrix(expression[shared, , drop = FALSE])
  solver_mass <- colSums(X)
  if (any(!is.finite(solver_mass) | solver_mass <= 0))
    stop("Aligned supplied-log solver expression contains an empty sample.", call. = FALSE)
  ids <- colnames(X)
  if (is.null(metadata)) {
    meta <- data.frame(unit_id = ids, row.names = ids, stringsAsFactors = FALSE)
  } else {
    if (!is.data.frame(metadata) || is.null(rownames(metadata)) ||
        anyNA(rownames(metadata)) || any(!nzchar(rownames(metadata))) ||
        anyDuplicated(rownames(metadata)) || !setequal(rownames(metadata), ids))
      stop("metadata must contain exactly one unique named row per projected unit.", call. = FALSE)
    .ps_cg_check_columns(metadata)
    meta <- metadata[ids, , drop = FALSE]
  }
  activity <- .ps_fd_solve_direct_nnls(X, D, num_cores = as.integer(num_cores), return_provenance = TRUE)
  nnls_provenance <- attr(activity, "nnls_provenance")
  attr(activity, "nnls_provenance") <- NULL
  contribution <- .ps_da_contribution_mass(activity, D)
  closed <- .ps_da_closed_allocation(X, activity, D, residual_name = "Unallocated_Residual")
  coordinates <- .ps_fd_allocation_coords(activity, contribution, closed, roles)
  coverage_parent <- parent
  coverage_parent$known_gene_sets_active <- derived$known_active
  diagnostic <- if (is.null(minimum_gene_coverage)) .80 else minimum_gene_coverage
  known_coverage <- .ps_fd_known_gene_coverage(coverage_parent, observed_names, diagnostic)
  penalty <- if (length(missing))
    colSums((as.matrix(D[missing, , drop = FALSE]) %*% t(activity))^2) else
    rep(0, length(ids))
  names(penalty) <- ids
  out <- list(schema = "PathwaySpectra_bulk_projection_v1", origin_api = "ps_project_bulk",
    input_scale = input_scale, dictionary_matrix = D, solver_expression = X,
    raw_activity_matrix = activity,
    contribution_mass_matrix = contribution,
    closed_allocation_mass_matrix = closed$mass_matrix,
    closed_allocation_proportion_matrix = closed$proportion_matrix,
    closed_allocation_diagnostics = closed$diagnostics,
    coordinates = coordinates, component_roles = roles,
    unit_metadata = meta,
    coverage = list(solver_observed_fraction = fraction,
      normalization_observed_fraction = mean(parent$normalization_genes %in% observed_names),
      observed_solver_gene_mask = stats::setNames(observed, required),
      observed_solver_genes = shared, missing_solver_genes = missing,
      ignored_input_genes = setdiff(observed_names, required),
      missing_gene_prediction_penalty = penalty),
    known_projection_coverage = known_coverage,
    parent = list(parent_origin_api = fit$origin_api,
      parent_input_scale = parent$parameters$input_scale, parent_training_scale = fit$training_scale),
    provenance = list(origin_api = "ps_project_bulk",
      input_scale = input_scale, missing_gene_policy = missing_genes,
      native_nnls_threads = .ps_sw_solver_threads(nnls_provenance$backend, num_cores),
      nnls = nnls_provenance))
  out$provenance <- c(out$provenance, .ps_fap_gene_set_source(fit$gene_sets_source))
  class(out) <- c("ps_bulk_projection", "list")
  out
}

# Reuse the parent dictionary unless genes are excluded from a Known pathway.
.ps_pbul_bulk_dictionary <- function(parent, gene_exclusions) {
  D <- parent$dictionary_matrix
  if (is.null(gene_exclusions)) return(list(dictionary = D, known_active = parent$known_gene_sets_active,
    derivation = list(method = "parent_dictionary", gene_exclusions = NULL)))
  if (!is.list(gene_exclusions) || !length(gene_exclusions) || is.null(names(gene_exclusions)) ||
      anyNA(names(gene_exclusions)) || any(!nzchar(names(gene_exclusions))) ||
      anyDuplicated(names(gene_exclusions)))
    stop("gene_exclusions must be a non-empty named list of active Known targets.", call. = FALSE)
  if (!is.list(parent$known_gene_sets_active) || !length(parent$known_gene_sets_active) ||
      !is.list(parent$unknown_core) || !is.numeric(parent$parameters$overlap_alpha) ||
      length(parent$parameters$overlap_alpha) != 1L || !is.finite(parent$parameters$overlap_alpha))
    stop("Use a parent fit containing the original gene sets and overlap weighting parameter.", call. = FALSE)
  known <- parent$known_gene_sets_active
  for (target in names(gene_exclusions)) {
    genes <- gene_exclusions[[target]]
    if (!target %in% names(known) || !is.character(genes) || !length(genes) ||
        anyNA(genes) || any(!nzchar(genes)) || anyDuplicated(genes) || !all(genes %in% known[[target]]))
      stop("Every excluded gene must be an actual member of its active Known target.", call. = FALSE)
    known[[target]] <- setdiff(known[[target]], genes)
    if (!length(known[[target]])) {
      stop("gene_exclusions must leave at least one active gene in '", target, "'.",
           call. = FALSE)
    }
  }
  unknown <- parent$unknown_core
  background <- setdiff(rownames(D), c(unlist(known, use.names = FALSE),
                                      unlist(unknown, use.names = FALSE)))
  combined <- c(known, unknown, list(Background_noncore = background))
  if (anyDuplicated(names(combined)))
    stop("Derived dictionary component identity changed.", call. = FALSE)
  rebuilt <- .ps_da_build_dictionary(combined, rownames(D), overlap_alpha = parent$parameters$overlap_alpha)
  singular <- svd(as.matrix(rebuilt), nu = 0, nv = 0)$d
  tolerance <- max(dim(rebuilt)) * max(singular) * .Machine$double.eps
  if (sum(singular > tolerance) != ncol(rebuilt))
    stop("Derived dictionary is rank deficient; target deletion is unavailable.", call. = FALSE)
  list(dictionary = rebuilt, known_active = known,
    derivation = list(method = "Known_member_deletion_Unknown_fixed_Background_rebuilt_overlap_rank_checked",
      gene_exclusions = gene_exclusions,
      overlap_alpha = parent$parameters$overlap_alpha, dictionary_rank = length(singular)))
}

##############################################################
############## Known share and unit aggregation ##############
##############################################################

#' Extract Known-coefficient Share
#'
#' Each Known component's raw Activity is divided by the sum of all Known
#' Activities for its unit. The percentage uses the full Known
#' registry even when only a subset is later displayed. Unknown and Background
#' coefficients are excluded. This is the Share reported in the paper.
#'
#' @param psobj A PathwaySpectra object.
#' @param unit Use fitted analysis units (`"analysis"`, default) or display
#'   units (`"display"`), such as the projected cells of a SuperCell fit.
#' @return Unit by Known-component percentage matrix. Units without
#'   a positive finite Known coefficient total have missing Share values.
#' @export
#' @examples
#' if (interactive() && requireNamespace("edgeR", quietly = TRUE)) {
#'   archive <- tempfile(fileext = ".zip")
#'   inputs <- tempfile("pathwayspectra-lps-")
#'   utils::download.file(
#'     "https://jh-42.github.io/PathwaySpectra/data/lps-help.zip",
#'     archive, mode = "wb"
#'   )
#'   utils::unzip(archive, exdir = inputs)
#'   counts <- as.matrix(read.csv(file.path(inputs, "expression.csv"),
#'     row.names = 1, check.names = FALSE))
#'   sets <- readRDS(file.path(inputs, "gene_sets.rds"))
#'   dge <- edgeR::calcNormFactors(edgeR::DGEList(counts))
#'   fit <- ps_fit_bulk(edgeR::cpm(dge), gene_sets = sets,
#'     species = "mouse", k = 2L)
#'   share <- ps_known_coefficient_share(fit)
#'   head(share)
#' }
ps_known_coefficient_share <- function(psobj, unit = c("analysis", "display")) {
  if (!inherits(psobj, "psobj")) {
    stop("psobj must be a PathwaySpectra object.", call. = FALSE)
  }
  unit <- match.arg(unit)
  .ps_ks_plot_values(psobj, "known_share", unit)
}

.ps_ks_plot_values <- function(psobj, measure, unit = "analysis") {
  activity <- if (identical(unit, "display")) psobj$activity else psobj$analysis_activity
  if (identical(measure, "activity")) return(activity)
  activity <- as.matrix(activity)
  roles <- .ps_ph_roles_for_matrix(psobj, colnames(activity))
  selected_roles <- if (identical(measure, "known_share")) "known" else c("known", "unknown")
  selected <- names(roles)[roles %in% selected_roles]
  .ps_ks_compute_known_share(activity, selected)$share_percent
}

#' Average fitted Activity within each independent unit
#'
#' @description Average the fitted coefficients for profiles in the same unit,
#'   then calculate Known-pathway Share from the averaged Activity.
#' @param psobj A fitted or projected `psobj` with Activity and its dictionary.
#' @param metadata Data frame with one uniquely named row per analysis profile.
#' @param unit Name of the column identifying independent units. The name
#'   `.n_profiles` is reserved for the number of profiles per unit.
#' @param method Use `"mean_activity"` to average fitted coefficients.
#' @param shared_columns Metadata columns such as response. These values must be
#'   consistent and observed across all profiles for each independent unit.
#' @details Units are sorted by ID. The Share denominator is the sum of the
#'   averaged Known coefficients. Pass the view to [ps_market_plot()] with
#'   any grouping variable included in `shared_columns`. Use the underlying
#'   fit or projection as input to [ps_condition_cost()].
#' @return A `ps_analysis_view` with averaged Activity, unit metadata, component
#'   roles, `known_coefficient_share`, the fitted dictionary, and the mapping
#'   of profiles to independent units.
#' @export
#' @examples
#' if (interactive() && requireNamespace("edgeR", quietly = TRUE)) {
#'   archive <- tempfile(fileext = ".zip")
#'   inputs <- tempfile("pathwayspectra-lps-")
#'   utils::download.file(
#'     "https://jh-42.github.io/PathwaySpectra/data/lps-help.zip",
#'     archive, mode = "wb"
#'   )
#'   utils::unzip(archive, exdir = inputs)
#'   counts <- as.matrix(read.csv(file.path(inputs, "expression.csv"),
#'     row.names = 1, check.names = FALSE))
#'   sets <- readRDS(file.path(inputs, "gene_sets.rds"))
#'   metadata <- read.csv(file.path(inputs, "metadata.csv"),
#'     row.names = 1, check.names = FALSE)
#'   dge <- edgeR::calcNormFactors(edgeR::DGEList(counts))
#'   fit <- ps_fit_bulk(edgeR::cpm(dge), gene_sets = sets,
#'     species = "mouse", k = 2L)
#'   # This excerpt has one profile per mouse.
#'   mice <- ps_aggregate_units(fit, metadata, unit = "mouse_id",
#'     shared_columns = "group")
#'   head(mice$activity)
#' }
ps_aggregate_units <- function(psobj, metadata, unit, method = "mean_activity",
                              shared_columns = character()) {
  if (!inherits(psobj, "psobj") || inherits(psobj, "ps_analysis_view") ||
      is.null(psobj$analysis_activity) || !is.list(psobj$fit) ||
      is.null(psobj$fit$dictionary_matrix))
    stop("Supply the original fitted or projected psobj before grouping.", call. = FALSE)
  if (!identical(method, "mean_activity")) stop("method must be 'mean_activity'.", call. = FALSE)
  H <- as.matrix(psobj$analysis_activity)
  if (!is.numeric(H) || !nrow(H) || !ncol(H) ||
      is.null(rownames(H)) || is.null(colnames(H)))
    stop("Activity must be a non-empty numeric matrix with named axes.", call. = FALSE)
  if (!is.data.frame(metadata) || is.null(rownames(metadata)) ||
      anyNA(rownames(metadata)) || any(!nzchar(rownames(metadata))) ||
      anyDuplicated(rownames(metadata)) || nrow(metadata) != nrow(H) ||
      !setequal(rownames(metadata), rownames(H)))
    stop("metadata must contain exactly one named row for every analysis unit.", call. = FALSE)
  .ps_cg_check_columns(metadata)
  metadata <- metadata[rownames(H), , drop = FALSE]
  if (!is.character(unit) || length(unit) != 1L || is.na(unit) ||
      !nzchar(unit) || !unit %in% names(metadata))
    stop("unit must name an explicit metadata column.", call. = FALSE)
  if (identical(unit, ".n_profiles"))
    stop("unit cannot use the reserved name '.n_profiles'.", call. = FALSE)
  if (!is.character(shared_columns) || anyNA(shared_columns) ||
      anyDuplicated(shared_columns) || any(!shared_columns %in% names(metadata)) ||
      any(shared_columns %in% c(unit, ".n_profiles")))
    stop("shared_columns must name distinct metadata attributes other than unit.", call. = FALSE)
  uid <- .ps_iu_as_id(metadata[[unit]])
  units <- sort(unique(uid), method = "radix")
  if (anyNA(uid) || any(!nzchar(.ps_iu_trim_id(units))))
    stop("unit identifiers cannot be missing or empty.", call. = FALSE)
  .ps_iu_check_spelling(units, "Unit")
  meta <- data.frame(unit_id = units, row.names = units, stringsAsFactors = FALSE)
  names(meta) <- unit
  for (n in shared_columns) {
    v <- lapply(units, function(u) unique(metadata[[n]][uid == u]))
    if (any(lengths(v) != 1L) || any(vapply(v, anyNA, logical(1))))
      stop("shared attribute '", n, "' conflicts or is missing within an independent unit.", call. = FALSE)
    meta[[n]] <- metadata[[n]][match(units, uid)]
  }
  n_profiles <- vapply(units, function(u) sum(uid == u), integer(1))
  meta$.n_profiles <- n_profiles
  roles <- .ps_ph_roles_for_matrix(psobj, colnames(H))
  known <- names(roles)[roles == "known"]
  if (!length(known))
    stop("The component table must identify all Known pathways.", call. = FALSE)
  mean_H <- .ps_au_mean_activity_by_unit(H, uid, units)
  share <- .ps_ks_compute_known_share(mean_H, known)
  out <- list(schema = "PathwaySpectra_analysis_view_v1", origin_api = "ps_aggregate_units",
    analysis_unit = unit, activity = mean_H, analysis_activity = mean_H,
    metadata = meta, analysis_metadata = meta, component_roles = roles,
    known_columns = known, known_coefficient_share = share,
    projection = psobj$projection, fit = psobj$fit,
    label_conditioned = isTRUE(psobj$label_conditioned),
    aggregation = list(method = method, unit_column = unit, shared_columns = shared_columns,
      mapping = data.frame(profile_id = rownames(H), unit_id = uid, stringsAsFactors = FALSE)),
    provenance = list(origin_api = "ps_aggregate_units", source_origin_api = psobj$origin_api,
      denominator = "all explicit Known coefficients after raw Activity means"))
  class(out) <- c("ps_analysis_view", "list")
  out
}

# Callers determine row alignment, filtering, and independent-unit order.
.ps_au_mean_activity_by_unit <- function(H, unit_id, units) {
  means <- vapply(units, function(u) {
    colMeans(H[unit_id == u, , drop = FALSE])
  }, numeric(ncol(H)))
  # Keep the unit-by-component shape when there is one component or unit.
  out <- t(matrix(means, nrow = ncol(H), ncol = length(units)))
  dimnames(out) <- list(units, colnames(H))
  out
}

.ps_simple_forbidden_dots <- c(
  "settings", "ps_args", "control", "state", "state_column",
  "cell_type", "cell_type_column", "treatment", "treatment_column",
  "response", "response_column", "outcome", "group", "group_column",
  "label_column"
)

#####################################################################
############## Fit settings, component roles and Share ##############
#####################################################################

.ps_fap_check_project_options <- function(pars) {
  for (name in c("chunk_size", "num_cores")) {
    x <- pars[[name]]
    if (!.ps_u_is_positive_integer(x)) {
      stop(name, " must be one positive integer.", call. = FALSE)
    }
  }
  x <- pars$minimum_gene_coverage
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x <= 0 || x > 1) {
    stop("minimum_gene_coverage must be one number in (0, 1].",
         call. = FALSE)
  }
  if (!is.logical(pars$verbose) || length(pars$verbose) != 1L ||
      is.na(pars$verbose)) {
    stop("verbose must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(pars)
}

# Defaults for the advanced settings the fit and projection functions accept through `...`.
.ps_core_defaults <- list(
  k = "bounded_dg",
  tau = 0.08,
  n_hvg = 2000L,
  min_core_genes = 5L,
  dedup_jaccard = 0.95,
  detection_min_count = 1,
  detection_min_fraction = 0.05,
  detection_min_samples = 2L,
  exclude_nmf_regex = "(?i)^(MT-|RPL|RPS)",
  seed = 12345L,
  nmf_algo = "HALS",
  overlap_alpha = 0.5,
  num_cores = 1L,
  novelty_overlap_threshold = 0.15,
  novelty_fdr = 0.10,
  auto_tolerance = 1e-5
)

.ps_sc_extra_defaults <- list(
  assay = "RNA",
  counts_layer = "counts",
  reduction = "pca",
  n_pcs = 30L,
  hvg_features = 2000L,
  sample_column = NULL,
  patient_column = NULL,
  target_supercells = NULL,
  max_fraction = 0.10,
  max_supercells = 1500L,
  k_knn = 15L,
  do_approx = FALSE,
  approx_N = 30000L,
  block_size = 10000L,
  igraph_clustering = "walktrap",
  metacell_num_cores = 1L,
  use_mcrigor = TRUE,
  mcrigor_feature_use = 2000L,
  mcrigor_aggregate_method = "mean",
  mcrigor_Nrep = 1L,
  mcrigor_test_cutoff = 0.05,
  drop_dubious = TRUE,
  projection_chunk_size = 256L,
  minimum_gene_coverage = 0.80,
  out_assay = "PS",
  verbose = TRUE
)

.ps_projection_defaults <- list(
  assay = "RNA",
  counts_layer = "counts",
  sample_column = NULL,
  patient_column = NULL,
  chunk_size = 256L,
  num_cores = 1L,
  minimum_gene_coverage = 0.80,
  out_assay = "PS",
  verbose = TRUE
)

.ps_supercell_only <- c(
  "reduction", "n_pcs", "hvg_features", "target_supercells", "max_fraction",
  "max_supercells", "k_knn", "do_approx", "approx_N", "block_size",
  "igraph_clustering", "metacell_num_cores", "use_mcrigor", "mcrigor_feature_use",
  "mcrigor_aggregate_method", "mcrigor_Nrep", "mcrigor_test_cutoff", "drop_dubious"
)

# Bulk fitting accepts expression-scaled inputs, so it names the detection floor accordingly.
.ps_bulk_tau_allowed <- sub("^detection_min_count$", "detection_min_expression",
                            names(.ps_core_defaults))
.ps_sc_allowed <- c(names(.ps_sc_extra_defaults), names(.ps_core_defaults))
.ps_pb_allowed <- setdiff(.ps_sc_allowed, c(.ps_supercell_only, "sample_column", "patient_column"))

.ps_pbul_check_bulk_projection <- function(x) {
  if (!inherits(x, "ps_bulk_projection") || is.null(x$dictionary_matrix) ||
      is.null(x$solver_expression) || !identical(x$input_scale, "supplied_log"))
    stop("Supply a bulk projection with its dictionary and supplied-log solver expression.", call. = FALSE)
  invisible(x)
}

.ps_ks_plot_measure <- function(measure) {
  if (identical(measure, "share")) {
    stop('Choose "known_share" for Share ',
         'or "all_share" to include retained Unknown modules.', call. = FALSE)
  }
  if (!is.character(measure) || length(measure) != 1L || is.na(measure) ||
      !measure %in% c("activity", "known_share", "all_share")) {
    stop('measure must be "activity", "known_share" or "all_share".', call. = FALSE)
  }
  measure
}

.ps_ks_plot_label <- function(measure) {
  switch(measure, activity = "Activity", known_share = "Share", all_share = "Share (Known + Unknown)")
}

.ps_ks_check_plot_components <- function(psobj, components, measure) {
  if (identical(measure, "activity") || !length(components)) return(invisible(NULL))
  roles <- .ps_ph_roles_for_matrix(psobj, components)
  excluded <- roles %in% c("background", "unallocated")
  if (identical(measure, "known_share")) excluded <- excluded | roles == "unknown"
  if (any(excluded)) {
    support <- if (identical(measure, "known_share")) "Known pathways" else
      "Known pathways and retained Unknown modules"
    stop(measure, " is available for ", support, ". Unsupported component(s): ",
         paste(components[excluded], collapse = ", "), ".", call. = FALSE)
  }
  invisible(NULL)
}

.ps_au_validate_analysis_view <- function(x) {
  h <- x$analysis_activity
  m <- x$analysis_metadata
  if (!inherits(x, "ps_analysis_view") || !is.matrix(h) || !is.data.frame(m) ||
      is.null(rownames(h)) || !identical(rownames(m), rownames(h)))
    stop("Analysis view Activity/metadata axes are invalid.", call. = FALSE)
  if (!length(x$known_columns) || !all(x$known_columns %in% colnames(h)))
    stop("Analysis view must identify its Known Activity columns.", call. = FALSE)
  invisible(x)
}

.ps_fap_limit_unknown_roles <- function(fit, roles) {
  role_names <- names(roles)
  roles <- as.character(roles)
  names(roles) <- role_names
  unknown_index <- !is.na(roles) & roles == "unknown"
  if (!any(unknown_index)) return(roles)
  hvg_unknown <- if (is.list(fit) && is.list(fit$unknown_core)) names(fit$unknown_core)
  keep_unknown <- names(roles) %in% hvg_unknown
  roles[unknown_index & !keep_unknown] <- "background"
  roles
}

.ps_fap_read_component_roles <- function(fit, columns) {
  declared <- fit$component_roles
  .ps_cg_check_columns(declared, "component_roles")
  if (all(c("component", "role") %in% colnames(declared))) {
    roles <- stats::setNames(as.character(declared$role), as.character(declared$component))
    out <- unname(roles[columns])
    out[is.na(out)] <- "other"
    out <- stats::setNames(out, columns)
    return(.ps_fap_limit_unknown_roles(fit, out))
  }
  role <- ifelse(
    grepl("^Unknown", columns), "unknown",
    ifelse(
      grepl("^(Background|Noise)", columns), "background",
      ifelse(grepl("^Unallocated", columns), "unallocated", "known")
    )
  )
  role <- stats::setNames(role, columns)
  .ps_fap_limit_unknown_roles(fit, role)
}

.ps_ks_compute_known_share <- function(matrix, known) {
  if (!is.matrix(matrix) || !is.numeric(matrix) ||
      is.null(rownames(matrix)) || is.null(colnames(matrix)) ||
      anyNA(rownames(matrix)) || anyNA(colnames(matrix)) ||
      anyDuplicated(rownames(matrix)) || anyDuplicated(colnames(matrix)) ||
      any(!nzchar(rownames(matrix))) || any(!nzchar(colnames(matrix)))) {
    stop("Share calculation requires a numeric matrix with unique row and column names.", call. = FALSE)
  }
  if (!is.character(known) || !length(known) || anyNA(known) ||
      any(!nzchar(known)) || anyDuplicated(known)) {
    stop("Component IDs for share calculation must be unique and non-empty.", call. = FALSE)
  }
  missing_known <- setdiff(known, colnames(matrix))
  if (length(missing_known)) {
    stop("The Activity matrix is missing component(s) required for share calculation: ",
         paste(missing_known, collapse = ", "), call. = FALSE)
  }

  known_activity <- matrix[, known, drop = FALSE]
  # A missing Known coefficient makes the total unknown.
  denominator <- rowSums(known_activity)
  finite_activity <- rowSums(!is.finite(known_activity)) == 0L
  nonnegative_activity <- rowSums(is.finite(known_activity) & known_activity < 0) == 0L
  valid <- finite_activity & nonnegative_activity & is.finite(denominator)
  estimable <- valid & denominator > 0
  share_percent <- matrix(NA_real_, nrow(known_activity), ncol(known_activity),
                          dimnames = dimnames(known_activity))
  if (any(estimable)) {
    share_percent[estimable, ] <-
      sweep(known_activity[estimable, , drop = FALSE], 1L, denominator[estimable], "/") * 100
  }

  status <- rep("NOT_ESTIMABLE", nrow(known_activity))
  reason <- rep("ZERO_KNOWN_TOTAL", nrow(known_activity))
  status[estimable] <- "ESTIMABLE"
  reason[estimable] <- "POSITIVE_KNOWN_TOTAL"
  tiny_positive <- estimable & denominator <= .Machine$double.eps
  status[tiny_positive] <- "TINY_POSITIVE"
  reason[tiny_positive] <- "EXACT_POSITIVE_DENOMINATOR_NO_EPS_FLOOR"
  reason[!finite_activity] <- "NONFINITE_KNOWN_VALUE"
  reason[finite_activity & !nonnegative_activity] <- "NEGATIVE_KNOWN_VALUE"
  reason[finite_activity & nonnegative_activity & !is.finite(denominator)] <-
    "NONFINITE_KNOWN_TOTAL"
  unit_status <- data.frame(
    unit_id = rownames(known_activity),
    denominator = denominator,
    estimable = estimable,
    status = status,
    reason = reason,
    stringsAsFactors = FALSE
  )
  list(share_percent = share_percent, unit_status = unit_status, known_columns = known)
}
