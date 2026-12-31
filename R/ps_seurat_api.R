#################################################
############## Single-cell fitting ##############
#################################################

#' Fit PathwaySpectra to a Seurat object
#'
#' @param seuobj Seurat object with one raw RNA counts layer covering all cells
#'   in the selected assay. Join split counts with `SeuratObject::JoinLayers()`
#'   first. SCT corrected assays are rejected.
#' @param gene_sets An MSigDB preset, a local GMT path, or a named list.
#'   See [ps_fit_bulk()] for presets, species mapping, and Reactome handling.
#' @param species Either `"human"` or `"mouse"`.
#' @param supercell With `TRUE` (default), build SuperCells separately for each
#'   sample and check them with mcRigor by default. With `FALSE`, fit all cells
#'   directly without downsampling.
#' @param gene_id_type Output identifier column for presets, `"symbol"` (default) or `"ensembl"`.
#'   This declaration is optional for local GMT files and named lists.
#'   Matching retains case and Ensembl version suffixes.
#' @param ... Named advanced thresholds/settings. With the default HALS NMF,
#'   `num_cores` sets the NNLS and projection thread budget (default one).
#'   HALS always uses a single-thread budget. The fit rejects label and
#'   outcome arguments. `out_assay` must name a new
#'   assay; with `supercell=FALSE`, explicit SuperCell-only controls are rejected.
#'   `tau = 0.08`, `min_core_genes = 5`, and `dedup_jaccard = 0.95` are
#'   fixed values. The fit compares `tau` and `dedup_jaccard` using
#'   `all.equal` and requires `min_core_genes` to be numeric and exactly 5.
#'   The fit records requested and used values.
#'   If a fixed integer `k` exceeds the discovery rank limit, the fit caps
#'   it with a warning and records the requested and effective ranks.
#'   The default NMF-only exclusion matches `MT-`, `RPL`, and `RPS` symbol
#'   prefixes regardless of case. Custom patterns use their own case settings.
#'   The default pattern cannot identify these genes from Ensembl IDs.
#'   This workflow uses bounded
#'   DG to select the rank by default,
#'   requires a non-empty `Background_noncore`, and checks that the dictionary
#'   has full column rank before NNLS. The fit also requires at least 10 solver
#'   genes that pass QC, at least 5 eligible discovery genes after NMF-only
#'   exclusion, and at least 3 units for an effective rank of 2 or more.
#'   `hvg_features` applies only when the function builds PCA. Seurat uses
#'   its own default seed for PCA.
#'   `metacell_num_cores` sets the maximum number of workers for building
#'   SuperCells across samples and defaults to one.
#'   `label_fields_used` lists the labels used in this call. If you supply
#'   a reduction, that field does not describe how it was built. `supercell = FALSE` keeps all cells.
#'   To use mcRigor with SuperCells, pass `assay = "RNA"` or keep its default
#'   and set the Seurat object's default assay to RNA. Disable mcRigor to fit
#'   another supported assay.
#'   `drop_dubious = TRUE` stops if no eligible constructed units remain.
#'   If all SuperCells of a sample fail mcRigor filtering, the fit excludes
#'   that sample with a warning. Its cells still receive projected Activity.
#' @details When the function builds PCA, pass the Seurat object by name in
#'   this call and in wrappers, for example `ps_fit_sc(seu, ...)`.
#'   If a wrapper passes a long vector, bind that vector to a name before
#'   passing it as an argument.
#'
#'   `verbose = TRUE` writes stage starts, completions, errors and elapsed times to standard error. These lines are separate from R message conditions.
#'   `verbose = FALSE` hides the stage lines. Warnings, errors and ordinary R messages keep their usual handling.
#' @return A `psobj` containing the fixed fit and cell projection.
#'   Use [ps_known_coefficient_share()] with the fitted object to obtain
#'   Share as reported in the paper. The `psobj$share` matrix reports
#'   each component's share of total input.
#'   `membership` retains every constructed SuperCell assignment;
#'   `fit_membership` marks cells from excluded dubious units as `NA`, and
#'   `kept_membership` contains only cells represented in the training counts.
#'   `aggregation$samples` counts input samples. `aggregation$samples_in_fit`
#'   counts samples retained for fitting and `aggregation$dropped_sample_ids`
#'   lists the excluded sample IDs.
#' @examples
#' if (requireNamespace("Seurat", quietly = TRUE)) {
#'   x <- outer(1:48, 1:6, function(i, j) 10 + (i * (j + 1L)) %% 19)
#'   dimnames(x) <- list(paste0("g", 1:48), paste0("s", 1:6))
#'   sets <- list(A = paste0("g", 1:8), B = paste0("g", 9:16), C = paste0("g", 17:24))
#'   cells <- Seurat::CreateSeuratObject(counts = Matrix::Matrix(x, sparse = TRUE))
#'   fit <- ps_fit_sc(cells, gene_sets = sets, supercell = FALSE, k = 2L)
#'   dim(fit$activity)
#' }
#' @export
ps_fit_sc <- function(seuobj, gene_sets = "hallmark", species = "human",
                      supercell = TRUE, gene_id_type = c("symbol", "ensembl"), ...) {
  .ps_fap_fit_single_cell(
    seuobj = seuobj, gene_sets = gene_sets, species = species,
    supercell = supercell, gene_id_type = gene_id_type,
    gene_id_type_declared = !missing(gene_id_type), dots = list(...)
  )
}

.ps_fap_fit_single_cell <- function(seuobj, gene_sets = "hallmark", species = "human",
                            supercell = TRUE, gene_id_type = "symbol",
                            gene_id_type_declared = !missing(gene_id_type),
                            dots = list(), caller = "ps_fit_sc") {
  if (!is.logical(supercell) || length(supercell) != 1L || is.na(supercell)) {
    stop("supercell must be TRUE or FALSE.", call. = FALSE)
  }
  dots <- .ps_fap_check_extra_options(dots, .ps_sc_allowed, caller)
  unused <- if (!supercell) intersect(names(dots), .ps_supercell_only)
  if (length(unused)) {
    stop("Unused SuperCell control(s) with supercell=FALSE: ",
         paste(unused, collapse = ", "), ".", call. = FALSE)
  }
  pars <- .ps_fap_sc_options(seuobj, dots)
  .ps_fap_read_sample_ids(seuobj, pars)
  # PCA and SuperCell construction can also set the session seed.
  rng <- .ps_sw_save_rng()
  on.exit(.ps_sw_restore_rng(rng), add = TRUE)
  kinds <- c("Mersenne-Twister", "Inversion", "Rejection")
  if (supercell && !identical(rng$kind, kinds)) do.call(RNGkind, as.list(kinds))
  species <- .ps_fap_validate_species(species)
  counts <- .ps_fap_get_seurat_counts(seuobj, pars$assay, pars$counts_layer)
  gs <- .ps_fap_resolve_gene_sets(gene_sets, species, gene_id_type, gene_id_type_declared)
  gs <- .ps_fap_note_gene_id_filter(gs, pars$exclude_nmf_regex)
  trained <- .ps_fap_fit_seurat_units(seuobj, counts, gs, pars, supercell, caller)
  cell_projection <- .ps_sc_run_sc_stage("projection", pars$verbose, .ps_fd_project_dictionary(
    counts = counts, fit = trained$fit,
    sample_id = trained$sample_id, patient_id = trained$patient_id,
    unit_id = colnames(counts), chunk_size = pars$projection_chunk_size,
    num_cores = pars$num_cores,
    minimum_gene_coverage = pars$minimum_gene_coverage, unit_type = "cell"
  ), caller = caller)
  cell_projection$provenance <- c(cell_projection$provenance, .ps_fap_gene_set_source(gs))
  seu_copy <- .ps_fap_add_projection_assay(seuobj, cell_projection, pars$out_assay)
  display_meta <- seuobj@meta.data[colnames(counts), , drop = FALSE]
  out <- .ps_fap_make_psobj(
    origin_api = "ps_fit_sc", fit_type = "single_cell", fit = trained$fit,
    gene_sets_info = gs,
    analysis_activity = trained$fit$raw_activity_matrix,
    analysis_share = trained$fit$closed_allocation_proportion_matrix,
    analysis_expression = trained$fit$training_expression,
    analysis_metadata = trained$unit_meta,
    display_activity = cell_projection$raw_activity_matrix,
    display_share = cell_projection$closed_allocation_proportion_matrix,
    metadata = display_meta, aggregation = trained$aggregation,
    projection = cell_projection, seurat = seu_copy,
    membership = trained$membership,
    training_scale = "raw_count_sum_then_log2_CPM_plus_1"
  )
  out$provenance <- c(
    out$provenance, .ps_fap_read_assay_map(seu_copy, pars$out_assay)
  )
  out$fit_membership <- trained$fit_membership
  out$kept_membership <- trained$kept_membership
  out
}

.ps_fap_sc_options <- function(seuobj, dots) {
  pars <- .ps_d_with_defaults(c(.ps_sc_extra_defaults, .ps_core_defaults), dots)
  if (!.ps_u_is_positive_integer(pars$metacell_num_cores)) {
    stop("metacell_num_cores must be a positive integer.", call. = FALSE)
  }
  pars <- .ps_fap_check_fit_options(pars)
  .ps_fap_check_project_options(list(
    chunk_size = pars$projection_chunk_size,
    num_cores = pars$num_cores,
    minimum_gene_coverage = pars$minimum_gene_coverage,
    verbose = pars$verbose
  ))
  .ps_fap_check_output_assay(seuobj, pars$out_assay)
  pars
}

.ps_fap_read_sample_ids <- function(seuobj, pars) {
  meta <- seuobj@meta.data
  .ps_cg_check_columns(meta)
  sample_column <- pars$sample_column %||% "orig.ident"
  if (is.null(pars$sample_column) && !"orig.ident" %in% names(meta)) {
    stop("No sample column was found. Set sample_column or add orig.ident to the metadata.", call. = FALSE)
  }
  sample <- .ps_fap_check_metadata_column(meta, sample_column, "sample_column")
  patient <- if (is.null(pars$patient_column)) sample else
    .ps_fap_check_metadata_column(meta, pars$patient_column, "patient_column")
  mapping <- unique(data.frame(sample = sample, patient = patient,
                               stringsAsFactors = FALSE))
  if (anyDuplicated(mapping$sample)) {
    stop("Each sample_column value must map to exactly one patient_column value.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.ps_fap_fit_seurat_units <- function(seuobj, counts, gene_sets_info, pars, supercell,
                                     caller = "ps_fit_sc") {
  cells <- colnames(counts)
  meta <- seuobj@meta.data[cells, , drop = FALSE]
  sample_column <- pars$sample_column %||% "orig.ident"
  sample_id <- .ps_iu_as_id(meta[[sample_column]])
  patient_id <- .ps_iu_as_id(meta[[pars$patient_column %||% sample_column]])
  names(sample_id) <- names(patient_id) <- cells

  .ps_csa_check_sc_flag(pars$use_mcrigor, "use_mcrigor")
  .ps_csa_check_sc_flag(pars$drop_dubious, "drop_dubious")
  .ps_csa_check_mcrigor_assay(
    pars$assay, if (isTRUE(supercell) && isTRUE(pars$use_mcrigor))
      Seurat::DefaultAssay(seuobj) else NA_character_,
    isTRUE(supercell) && isTRUE(pars$use_mcrigor))
  pca_source <- "not_used_supercell_false"
  mcrigor <- NULL
  if (isTRUE(supercell)) {
    prepared <- .ps_fap_prepare_seurat_pca(
      seuobj, pars$assay, pars$reduction, as.integer(pars$n_pcs),
      as.integer(pars$hvg_features), as.integer(pars$seed), pars$verbose
    )
    seu_work <- prepared$seurat
    pca_source <- prepared$source
    sc <- .ps_sc_run_sc_stage("SuperCell", pars$verbose, .ps_sm_group_supercells(
      seu = seu_work, reduction = pars$reduction, n_pcs = pars$n_pcs,
      target_metacells = pars$target_supercells, max_fraction = pars$max_fraction,
      max_metacells = pars$max_supercells, k_knn = pars$k_knn,
      do_approx = pars$do_approx, approx_N = pars$approx_N,
      block_size = pars$block_size,
      igraph_clustering = pars$igraph_clustering, seed = pars$seed,
      cell_split_condition = stats::setNames(sample_id, cells),
      split_num_cores = pars$metacell_num_cores,
      verbose = pars$verbose
    ))
    membership <- sc$membership[cells]
    if (anyNA(membership)) stop("Each cell must belong to a SuperCell.", call. = FALSE)
    keep <- NULL
    if (isTRUE(pars$use_mcrigor)) {
      .ps_csa_check_mcrigor_assay(pars$assay, Seurat::DefaultAssay(seu_work), TRUE)
      mcrigor <- .ps_sc_run_sc_stage("mcRigor", pars$verbose, .ps_sm_check_metacells(
        seu = seu_work, membership = membership, assay_type = "RNA",
        feature_use = pars$mcrigor_feature_use,
        aggregate_method = pars$mcrigor_aggregate_method,
        Nrep = pars$mcrigor_Nrep, test_cutoff = pars$mcrigor_test_cutoff,
        verbose = pars$verbose
      ))
      if (isTRUE(pars$drop_dubious)) {
        if (is.null(names(mcrigor$mc_label))) {
          stop("mcRigor labels could not be matched to SuperCells; requested filtering cannot be applied.",
               call. = FALSE)
        }
        keep <- mcrigor$trustworthy_metacells
        if (!length(keep)) {
          stop("mcRigor returned no trustworthy SuperCells; fitting stopped.",
               call. = FALSE)
        }
      }
    }
    built <- .ps_sm_metacell_expression(
      counts = counts, membership = membership, metacell_keep = keep,
      verbose = pars$verbose
    )
    unit_counts <- built$counts
    unit_cells <- split(names(membership), as.character(membership))
    unit_cells <- unit_cells[colnames(unit_counts)]
    unit_sample <- vapply(unit_cells, function(z) unique(sample_id[z]), character(1))
    unit_patient <- vapply(unit_cells, function(z) unique(patient_id[z]), character(1))
    unit_meta <- data.frame(
      unit_id = colnames(unit_counts), sample_id = unit_sample,
      patient_id = unit_patient,
      n_cells = as.numeric(built$metacell_sizes[colnames(unit_counts)]),
      stringsAsFactors = FALSE, row.names = colnames(unit_counts)
    )
    aggregation <- list(
      method = "sample_isolated_supercell_mcrigor", supercell = TRUE,
      cells_in = length(cells), units_out = ncol(unit_counts),
      samples = length(unique(sample_id)), patients = length(unique(patient_id)),
      sample_crossing = 0L, patient_crossing = 0L,
      construction_fields = c(sample_column, pars$reduction),
      label_fields_used = character(), pca_source = pca_source,
      mcrigor_used = isTRUE(pars$use_mcrigor),
      dubious_dropped = if (isTRUE(pars$drop_dubious) && !is.null(mcrigor))
        length(mcrigor$dubious_metacells) else 0L
    )
  } else {
    if (ncol(counts) > 100000L || length(counts@x) > 5e8) {
      warning(
        "The object is large. With supercell = FALSE, the fit uses every cell ",
        "without downsampling.", call. = FALSE
      )
    }
    unit_counts <- counts
    membership <- stats::setNames(cells, cells)
    unit_meta <- data.frame(
      unit_id = cells, sample_id = unname(sample_id), patient_id = unname(patient_id),
      n_cells = 1L, stringsAsFactors = FALSE, row.names = cells
    )
    aggregation <- list(
      method = "raw_cells", supercell = FALSE, cells_in = length(cells),
      units_out = length(cells), samples = length(unique(sample_id)),
      patients = length(unique(patient_id)), sample_crossing = 0L,
      patient_crossing = 0L, construction_fields = sample_column,
      label_fields_used = character(), pca_source = pca_source,
      mcrigor_used = FALSE, dubious_dropped = 0L
    )
  }

  training_membership <- .ps_fap_training_membership(
    membership, colnames(unit_counts)
  )
  aggregation$units_constructed <- length(unique(as.character(
    membership[!is.na(membership)]
  )))
  aggregation$units_kept_for_fit <- ncol(unit_counts)
  aggregation$units_excluded_from_fit <-
    length(training_membership$dropped_unit_ids)
  aggregation$cells_kept_for_fit <- training_membership$cells_kept
  aggregation$cells_excluded_from_fit <- training_membership$cells_excluded
  aggregation$dropped_unit_ids <- training_membership$dropped_unit_ids
  aggregation$samples_in_fit <- length(unique(unit_meta$sample_id))
  aggregation$patients_in_fit <- length(unique(unit_meta$patient_id))
  lost <- setdiff(unique(sample_id), unit_meta$sample_id)
  aggregation$dropped_sample_ids <- lost
  if (length(lost)) {
    warning("No SuperCells from sample(s) ", paste(lost, collapse = ", "),
            " passed mcRigor filtering. The fit uses ", aggregation$samples_in_fit,
            " of ", aggregation$samples,
            " samples. Set drop_dubious = FALSE to keep all SuperCells.",
            call. = FALSE)
  }

  fit <- .ps_sc_run_sc_stage("fit", pars$verbose, .ps_fd_fit_dictionary(
    counts = unit_counts,
    sample_id = stats::setNames(unit_meta$sample_id, rownames(unit_meta)),
    patient_id = stats::setNames(unit_meta$patient_id, rownames(unit_meta)),
    known_gene_sets = gene_sets_info$value,
    msigdb = identical(gene_sets_info$source_type, "msigdb"),
    reactome = identical(gene_sets_info$source_type, "msigdb") &&
      identical(gene_sets_info$source, "reactome"),
    k = pars$k, tau = pars$tau, n_hvg = pars$n_hvg,
    min_core_genes = pars$min_core_genes, dedup_jaccard = pars$dedup_jaccard,
    detection_min_count = pars$detection_min_count,
    detection_min_fraction = pars$detection_min_fraction,
    detection_min_samples = pars$detection_min_samples,
    exclude_nmf_regex = pars$exclude_nmf_regex, seed = pars$seed,
    nmf_algo = pars$nmf_algo, overlap_alpha = pars$overlap_alpha,
    num_cores = pars$num_cores,
    novelty_overlap_threshold = pars$novelty_overlap_threshold,
    novelty_fdr = pars$novelty_fdr, auto_tolerance = pars$auto_tolerance,
    metacell_membership = training_membership$fit_membership,
    metacell_metadata = unit_meta[, c("sample_id", "patient_id"), drop = FALSE]
  ), caller = caller)
  list(
    fit = fit, membership = membership,
    fit_membership = training_membership$fit_membership,
    kept_membership = training_membership$kept_membership,
    unit_meta = unit_meta, aggregation = aggregation,
    sample_id = sample_id, patient_id = patient_id
  )
}

############################################################
############## Assay checks and preprocessing ##############
############################################################

# Input checks for single-cell preprocessing.
.ps_csa_check_sc_flag <- function(x, label) {
  if (!is.logical(x) || length(x) != 1L || is.na(x))
    stop(label, " must be one non-missing logical.", call. = FALSE)
  invisible(TRUE)
}

.ps_csa_check_mcrigor_assay <- function(selected_assay, default_assay, enabled) {
  if (enabled && (!identical(selected_assay, "RNA") ||
                  !identical(default_assay, selected_assay)))
    stop("PathwaySpectra runs mcRigor only when both the selected and default assays are 'RNA'. Set DefaultAssay to 'RNA' and select the RNA assay, or disable mcRigor.", call. = FALSE)
  invisible(NULL)
}


.ps_fap_prepare_seurat_pca <- function(seu, assay, reduction, n_pcs,
                                       hvg_features, seed, verbose) {
  have <- reduction %in% names(seu@reductions)
  if (have) {
    emb <- Seurat::Embeddings(seu, reduction = reduction)
    have <- ncol(emb) >= n_pcs && identical(rownames(emb), Seurat::Cells(seu))
  }
  if (have) return(list(seurat = seu, source = "existing_reduction"))
  if (!identical(reduction, "pca")) {
    stop("reduction='", reduction, "' is absent or has fewer than n_pcs dimensions.",
         call. = FALSE)
  }
  .ps_sc_check_seurat_calls()
  if (verbose) message("[ps_fit_sc] computing PCA on a copy of the Seurat object")
  seu <- .ps_sc_run_sc_stage("Normalize", verbose, Seurat::NormalizeData(seu, assay = assay, verbose = FALSE))
  seu <- .ps_sc_run_sc_stage("HVG", verbose, Seurat::FindVariableFeatures(
    seu, assay = assay, nfeatures = as.integer(hvg_features), verbose = FALSE
  ))
  features <- Seurat::VariableFeatures(seu, assay = assay)
  seu <- .ps_sc_run_sc_stage("Scale", verbose,
    Seurat::ScaleData(seu, assay = assay, features = features, verbose = FALSE))
  seu <- .ps_sc_run_sc_stage("PCA", verbose, Seurat::RunPCA(
    seu, assay = assay, features = features, npcs = as.integer(n_pcs),
    reduction.name = reduction, verbose = FALSE
  ))
  list(seurat = seu, source = "pca_computed_on_copy")
}

.ps_sc_check_seurat_calls <- function(calls = sys.calls()) {
  for (call in calls) {
    if (!is.call(call)) next
    args <- rlang::node_cdr(call)
    while (!is.null(args)) {
      arg <- rlang::node_car(args)
      if (rlang::is_missing(arg)) {
        args <- rlang::node_cdr(args)
        next
      }
      if (inherits(arg, "Seurat")) {
        .ps_u_stop_error(
          "PCA needs the Seurat object to be passed by name. Assign it to a variable before calling the function.",
          "ps_seurat_parenting_compatibility_error"
        )
      }
      if (is.atomic(arg) && length(arg) > 16384L) {
        .ps_u_stop_error(
          "PCA found a long vector passed directly as an argument. Assign it to a variable and pass it by name.",
          "ps_seurat_parenting_compatibility_error"
        )
      }
      args <- rlang::node_cdr(args)
    }
  }
  invisible(NULL)
}

.ps_sc_run_sc_stage <- function(stage, verbose, expr, caller = "ps_fit_sc") {
  completed <- FALSE
  if (isTRUE(verbose)) {
    started <- unname(proc.time()[["elapsed"]])
    .ps_sc_report_sc_stage(stage, "start", caller = caller)
    on.exit({
      if (!completed) .ps_sc_report_sc_stage(stage, "error", started, caller)
    }, add = TRUE)
  }
  value <- expr
  completed <- TRUE
  if (isTRUE(verbose)) .ps_sc_report_sc_stage(stage, "end", started, caller)
  value
}

.ps_sc_report_sc_stage <- function(stage, status, started = NULL, caller = "ps_fit_sc") {
  text <- paste0("[", caller, "][", stage, "] ", status)
  if (!is.null(started)) {
    elapsed <- unname(proc.time()[["elapsed"]]) - started
    text <- paste0(text, " elapsed_sec=", formatC(elapsed, digits = 3L, format = "f"))
  }
  # Write progress to stderr so a message handler cannot mask the original error.
  tryCatch(cat(text, "\n", file = stderr(), sep = ""),
           error = function(e) invisible(NULL))
  invisible(NULL)
}


###################################################
############## Metacell construction ##############
###################################################

# Allocate and aggregate SuperCells within sample boundaries.
.ps_sm_strata <- function(labels) {
  sort(unique(as.character(labels)), method = "radix")
}

.ps_sm_group_supercells <- function(seu, reduction, n_pcs, target_metacells, max_fraction,
                                    max_metacells, k_knn, do_approx, approx_N, block_size,
                                    igraph_clustering, seed, cell_split_condition,
                                    split_num_cores, verbose) {
  .ps_si_require_package(
    "SuperCell", "remotes::install_github('GfellerLab/SuperCell')"
  )

  igraph_clustering <- match.arg(igraph_clustering, c("walktrap", "louvain"))

  n_cells <- ncol(seu)
  pick <- .ps_sm_choose_metacell_count(
    n_cells = n_cells,
    target_metacells = target_metacells,
    max_fraction = max_fraction,
    max_metacells = max_metacells,
    verbose = verbose
  )
  target <- pick$target


  emb <- Seurat::Embeddings(seu, reduction = reduction)
  if (ncol(emb) < n_pcs) {
    stop(sprintf("reduction='%s' has only %d dims, less than n_pcs=%d. Lower n_pcs or rerun the reduction.", reduction, ncol(emb), n_pcs))
  }
  emb <- emb[, seq_len(n_pcs), drop = FALSE]

  # SuperCell's gamma is defined as gamma = (#cells) / (#metacells)
  gamma <- as.numeric(n_cells / target)

  if (is.null(do_approx)) do_approx <- (n_cells > 50000)
  if (!.ps_u_is_positive_integer(split_num_cores)) {
    stop("metacell_num_cores must be a positive integer.", call. = FALSE)
  }
  split_num_cores <- as.integer(split_num_cores)

  if (length(cell_split_condition) != nrow(emb) ||
      !all(rownames(emb) %in% names(cell_split_condition))) {
    stop("SuperCell requires a sample ID for every cell in the reduction.", call. = FALSE)
  }
  cell_split_condition <- unname(cell_split_condition[rownames(emb)])

  # Construct an independent graph for each sample stratum.
  strata <- .ps_sm_strata(cell_split_condition)
  hard_stratum <- sprintf("stratum_%05d", match(cell_split_condition, strata))

  if (verbose) {
    message(sprintf("[SuperCell] target_metacells=%d -> gamma=%.3f; do_approx=%s", target, gamma, do_approx))
  }

  stable_strata <- .ps_sm_strata(hard_stratum)
  split_indices <- stats::setNames(
    lapply(stable_strata, function(st) which(hard_stratum == st)),
    stable_strata
  )
  n_by_stratum <- vapply(split_indices, length, integer(1))
  allocation <- .ps_sm_apportion_metacells(n_by_stratum, target)
  allocation_table <- allocation$table
  allocation_table$gamma <-
    allocation_table$n_cells / allocation_table$allocated_target
  allocation_table$seed <- as.integer(seed + seq_len(nrow(allocation_table)) - 1L)

  if (!allocation$audit$exact_request_feasible && verbose) {
    message(sprintf(
      paste0(
        "[SuperCell] requested target=%d is infeasible with %d hard strata; ",
        "using effective target=%d (at least one unit per stratum)."
      ),
      target, length(split_indices), allocation$audit$effective_target
    ))
  }

  tasks <- lapply(seq_along(split_indices), function(i) {
    idx <- split_indices[[i]]
    list(
      embedding = emb[idx, , drop = FALSE],
      allocated_target = allocation_table$allocated_target[i],
      gamma = allocation_table$gamma[i],
      seed = allocation_table$seed[i]
    )
  })

  run_one_split <- function(task, k_knn, n_pcs, do_approx, approx_N,
                            block_size, igraph_clustering) {
    n_group <- nrow(task$embedding)
    if (n_group <= 2L) {
      realized <- min(as.integer(task$allocated_target), n_group)
      return(list(
        membership = if (realized == 1L) {
          rep.int(1L, n_group)
        } else {
          seq_len(n_group)
        },
        gamma = n_group / realized,
        N.SC = realized,
        small_group_fallback = TRUE
      ))
    }
    # SuperCell seeds approximate sampling but not the exact Louvain path.
    if (igraph_clustering == "louvain") {
      set.seed(task$seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
               sample.kind = "Rejection")
    }
    SuperCell::SCimplify_from_embedding(
      X = task$embedding,
      cell.annotation = NULL,
      cell.split.condition = NULL,
      gamma = task$gamma,
      k.knn = min(as.integer(k_knn), n_group - 1L),
      n.pc = min(as.integer(n_pcs), ncol(task$embedding)),
      do.approx = isTRUE(do_approx) && n_group > as.integer(approx_N),
      approx.N = min(as.integer(approx_N), n_group),
      block.size = min(as.integer(block_size), n_group),
      seed = task$seed,
      igraph.clustering = igraph_clustering,
      return.singlecell.NW = FALSE,
      return.hierarchical.structure = FALSE
    )
  }

  environment(run_one_split) <- baseenv()
  workers <- min(split_num_cores, length(tasks))
  if (verbose) {
    message(sprintf(
      "[SuperCell] processing %d independent strata with %d workers",
      length(tasks), workers
    ))
  }
  if (workers == 1L) {
    SC_list <- lapply(
      tasks,
      run_one_split,
      k_knn = k_knn,
      n_pcs = n_pcs,
      do_approx = do_approx,
      approx_N = approx_N,
      block_size = block_size,
      igraph_clustering = igraph_clustering
    )
  } else {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    SC_list <- parallel::parLapply(
      cl,
      tasks,
      run_one_split,
      k_knn = k_knn,
      n_pcs = n_pcs,
      do_approx = do_approx,
      approx_N = approx_N,
      block_size = block_size,
      igraph_clustering = igraph_clustering
    )
  }
  names(SC_list) <- names(split_indices)
  membership <- integer(n_cells)
  next_id <- 0L
  for (i in seq_along(SC_list)) {
    local_membership <- match(
      as.character(SC_list[[i]]$membership),
      unique(as.character(SC_list[[i]]$membership))
    )
    membership[split_indices[[i]]] <- local_membership + next_id
    next_id <- next_id + max(local_membership)
  }
  names(membership) <- rownames(emb)
  if (verbose) {
    message(sprintf(
      "[SuperCell] obtained metacells: N.SC=%d across %d independent strata",
      next_id, length(SC_list)
    ))
  }

  list(membership = membership)
}

# Limit the metacell target by both the cell fraction and the absolute cap.
.ps_sm_choose_metacell_count <- function(n_cells,
                                      target_metacells = NULL,
                                      max_fraction = 0.10,
                                      max_metacells = 1500L,
                                      min_metacells = 50L,
                                      verbose = TRUE) {
  positive_integer <- function(x, label) {
    if (is.complex(x) || !.ps_u_is_positive_integer(x)) {
      stop(label, " must be one positive finite integer.", call. = FALSE)
    }
    as.integer(x)
  }
  n_cells <- positive_integer(n_cells, "n_cells")
  max_metacells <- positive_integer(max_metacells, "max_metacells")
  min_metacells <- positive_integer(min_metacells, "min_metacells")
  if (!is.numeric(max_fraction) || is.complex(max_fraction) ||
      length(max_fraction) != 1L ||
      !is.finite(max_fraction) || max_fraction <= 0 || max_fraction > 1) {
    stop("max_fraction must be one finite fraction in (0, 1].", call. = FALSE)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.", call. = FALSE)
  }
  requested_target <- if (is.null(target_metacells)) NA_integer_ else
    positive_integer(target_metacells, "target_metacells")

  cap_fraction <- as.integer(floor(max_fraction * n_cells))
  cap <- min(max_metacells, cap_fraction)

  if (cap < 1) {
    stop(sprintf("too few cells (%d): max_fraction=%.3f gives cap_fraction=%d, so metacell cap < 1.",
                 n_cells, max_fraction, cap_fraction))
  }

  if (is.null(target_metacells)) {
    target <- cap
  } else {
    target <- requested_target
    if (target > cap) {
      if (verbose)
        message(sprintf("[ps_fit_sc] target_metacells=%d exceeds cap=%d; truncated to cap.", target, cap))
      target <- cap
    }
  }

  if (target < min_metacells && verbose) {
    message(sprintf("[ps_fit_sc] note: target_metacells=%d < min_metacells=%d. Metacells may be too coarse.", target, min_metacells))
  }

  if (verbose) {
    message(sprintf("[ps_fit_sc] n_cells=%d, cap_fraction=%d (%.1f%%), max_metacells=%d -> cap=%d; final target=%d",
                    n_cells, cap_fraction, 100*max_fraction, max_metacells, cap, target))
  }

  list(target = target, cap = cap, cap_fraction = cap_fraction,
       requested_target_input = requested_target,
       target_request_mode = if (is.null(target_metacells)) "auto_cap" else "explicit",
       target_was_clamped = !is.null(target_metacells) && requested_target > cap)
}

# Allocate the global target without crossing sample boundaries.
.ps_sm_apportion_metacells <- function(n_by_stratum, target) {
  if (!is.numeric(n_by_stratum) || !length(n_by_stratum) ||
      any(!is.finite(n_by_stratum)) || any(n_by_stratum < 1) ||
      any(n_by_stratum != floor(n_by_stratum))) {
    stop("n_by_stratum must contain positive integer cell counts.")
  }
  if (is.null(names(n_by_stratum)) || anyNA(names(n_by_stratum)) ||
      any(!nzchar(names(n_by_stratum))) || anyDuplicated(names(n_by_stratum))) {
    stop("n_by_stratum must have unique, non-empty stratum names.")
  }
  if (!is.numeric(target) || length(target) != 1L || !is.finite(target) ||
      target < 1 || target != floor(target)) {
    stop("target must be one positive integer.")
  }

  stratum_names <- names(n_by_stratum)
  stable_order <- order(stratum_names, method = "radix")
  n_by_stratum <- as.integer(n_by_stratum[stable_order])
  names(n_by_stratum) <- stratum_names[stable_order]
  target <- as.integer(target)
  minimum_total <- length(n_by_stratum)
  maximum_total <- sum(n_by_stratum)
  exact_request_feasible <- target >= minimum_total && target <= maximum_total
  effective_target <- min(max(target, minimum_total), maximum_total)

  quota <- as.double(effective_target) * n_by_stratum / maximum_total
  allocation <- pmin(n_by_stratum, pmax(1L, as.integer(floor(quota))))

  # Hamilton/largest-remainder apportionment with lower bound one and upper
  # bound n_cells. Lower-bound repair can make the initial sum too large, so
  # both directions use the largest signed quota discrepancy, breaking ties by name.
  while (sum(allocation) < effective_target) {
    eligible <- which(allocation < n_by_stratum)
    discrepancy <- quota[eligible] - allocation[eligible]
    chosen <- eligible[which.max(discrepancy)]
    allocation[chosen] <- allocation[chosen] + 1L
  }
  while (sum(allocation) > effective_target) {
    eligible <- which(allocation > 1L)
    discrepancy <- allocation[eligible] - quota[eligible]
    chosen <- eligible[which.max(discrepancy)]
    allocation[chosen] <- allocation[chosen] - 1L
  }


  table <- data.frame(
    stratum_id = names(n_by_stratum),
    n_cells = unname(n_by_stratum),
    proportional_quota = unname(quota),
    quota_remainder = unname(quota - floor(quota)),
    allocated_target = unname(allocation),
    stringsAsFactors = FALSE
  )
  list(
    table = table,
    audit = list(
      method = "largest_remainder_with_bounds_1_to_n_cells",
      requested_target = target,
      minimum_feasible_target = as.integer(minimum_total),
      maximum_feasible_target = as.integer(maximum_total),
      exact_request_feasible = exact_request_feasible,
      effective_target = as.integer(effective_target),
      allocated_target = as.integer(sum(allocation))
    )
  )
}


# Match mcRigor's numeric level to the cells per metacell.
.ps_sm_check_metacells <- function(seu,
                             membership,
                             assay_type = "RNA",
                             feature_use = 2000,
                             aggregate_method = c("mean", "geom"),
                             Nrep = 1,
                             test_cutoff = 0.05,
                             thre_smooth = TRUE,
                             thre_bw = 1/6,
                             verbose = TRUE) {
  .ps_si_require_package(
    "mcRigor", "remotes::install_github('JSB-UCLA/mcRigor')"
  )

  aggregate_method <- match.arg(aggregate_method)

  gamma_label <- as.character(round(length(membership) / length(unique(membership))))

  # mcRigor strips Seurat's "g" prefix only for numeric membership IDs.
  membership_num <- as.numeric(membership)
  cell_membership <- data.frame(setNames(list(membership_num), gamma_label),
                               check.names = FALSE)
  rownames(cell_membership) <- names(membership)

  if (verbose) {
    message("[mcRigor] mcRigor_DETECT ... (this step can be slow on large datasets)")
  }

  # mcRigor saves its final table even when step_save is FALSE.
  detect_file <- tempfile("mcRigor-", fileext = ".rds")
  on.exit(unlink(detect_file), add = TRUE)
  detect_res <- mcRigor::mcRigor_DETECT(
    obj_singlecell = seu,
    cell_membership = cell_membership,
    tgamma = gamma_label,
    assay_type = assay_type,
    feature_use = as.integer(feature_use),
    aggregate_method = aggregate_method,
    output_file = detect_file,
    Nrep = as.integer(Nrep),
    test_cutoff = test_cutoff,
    thre_smooth = thre_smooth,
    thre_bw = thre_bw,
    draw = FALSE
  )

  # mcRigor stores results in both detect_res$mc_res and detect_res$obj_metacell$mcRigor.
  # we prefer the obj_metacell meta (more stable).
  mc_label <- NULL
  if (!is.null(detect_res$obj_metacell) && "mcRigor" %in% colnames(detect_res$obj_metacell@meta.data)) {
    mc_label <- detect_res$obj_metacell$mcRigor
  } else {
    mc_label <- detect_res$mc_res
  }

  mc_label <- as.character(mc_label)

  if (is.null(names(mc_label))) {
    if (!is.null(detect_res$obj_metacell)) {
      names(mc_label) <- Seurat::Cells(detect_res$obj_metacell)
    }
  }

  if (is.null(names(mc_label))) {
    warning("[mcRigor] Cannot recover metacell names for status mapping.", call. = FALSE)
    return(list(
      detect_res = detect_res,
      mc_label = mc_label,
      trustworthy_metacells = character(0),
      dubious_metacells = character(0),
      gamma_label = gamma_label
    ))
  }

  trustworthy <- names(mc_label)[mc_label == "trustworthy"]
  dubious <- names(mc_label)[mc_label == "dubious"]

  if (verbose) {
    message(sprintf("[mcRigor] trustworthy=%d, dubious=%d", length(trustworthy), length(dubious)))
  }

  list(
    mc_label = mc_label,
    trustworthy_metacells = trustworthy,
    dubious_metacells = dubious,
    gamma_label = gamma_label
  )
}

.ps_fap_training_membership <- function(membership, training_unit_ids) {
  full_units <- unique(as.character(membership[!is.na(membership)]))
  fit_membership <- membership
  dropped <- !is.na(fit_membership) &
    !as.character(fit_membership) %in% training_unit_ids
  fit_membership[dropped] <- NA
  list(
    fit_membership = fit_membership,
    kept_membership = fit_membership[!is.na(fit_membership)],
    dropped_unit_ids = setdiff(full_units, training_unit_ids),
    cells_kept = sum(!is.na(fit_membership)),
    cells_excluded = sum(is.na(fit_membership))
  )
}

#############################################
############## Spatial fitting ##############
#############################################

#' Fit PathwaySpectra directly to original spatial spots
#'
#' @param spatial_seuobj A spatial Seurat object containing integer-like raw
#'   spot counts. Join split counts with `SeuratObject::JoinLayers()` first.
#'   Images, if present, are kept unchanged.
#' @param gene_sets An MSigDB preset, a local GMT path, or a named list.
#'   See [ps_fit_bulk()] for presets, species mapping, and Reactome handling.
#' @param species Either `"human"` or `"mouse"`.
#' @param gene_id_type Output identifier column for presets, `"symbol"` (default) or `"ensembl"`.
#'   This declaration is optional for local GMT files and named lists.
#'   Matching retains case and Ensembl version suffixes.
#' @param ... Named advanced controls accepted by [ps_fit_sc()]. `assay` may be
#'   supplied explicitly; otherwise `Spatial`, then `RNA`, is used. `SCT` is
#'   never treated as raw counts. SuperCell is never run by this function and
#'   cannot be enabled through `...`; SuperCell-only controls and an existing
#'   `out_assay` are rejected before fitting.
#'   With the default HALS NMF, `num_cores` sets the NNLS and projection
#'   thread budget (default one). HALS always uses a single-thread budget.
#'   The default NMF-only exclusion matches `MT-`, `RPL`, and `RPS` symbol
#'   prefixes regardless of case. Custom patterns use their own case settings.
#'   The default pattern cannot identify these genes from Ensembl IDs.
#'   `tau = 0.08`, `min_core_genes = 5`, and `dedup_jaccard = 0.95` are
#'   fixed values. The fit compares `tau` and `dedup_jaccard` using
#'   `all.equal` and requires `min_core_genes` to be numeric and exactly 5.
#'   The fit records requested and used values.
#' @return A spatial `psobj` fitted at the original spot resolution.
#'   Use [ps_known_coefficient_share()] with the fitted object to obtain
#'   Share as reported in the paper. The `psobj$share` matrix reports
#'   each component's share of total input.
#'   Its Seurat copy retains the original barcode order and Images object.
#' @examples
#' if (requireNamespace("Seurat", quietly = TRUE)) {
#'   x <- outer(1:48, 1:6, function(i, j) 10 + (i * (j + 1L)) %% 19)
#'   dimnames(x) <- list(paste0("g", 1:48), paste0("s", 1:6))
#'   sets <- list(A = paste0("g", 1:8), B = paste0("g", 9:16), C = paste0("g", 17:24))
#'   spots <- Seurat::CreateSeuratObject(
#'     counts = Matrix::Matrix(x, sparse = TRUE), assay = "Spatial")
#'   fit <- ps_fit_spatial(spots, gene_sets = sets, k = 2L)
#'   dim(fit$activity)
#' }
#' @export
ps_fit_spatial <- function(spatial_seuobj, gene_sets = "hallmark",
                           species = "human", gene_id_type = c("symbol", "ensembl"), ...) {
  if (!inherits(spatial_seuobj, "Seurat")) {
    stop("spatial_seuobj must be a Seurat object.", call. = FALSE)
  }
  dots <- list(...)
  if ("supercell" %in% names(dots)) {
    stop(
      "ps_fit_spatial() always fits original spots; do not pass supercell in `...`.",
      call. = FALSE
    )
  }
  assay_supplied <- "assay" %in% names(dots)
  dots$assay <- .ps_fap_choose_spatial_assay(
    spatial_seuobj,
    if (assay_supplied) dots$assay else NULL
  )
  .ps_fap_check_extra_options(dots, .ps_sc_allowed, "ps_fit_spatial")
  out <- .ps_fap_fit_single_cell(
    seuobj = spatial_seuobj, gene_sets = gene_sets, species = species,
    supercell = FALSE, gene_id_type = gene_id_type,
    gene_id_type_declared = !missing(gene_id_type), dots = dots,
    caller = "ps_fit_spatial"
  )
  out$origin_api <- "ps_fit_spatial"
  out$fit_type <- "spatial"
  out$analysis_unit <- "spatial"
  out$aggregation$method <- "raw_spots_no_aggregation"
  out$provenance$origin_api <- "ps_fit_spatial"
  out$provenance$spatial_assay_selected <- dots$assay
  out$provenance$spatial_assay_selection <- if (assay_supplied) {
    "user_supplied"
  } else if (identical(dots$assay, "Spatial")) {
    "automatic_spatial"
  } else {
    "automatic_RNA_fallback"
  }
  out
}

################################################
############## Pseudobulk fitting ##############
################################################

#' Fit raw-count sample or sample-by-label pseudobulks
#'
#' @param seuobj Seurat object with one raw counts layer covering all cells
#'   in the selected assay. Join split counts with `SeuratObject::JoinLayers()`
#'   first. SCT corrected assays are rejected.
#' @param sample_column Required biological sample/patient column.
#' @param gene_sets An MSigDB preset, a local GMT path, or a named list.
#'   See [ps_fit_bulk()] for presets, species mapping, and Reactome handling.
#' @param species Either `"human"` or `"mouse"`.
#' @param label_column Optional within-sample label. Same labels are never
#'   combined across samples; sample/label identity is encoded without a
#'   separator collision, even when identifiers contain `::`.
#'   Cells with missing or blank sample or label IDs are excluded from fitting.
#' @param gene_id_type Output identifier column for presets, `"symbol"` (default) or `"ensembl"`.
#'   This declaration is optional for local GMT files and named lists.
#'   Matching retains case and Ensembl version suffixes.
#' @param ... Named advanced thresholds/settings. With the default HALS NMF,
#'   `num_cores` sets the NNLS and projection thread budget (default one).
#'   HALS always uses a single-thread budget.
#'   The default NMF-only exclusion matches `MT-`, `RPL`, and `RPS` symbol
#'   prefixes regardless of case. Custom patterns use their own case settings.
#'   The default pattern cannot identify these genes from Ensembl IDs.
#'   `tau = 0.08`, `min_core_genes = 5`, and `dedup_jaccard = 0.95` are
#'   fixed values. The fit compares `tau` and `dedup_jaccard` using
#'   `all.equal` and requires `min_core_genes` to be numeric and exactly 5.
#'   The fit records requested and used values.
#'   `out_assay` must name a new Seurat assay.
#' @return A `psobj`; `label_conditioned` is permanently recorded.
#'   Use [ps_known_coefficient_share()] with the fitted object to obtain
#'   Share as reported in the paper. The `psobj$share` matrix reports
#'   each component's share of total input.
#' @export
#' @examples
#' if (interactive() && requireNamespace("Seurat", quietly = TRUE)) {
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
#'   # Duplicate count columns to make two toy cells per sample.
#'   ids <- colnames(counts)
#'   cell_counts <- counts[, rep(seq_along(ids), each = 2L)]
#'   colnames(cell_counts) <- paste0("cell", seq_len(ncol(cell_counts)))
#'   cells <- Seurat::CreateSeuratObject(Matrix::Matrix(cell_counts, sparse = TRUE))
#'   cells$sample_id <- rep(ids, each = 2L)
#'   fit <- ps_fit_pseudobulk(cells, sample_column = "sample_id",
#'     gene_sets = sets,
#'     species = "mouse", k = 2L)
#'   dim(fit$analysis_activity)
#' }
ps_fit_pseudobulk <- function(seuobj, sample_column, gene_sets = "hallmark",
                              species = "human", label_column = NULL,
                              gene_id_type = c("symbol", "ensembl"), ...) {
  .ps_fap_fit_sample_groups(
    seuobj = seuobj, sample_column = sample_column, gene_sets = gene_sets,
    species = species, label_column = label_column, gene_id_type = gene_id_type,
    gene_id_type_declared = !missing(gene_id_type), ...
  )
}

.ps_fap_fit_sample_groups <- function(seuobj, sample_column,
                                    gene_sets = "hallmark",
                                    species = "human", label_column = NULL,
                                    gene_id_type = "symbol",
                                    gene_id_type_declared = !missing(gene_id_type), ...) {
  dots <- .ps_fap_check_extra_options(list(...), .ps_pb_allowed, "ps_fit_pseudobulk")
  pars <- .ps_fap_sc_options(seuobj, dots)
  rng <- .ps_sw_save_rng()
  on.exit(.ps_sw_restore_rng(rng), add = TRUE)
  pb_meta <- seuobj@meta.data
  .ps_cg_check_columns(pb_meta)
  if (!is.character(sample_column) || length(sample_column) != 1L ||
      is.na(sample_column) || !sample_column %in% colnames(pb_meta)) {
    stop("sample_column must name one Seurat metadata column.", call. = FALSE)
  }
  if (!is.null(label_column) &&
      (!is.character(label_column) || length(label_column) != 1L ||
       is.na(label_column) || !label_column %in% colnames(pb_meta))) {
    stop("label_column must be NULL or name one Seurat metadata column.",
         call. = FALSE)
  }
  species <- .ps_fap_validate_species(species)
  counts <- .ps_fap_get_seurat_counts(seuobj, pars$assay, pars$counts_layer)
  gs <- .ps_fap_resolve_gene_sets(gene_sets, species, gene_id_type, gene_id_type_declared)
  gs <- .ps_fap_note_gene_id_filter(gs, pars$exclude_nmf_regex)
  cells <- colnames(counts)
  meta <- seuobj@meta.data[cells, , drop = FALSE]
  pb <- .ps_fap_pseudobulk_membership(meta, cells, sample_column, label_column)
  if (!any(pb$valid)) stop("No cells have complete pseudobulk identifiers.", call. = FALSE)
  valid_membership <- pb$membership[pb$valid]
  built <- .ps_sm_metacell_expression(
    counts = counts[, pb$valid, drop = FALSE], membership = valid_membership,
    verbose = pars$verbose, unit_name = "pseudobulks"
  )
  unit_counts <- built$counts
  unit_cells <- split(names(valid_membership), as.character(valid_membership))
  unit_cells <- unit_cells[colnames(unit_counts)]
  unit_sample_cardinality <- vapply(
    unit_cells, function(z) length(unique(pb$sample[z])), integer(1)
  )
  crossing <- sum(unit_sample_cardinality != 1L)
  if (crossing != 0L) {
    stop("Each pseudobulk profile must contain cells from only one sample_column value.",
         call. = FALSE)
  }
  unit_sample <- vapply(unit_cells, function(z) unique(pb$sample[z]), character(1))
  unit_label <- if (is.null(label_column)) {
    rep(NA_character_, length(unit_cells))
  } else vapply(unit_cells, function(z) unique(pb$label[z]), character(1))
  unit_meta <- data.frame(
    unit_id = colnames(unit_counts), sample_id = unit_sample,
    patient_id = unit_sample, label = unit_label,
    sample_ids_per_unit = unname(unit_sample_cardinality),
    n_cells = as.numeric(built$metacell_sizes[colnames(unit_counts)]),
    stringsAsFactors = FALSE, row.names = colnames(unit_counts)
  )
  fit <- do.call(.ps_fd_fit_dictionary, c(list(
    counts = unit_counts,
    sample_id = stats::setNames(unit_meta$sample_id, rownames(unit_meta)),
    patient_id = stats::setNames(unit_meta$patient_id, rownames(unit_meta)),
    known_gene_sets = gs$value,
    msigdb = identical(gs$source_type, "msigdb"),
    reactome = identical(gs$source_type, "msigdb") && identical(gs$source, "reactome"),
    metacell_membership = valid_membership,
    metacell_metadata = unit_meta[, c("sample_id", "patient_id"), drop = FALSE]
  ), pars[names(.ps_core_defaults)]))
  projection_sample <- .ps_fap_projection_samples(pb$sample, cells, "not_in_fit__")
  cell_projection <- .ps_fd_project_dictionary(
    counts, fit, sample_id = projection_sample, patient_id = projection_sample,
    unit_id = cells, chunk_size = pars$projection_chunk_size,
    num_cores = pars$num_cores,
    minimum_gene_coverage = pars$minimum_gene_coverage, unit_type = "cell"
  )
  cell_projection$provenance <- c(cell_projection$provenance, .ps_fap_gene_set_source(gs))
  seu_copy <- .ps_fap_add_projection_assay(seuobj, cell_projection, pars$out_assay)
  expected <- Matrix::rowSums(counts[, pb$valid, drop = FALSE])
  observed <- Matrix::rowSums(unit_counts)
  # Aggregating cells within sample groups can change the summation order.
  sum_identity <- all(is.finite(expected) & is.finite(observed) &
                        abs(expected - observed) <= .ps_raw_count_tolerance)
  if (!sum_identity) {
    stop("Summed counts across pseudobulk profiles differ from the counts across the cells used.",
         call. = FALSE)
  }
  aggregation <- list(
    method = if (is.null(label_column)) "sample_raw_count_sum" else
      "sample_by_label_raw_count_sum",
    cells_in = length(cells), cells_used = sum(pb$valid),
    cells_excluded = sum(!pb$valid), units_out = ncol(unit_counts),
    samples = length(unique(unit_meta$sample_id)),
    labels = if (is.null(label_column)) 0L else length(unique(unit_meta$label)),
    crossing = crossing, sample_column = sample_column,
    label_column = label_column, label_conditioned = !is.null(label_column),
    raw_count_sum_identity = sum_identity,
    unit_table = unit_meta
  )
  if (pars$verbose) {
    message(sprintf(
      "[ps_fit_pseudobulk] %d cells -> %d units; samples=%d; labels=%d; excluded=%d; crossing=%d",
      length(cells), ncol(unit_counts), aggregation$samples, aggregation$labels,
      aggregation$cells_excluded, crossing
    ))
  }
  out <- .ps_fap_make_psobj(
    origin_api = "ps_fit_pseudobulk", fit_type = "pseudobulk", fit = fit,
    gene_sets_info = gs, analysis_activity = fit$raw_activity_matrix,
    analysis_share = fit$closed_allocation_proportion_matrix,
    analysis_expression = fit$training_expression,
    analysis_metadata = unit_meta,
    display_activity = cell_projection$raw_activity_matrix,
    display_share = cell_projection$closed_allocation_proportion_matrix,
    metadata = meta, aggregation = aggregation, projection = cell_projection,
    seurat = seu_copy, membership = pb$membership,
    training_scale = "raw_count_pseudobulk_sum_then_log2_CPM_plus_1",
    label_conditioned = !is.null(label_column),
    extra_provenance = list(
      projection_refit = FALSE,
      sample_crossing = 0L, labels_cross_samples_merged = FALSE
    )
  )
  out$provenance <- c(
    out$provenance, .ps_fap_read_assay_map(seu_copy, pars$out_assay)
  )
  out
}


.ps_fap_pseudobulk_membership <- function(meta, cells, sample_column, label_column) {
  sample <- .ps_iu_as_id(meta[[sample_column]])
  valid <- !is.na(sample) & nzchar(.ps_iu_trim_id(sample))
  label <- NULL
  if (!is.null(label_column)) {
    label <- .ps_iu_as_id(meta[[label_column]])
    valid <- valid & !is.na(label) & nzchar(.ps_iu_trim_id(label))
    .ps_iu_check_spelling(label[valid], "label_column")
  }
  .ps_iu_check_spelling(sample[valid], "sample_column")
  # Length-prefixed tuple encoding is injective even when either value contains
  # delimiters such as "::". Unit IDs follow first-observed ordering.
  key <- if (is.null(label_column)) sample else
    paste0(nchar(sample, type = "bytes"), ":", sample,
           nchar(label, type = "bytes"), ":", label)
  key[!valid] <- NA_character_
  levels_key <- unique(key[valid])
  safe <- stats::setNames(paste0("PB", sprintf("%05d", seq_along(levels_key))), levels_key)
  membership <- unname(safe[key])
  names(membership) <- cells
  list(
    membership = membership, valid = valid,
    sample = stats::setNames(sample, cells),
    label = if (is.null(label)) NULL else stats::setNames(label, cells),
    key_map = data.frame(
      key = levels_key, unit_id = unname(safe),
      sample_id = sample[match(levels_key, key)],
      label = if (is.null(label)) rep(NA_character_, length(levels_key))
        else label[match(levels_key, key)],
      stringsAsFactors = FALSE
    )
  )
}

################################################################
############## Single-cell and spatial projection ##############
################################################################

#' Project a fitted single-cell dictionary to a new Seurat object
#'
#' @param fit A `psobj` returned by [ps_fit_sc()].
#' @param new_seuobj A new Seurat object with one raw counts layer covering all
#'   cells in the selected assay. Join split counts with `SeuratObject::JoinLayers()`
#'   first. SCT corrected assays are rejected.
#' @param ... Named projection controls. `out_assay` must be a new Seurat assay
#'   name. `verbose = TRUE` reports the number of projected units and
#'   when projection finishes.
#' @return A projected `psobj`; no fitting or SuperCell construction is run.
#'   In the Seurat copy, the `counts` layer of the `PS` assay stores raw
#'   Activity. The `data` layer shows each component as a percentage of the
#'   unit's total Activity. The `psobj$share` matrix reports each component's
#'   share of total input.
#'   `projection$known_projection_coverage` records active-fit and projected
#'   gene counts, coverage fraction and estimability for each Known component.
#'   Reactome sets that were merged or removed appear as `inactive_in_fit`.
#'   For a merged group, use the row with the combined name.
#' @export
#' @examples
#' if (interactive() && requireNamespace("Seurat", quietly = TRUE)) {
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
#'   # Use count columns as toy cells to illustrate projection.
#'   counts <- Matrix::Matrix(counts, sparse = TRUE)
#'   training <- Seurat::CreateSeuratObject(counts[, 1:6])
#'   fit <- ps_fit_sc(training, gene_sets = sets, species = "mouse",
#'     supercell = FALSE, k = 2L)
#'   new_cells <- Seurat::CreateSeuratObject(counts[, 7:8])
#'   projected <- ps_project_sc(fit, new_cells)
#'   ps_known_coefficient_share(projected)
#' }
ps_project_sc <- function(fit, new_seuobj, ...) {
  .ps_fap_project_seurat(fit, new_seuobj, list(...), spatial = FALSE)
}

#' Project a fitted dictionary to the original spatial spots
#'
#' @param fit A `psobj` returned by [ps_fit_sc()] or [ps_fit_spatial()].
#' @param spatial_seuobj A spatial Seurat object with raw spot counts.
#'   Join split counts with `SeuratObject::JoinLayers()` first.
#' @param ... Named projection controls. `out_assay` must be a new assay name.
#'   If `assay` is omitted, `Spatial`, then
#'   `RNA`, is selected. Use an assay containing raw counts. The selected
#'   layer must still contain integer-like raw counts.
#' @return A projected `psobj` preserving spot order and image slots exactly.
#'   Projection coverage and estimability for each Known component are stored in
#'   `projection$known_projection_coverage`.
#'   Reactome sets that were merged or removed appear as `inactive_in_fit`.
#'   For a merged group, use the row with the combined name.
#' @export
#' @examples
#' if (interactive() && requireNamespace("Seurat", quietly = TRUE)) {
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
#'   # Use count columns as toy cells to illustrate projection.
#'   counts <- Matrix::Matrix(counts, sparse = TRUE)
#'   training <- Seurat::CreateSeuratObject(counts[, 1:6])
#'   fit <- ps_fit_sc(training, gene_sets = sets, species = "mouse",
#'     supercell = FALSE, k = 2L)
#'   spots <- Seurat::CreateSeuratObject(counts[, 7:8], assay = "Spatial")
#'   coordinates <- data.frame(x = c(0, 1), y = c(0, 1),
#'     row.names = colnames(spots))
#'   spots[["section"]] <- SeuratObject::CreateFOV(coordinates,
#'     type = "centroids", assay = "Spatial", key = "section_")
#'   projection <- ps_project_spatial(fit, spots)
#'   rownames(projection$activity)
#' }
ps_project_spatial <- function(fit, spatial_seuobj, ...) {
  if (!inherits(spatial_seuobj, "Seurat")) {
    stop("spatial_seuobj must be a Seurat object.", call. = FALSE)
  }
  dots <- list(...)
  assay_supplied <- "assay" %in% names(dots)
  dots$assay <- .ps_fap_choose_spatial_assay(
    spatial_seuobj,
    if (assay_supplied) dots$assay else NULL
  )
  out <- .ps_fap_project_seurat(fit, spatial_seuobj, dots, spatial = TRUE)
  out$provenance$spatial_assay_selected <- dots$assay
  out$provenance$spatial_assay_selection <- if (assay_supplied) {
    "user_supplied"
  } else if (identical(dots$assay, "Spatial")) {
    "automatic_spatial"
  } else {
    "automatic_RNA_fallback"
  }
  out
}


#################################################################
############## Assay mapping and projection output ##############
#################################################################

.ps_fap_map_assay_features <- function(components) {
  components <- as.character(components)
  if (!length(components) || anyNA(components) || any(!nzchar(components)) ||
      anyDuplicated(components)) {
    stop(
      "Projection component names must be unique, non-missing and non-empty.",
      call. = FALSE
    )
  }
  sanitized_base <- chartr("_|", "--", components)
  collision_group <- duplicated(sanitized_base) |
    duplicated(sanitized_base, fromLast = TRUE)
  assay_feature <- make.unique(sanitized_base, sep = "--psdup")
  if (anyNA(assay_feature) || any(!nzchar(assay_feature)) ||
      anyDuplicated(assay_feature)) {
    stop("Could not construct unique Seurat-safe PS assay features.", call. = FALSE)
  }
  map <- data.frame(
    component_order = seq_along(components),
    original_component = components,
    sanitized_base = sanitized_base,
    assay_feature = assay_feature,
    collision_resolved = collision_group | assay_feature != sanitized_base,
    assay_name_changed = components != assay_feature,
    stringsAsFactors = FALSE
  )
  map
}

.ps_fap_read_assay_map <- function(seu, out_assay) {
  assay_obj <- seu[[out_assay]]
  if (is.null(assay_obj@misc$ps_feature_map)) {
    stop("The PS assay is missing a valid map from features to components.", call. = FALSE)
  }
  list(
    ps_assay_feature_map_location = paste0(
      "seurat[['", out_assay, "']]@misc$ps_feature_map"
    ),
    ps_assay_feature_sanitization = assay_obj@misc$ps_layer_semantics$feature_identity$sanitization,
    ps_assay_feature_map_bijective = TRUE
  )
}

.ps_fap_check_output_assay <- function(seu, out_assay) {
  if (!is.character(out_assay) || length(out_assay) != 1L ||
      is.na(out_assay) || !nzchar(trimws(out_assay)) ||
      !identical(out_assay, trimws(out_assay))) {
    stop("out_assay must be one non-empty assay name.", call. = FALSE)
  }
  if (!inherits(seu, "Seurat")) {
    stop("seuobj must be a Seurat object.", call. = FALSE)
  }
  if (out_assay %in% names(seu@assays)) {
    stop(sprintf("out_assay '%s' already exists; choose a new assay name.",
                 out_assay), call. = FALSE)
  }
  invisible(out_assay)
}

.ps_fap_add_projection_assay <- function(seu, projection, out_assay = "PS") {
  raw <- as.matrix(projection$raw_activity_matrix)
  feature_map <- .ps_fap_map_assay_features(colnames(raw))
  rs <- rowSums(raw)
  rs[!is.finite(rs) | rs <= 0] <- 1
  prop <- sweep(raw, 1, rs, "/") * 100
  raw_assay <- Matrix::Matrix(raw, sparse = TRUE)
  prop_assay <- Matrix::Matrix(prop, sparse = TRUE)
  colnames(raw_assay) <- feature_map$assay_feature
  colnames(prop_assay) <- feature_map$assay_feature
  assay_obj <- Seurat::CreateAssayObject(counts = Matrix::t(raw_assay))
  if (!identical(rownames(assay_obj), feature_map$assay_feature)) {
    stop(
      "Seurat changed precomputed PS assay feature names; attachment stopped.",
      call. = FALSE
    )
  }
  assay_obj <- SeuratObject::SetAssayData(
    assay_obj, layer = "data",
    new.data = Matrix::t(prop_assay)
  )
  assay_obj@misc$ps_projection_provenance <- projection$provenance
  assay_obj@misc$ps_closed_allocation_definition <- projection$closed_allocation_definition
  assay_obj@misc$ps_feature_map <- feature_map
  assay_obj@misc$ps_layer_semantics <- list(
    counts = list(
      quantity = "raw_activity",
      description = "Raw PathwaySpectra Activity coefficients.",
      is_closed_share = FALSE
    ),
    data = list(
      quantity = "activity_relative_display_percent",
      description = paste0(
        "Display-only 100 * Activity / rowSums(Activity), separate from ",
        "the closed allocation share."
      ),
      is_closed_share = FALSE
    ),
    closed_share = list(
      assay_layer = NA_character_,
      location = "psobj$share",
      description = "Closed allocation share, including retained non-Known roles."
    ),
    feature_identity = list(
      assay_identifier = "PS assay rownames and ps_feature_map$assay_feature",
      original_identifier = paste0(
        "psobj$activity column names and ",
        "ps_feature_map$original_component"
      ),
      mapping_location = paste0(
        "seurat[['", out_assay, "']]@misc$ps_feature_map"
      ),
      mapping_is_bijective = TRUE,
      sanitization = "underscore_and_pipe_to_hyphen_then_make.unique_sep_--psdup"
    )
  )
  seu[[out_assay]] <- assay_obj
  seu
}


.ps_fap_choose_spatial_assay <- function(spatial_seuobj, supplied = NULL) {
  available_assays <- names(spatial_seuobj@assays)
  if (!is.null(supplied)) {
    if (!is.character(supplied) || length(supplied) != 1L ||
        is.na(supplied) || !supplied %in% available_assays) {
      stop(
        "assay must name one assay in spatial_seuobj. Available assays: ",
        paste(available_assays, collapse = ", "), ".",
        call. = FALSE
      )
    }
    if (identical(supplied, "SCT") ||
        inherits(spatial_seuobj[[supplied]], "SCTAssay")) {
      stop(
        "assay='", supplied, "' is an SCT corrected/normalized assay, not ",
        "raw spatial counts. Supply an integer-like raw Spatial, RNA, or ",
        "explicit custom raw-count assay.", call. = FALSE
      )
    }
    return(supplied)
  }
  if ("Spatial" %in% available_assays) return("Spatial")
  if ("RNA" %in% available_assays) return("RNA")
  stop(
    "No raw Spatial or RNA assay could be selected automatically. Available ",
    "assays: ", paste(available_assays, collapse = ", "), ". SCT is never ",
    "treated as raw counts. If a differently named raw-count assay exists, ",
    "supply assay='<name>' explicitly.",
    call. = FALSE
  )
}


.ps_fap_projection_samples <- function(sample, cells, prefix = "") {
  ids <- .ps_iu_trim_id(sample)
  missing <- is.na(ids) | !nzchar(ids)
  if (!any(missing)) return(sample)

  # Reserve real IDs and all proposed labels before assigning suffixes.
  proposed <- paste0(prefix, cells[missing])
  keys <- .ps_iu_trim_id(proposed)
  reserved <- unique(ids[!missing])
  free <- utils::tail(make.unique(c(reserved, keys)), length(keys))
  sample[missing] <- ifelse(free == keys, proposed, free)
  sample
}

.ps_fap_project_seurat <- function(fit, new_seuobj, dots, spatial = FALSE) {
  allowed_fit_origins <- if (spatial) {
    c("ps_fit_sc", "ps_fit_spatial")
  } else {
    "ps_fit_sc"
  }
  if (!inherits(fit, "psobj") || !fit$origin_api %in% allowed_fit_origins ||
      !inherits(fit$fit, "ps_tau_sc_fit")) {
    stop(
      if (spatial) {
        "fit must be a psobj returned by ps_fit_sc() or ps_fit_spatial()."
      } else {
        "fit must be a psobj returned by ps_fit_sc()."
      },
      call. = FALSE
    )
  }
  allowed <- c("assay", "counts_layer", "sample_column", "patient_column",
               "chunk_size", "num_cores", "minimum_gene_coverage",
               "out_assay", "verbose")
  dots <- .ps_fap_check_extra_options(dots, allowed,
                          if (spatial) "ps_project_spatial" else "ps_project_sc")
  pars <- .ps_d_with_defaults(.ps_projection_defaults, dots)
  .ps_fap_check_project_options(pars)
  .ps_fap_check_output_assay(new_seuobj, pars$out_assay)
  .ps_cg_check_columns(new_seuobj@meta.data)
  counts <- .ps_fap_get_seurat_counts(new_seuobj, pars$assay, pars$counts_layer)
  cells <- colnames(counts)
  meta <- new_seuobj@meta.data[cells, , drop = FALSE]
  if (is.null(pars$sample_column)) {
    sample <- if ("orig.ident" %in% colnames(meta)) .ps_iu_as_id(meta$orig.ident)
      else cells
    sample <- .ps_fap_projection_samples(sample, cells)
    .ps_iu_check_spelling(sample, "orig.ident")
  } else sample <- .ps_fap_check_metadata_column(meta, pars$sample_column, "sample_column")
  patient <- if (is.null(pars$patient_column)) sample else
    .ps_fap_check_metadata_column(meta, pars$patient_column, "patient_column")
  names(sample) <- names(patient) <- cells
  if (isTRUE(pars$verbose)) {
    message(sprintf("[%s] Projecting %d %s using the fitted dictionary",
                    if (spatial) "ps_project_spatial" else "ps_project_sc",
                    length(cells), if (spatial) "spots" else "cells"))
  }
  projection <- .ps_fd_project_dictionary(
    counts, fit$fit, sample_id = sample, patient_id = patient, unit_id = cells,
    chunk_size = pars$chunk_size, num_cores = pars$num_cores,
    minimum_gene_coverage = pars$minimum_gene_coverage,
    unit_type = if (spatial) "generic" else "cell"
  )
  if (isTRUE(pars$verbose)) {
    message(sprintf("[%s] Projection complete",
                    if (spatial) "ps_project_spatial" else "ps_project_sc"))
  }
  projection$provenance <- c(projection$provenance, .ps_fap_gene_set_source(fit$gene_sets_source))
  seu_copy <- .ps_fap_add_projection_assay(new_seuobj, projection, pars$out_assay)
  out <- .ps_fap_make_psobj(
    origin_api = if (spatial) "ps_project_spatial" else "ps_project_sc",
    fit_type = if (spatial) "spatial_projection" else "single_cell_projection",
    fit = fit$fit, gene_sets_info = fit$gene_sets_source,
    analysis_activity = projection$raw_activity_matrix,
    analysis_share = projection$closed_allocation_proportion_matrix,
    analysis_expression = projection$normalized_solver_expression,
    analysis_metadata = projection$unit_metadata,
    metadata = meta, aggregation = list(
      method = if (spatial) "raw_spots_no_aggregation" else "raw_cells_no_aggregation",
      units_in = length(cells), units_out = length(cells), refit = FALSE
    ), projection = projection, seurat = seu_copy,
    membership = stats::setNames(cells, cells),
    training_scale = "raw_count_projection",
    extra_provenance = list(projection_refit = FALSE)
  )
  out$provenance <- c(
    out$provenance, .ps_fap_read_assay_map(seu_copy, pars$out_assay)
  )
  out
}

# Sum raw counts for the cells retained in each metacell.
.ps_sm_metacell_expression <- function(counts,
                                        membership,
                                        metacell_keep = NULL,
                                        verbose = TRUE,
                                        unit_name = "metacells") {
  membership <- membership[colnames(counts)]
  if (!is.null(metacell_keep)) {
    keep_cells <- as.character(membership) %in% as.character(metacell_keep)
    if (verbose) {
      message(sprintf("Retaining %d metacells with %d of %d cells.",
                      length(unique(membership[keep_cells])),
                      sum(keep_cells), length(keep_cells)))
    }
    counts <- counts[, keep_cells, drop = FALSE]
    membership <- membership[keep_cells]
  }
  if (!length(membership)) {
    stop("No cells remain after the requested metacell filter.", call. = FALSE)
  }

  f <- factor(as.character(membership))
  metacell_ids <- levels(f)

  # The sparse cell-to-metacell map avoids a dense membership matrix.
  M <- Matrix::sparseMatrix(
    i = seq_along(f),
    j = as.integer(f),
    x = 1,
    dims = c(length(f), length(metacell_ids)),
    dimnames = list(names(membership), metacell_ids)
  )

  metacell_sum <- counts %*% M

  mc_size <- Matrix::colSums(M)

  if (verbose) {
    message(sprintf("Summed raw counts for %d genes across %d %s.",
                    nrow(metacell_sum), ncol(metacell_sum), unit_name))
  }

  list(
    counts = metacell_sum,
    metacell_sizes = stats::setNames(as.numeric(mc_size), metacell_ids),
    metacell_ids = metacell_ids
  )
}
