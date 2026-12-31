#######################################################
############## Gene expression contrasts ##############
#######################################################

#' Calculate and save an explicit gene contrast before plotting
#'
#' @param psobj A fitted `psobj`. Inferential contrasts require independent
#'   bulk samples or sample-level pseudobulks; cells, SuperCells and spatial spots
#'   are supported only with `method = "none"` for descriptive effects.
#' @param metadata Metadata with unit row names, or cell metadata mapping uniquely
#'   to the recorded analysis units. `NULL` uses recorded analysis metadata.
#' @param ... No additional arguments are used.
#' @param group.by Metadata grouping column.
#' @param group.1,group.2 Explicit single levels; difference is `group.1 - group.2`.
#' @param method One of `"limma"`, `"edger"`, `"wilcoxon"`, `"welch_t"`, or
#'   `"none"`. limma uses `eBayes(trend=TRUE, robust=TRUE)` on recorded log
#'   expression. edgeR uses raw-count TMM normalization, `filterByExpr`, robust
#'   dispersion estimation and a robust quasi-likelihood test. Some versions
#'   of limma and edgeR require statmod for these robust tests. If needed,
#'   run `install.packages("statmod")`.
#'   Welch becomes a paired t-test when `paired_by` is supplied.
#'   Wilcoxon uses the rank-sum test for independent units and the signed-rank
#'   test when `paired_by` is supplied.
#'   `"none"` saves descriptive effects without p-values.
#' @param pathway Optional fitted pathway used to select the requested genes and
#'   default confidence-interval features. It does not restrict model fitting.
#' @param genes Optional requested retained expression genes. Without a pathway,
#'   defaults to all retained genes; with a pathway, defaults to its retained members.
#' @param paired_by Optional pairing column. Inference requires at least three
#'   complete pairs. The fitted and supplied metadata are checked for repeated
#'   values in `sample_id` and in columns identifying patients, donors, mice,
#'   animals, subjects, participants, individuals, or biological units. For
#'   example, `donor`, `DonorID`, and `mouse_id` are recognized. Use `paired_by`
#'   for repeated units, including identifiers with other column names.
#'   For unpaired tests, these IDs must be complete and unique.
#'   Paired tests omit units with missing pair IDs or no matching observation
#'   in the other group. See `incomplete_pairs` for excluded units. In the
#'   retained pairs, each recorded or supplied identity column must be
#'   complete and no ID may occur in more than one pair.
#'   `method="none"` reports defined descriptive effects for
#'   one or two complete pairs and rejects zero complete pairs. Repeated
#'   pair-by-group observations require aggregation of raw
#'   biological counts into independent sample units before fitting.
#'   `descriptive_status` records whether mean and delta summaries are defined;
#'   `status` records whether the effect and, when requested, the test could be evaluated.
#' @param counts Raw integer count matrix for `method="edger"`, with uniquely
#'   named genes and exactly the recorded analysis units (order may differ).
#'   Include the complete measured count background, not only pathway genes.
#'   `NULL` uses retained raw training counts if available. No counts are inferred
#'   from log expression or from integer-looking normalized expression.
#' @param adjustment_scope `"all"` (default) adjusts over all estimable retained
#'   expression genes. `"selected"` adjusts over the fixed requested gene set
#'   and limits plots to that set. Select the full testing family before plotting.
#' @param interval_features Genes whose descriptive standardized-effect 95 percent
#'   intervals should be calculated now. `NULL` uses the requested genes, so supplying
#'   `pathway` avoids calculating thousands of unused intervals. An empty character
#'   vector skips intervals. Other genes have `ci_status="not_requested"`; plotting
#'   displays the intervals stored in the result.
#' @param wilcoxon_exact Wilcoxon only: `NULL` (default) uses exact inference for
#'   small samples without ties (and without zero paired differences), otherwise
#'   a normal approximation. `FALSE` explicitly requests the approximation.
#'   `TRUE` requires an exact
#'   test and rejects ties or zero paired differences. For each gene,
#'   `test_detail` identifies the Wilcoxon method used and `exact_effective`
#'   records whether it was exact.
#' @return A self-contained `ps_markers` list with a full retained-gene `table`,
#'   fitted expression values, the sample table, pathway members, and the data
#'   needed to redraw the plot. The `provenance` field records test settings
#'   and software versions. Save with `saveRDS()` and redraw with
#'   [ps_gene_plot()] without rerunning inference. edgeR `logFC` is a count-model
#'   coefficient; `delta`, Hedges' g and Cohen's d describe the recorded log
#'   expression. Their scales and meanings are distinct. For tested contrasts,
#'   `testing_family` identifies the BH adjustment scope and `n_family` counts
#'   its finite p values. `n_family_genes` remains
#'   the requested adjustment-family size; `n_tested_features` and
#'   `n_estimable_tests` count finite eligible tests entering BH. The table and
#'   `settings` separately record filtered and non-finite-P family genes.
#' @examples
#' x <- outer(1:48, 1:6, function(i, j) 10 + (i * (j + 1L)) %% 19)
#' dimnames(x) <- list(paste0("g", 1:48), paste0("s", 1:6))
#' sets <- list(A = paste0("g", 1:8), B = paste0("g", 9:16), C = paste0("g", 17:24))
#' fit <- ps_fit_bulk(x, gene_sets = sets, k = 2L)
#' meta <- data.frame(group = rep(c("control", "treated"), each = 3),
#'                    row.names = colnames(x))
#' markers <- ps_find_markers(fit, meta, group.by = "group", group.1 = "treated",
#'                            group.2 = "control", method = "none", pathway = "A")
#' head(markers$table)
#' @export
ps_find_markers <- function(psobj, metadata,
                            method = c("limma", "edger", "wilcoxon", "welch_t", "none"),
                            pathway = NULL, genes = NULL, paired_by = NULL,
                            counts = NULL, adjustment_scope = c("all", "selected"),
                            interval_features = NULL, wilcoxon_exact = NULL, ...,
                            group.by = NULL, group.1 = NULL, group.2 = NULL) {
  .ps_fap_check_extra_options(list(...), character(), "ps_find_markers")
  .ps_cg_validate_contrast(group.by, group.1, group.2)
  group <- group.by
  comparison <- group.1
  reference <- group.2
  if (!inherits(psobj, "psobj")) stop("psobj must be a PathwaySpectra object.", call. = FALSE)
  method <- match.arg(method)
  adjustment_scope <- match.arg(adjustment_scope)
  if (!is.null(wilcoxon_exact) && (!is.logical(wilcoxon_exact) ||
                                  length(wilcoxon_exact) != 1L || is.na(wilcoxon_exact))) {
    stop("wilcoxon_exact must be NULL, TRUE or FALSE.", call. = FALSE)
  }
  if (method != "wilcoxon" && !is.null(wilcoxon_exact))
    stop("wilcoxon_exact is only used by method='wilcoxon'.", call. = FALSE)
  expression <- .ps_fap_validate_expression(psobj$analysis_expression, "recorded analysis expression")
  scale <- psobj$training_scale
  if (!is.character(scale) || length(scale) != 1L || is.na(scale) || !nzchar(scale)) {
    stop("A recorded training_scale is required; expression scale will not be guessed.", call. = FALSE)
  }
  if (method != "none" && !psobj$fit_type %in% c("bulk", "pseudobulk")) {
    stop("Gene inference requires independent bulk samples or sample-level pseudobulks. ",
         "Use ps_fit_pseudobulk() for donor-level inference; cells/SuperCells/spots ",
         "can use method='none' for descriptive effects.", call. = FALSE)
  }
  if (!is.null(counts) && method != "edger")
    stop("counts is only used by method='edger'.", call. = FALSE)
  if (!is.null(paired_by) && (!is.character(paired_by) || length(paired_by) != 1L ||
                             is.na(paired_by) || !nzchar(paired_by))) {
    stop("paired_by must name one metadata column.", call. = FALSE)
  }
  registry <- .ps_fm_marker_gene_sets(psobj)
  requested <- .ps_fm_select_marker_genes(registry, expression, pathway, genes)
  ci_features <- if (is.null(interval_features)) requested else interval_features
  if (!is.character(ci_features) || anyNA(ci_features) || anyDuplicated(ci_features) ||
      !all(ci_features %in% rownames(expression)))
    stop("interval_features must name retained expression genes.", call. = FALSE)
  columns <- unique(c(group, paired_by))
  map_ids <- identical(psobj$fit_type, "pseudobulk") && !is.null(names(psobj$membership))
  if (method != "none" && !map_ids) columns <- union(columns, .ps_iu_identity_columns(metadata))
  meta <- .ps_ph_metadata_for_units(psobj, metadata, colnames(expression),
                                   columns, "ps_find_markers", analysis = TRUE)
  groups <- .ps_iu_as_id(meta[[group]])
  if (!all(c(reference, comparison) %in% groups))
    stop("One or both contrast groups are missing. Use values from the selected metadata column.", call. = FALSE)
  selected_units <- !is.na(groups) & groups %in% c(reference, comparison)
  units <- colnames(expression)[selected_units]
  meta <- meta[units, , drop = FALSE]
  pair <- NULL
  if (!is.null(paired_by)) {
    matched <- .ps_iu_complete_pairs(meta, group, reference, comparison, paired_by)
    units <- matched$units
    if (method != "none" && length(units) < 6L) {
      stop("Paired gene comparisons require at least three complete pairs.",
           call. = FALSE)
    }
    if (!length(units)) {
      stop("No complete pairs are available for descriptive paired contrasts.", call. = FALSE)
    }
    meta <- meta[units, , drop = FALSE]
    pair <- .ps_iu_as_id(meta[[paired_by]])
  }
  if (method != "none") {
    recorded <- psobj$analysis_metadata
    if (length(.ps_iu_identity_columns(recorded))) {
      if (!.ps_iu_covers_units(recorded, units)) {
        stop("Recorded identities do not cover every tested unit (unverified_analysis_identity). ",
             "Supply a complete fit or use method='none' for descriptive effects.", call. = FALSE)
      }
      recorded <- recorded[units, , drop = FALSE]
      if (psobj$fit_type == "bulk" && "patient_id" %in% names(recorded) &&
          identical(.ps_iu_as_id(recorded[["patient_id"]]), units)) {
        recorded$patient_id <- NULL
      }
      .ps_fm_check_ids(psobj, recorded, "recorded", pair)
    }
    if (map_ids) {
      supplied <- .ps_ph_unit_ids(psobj, meta, metadata, pair)
      if (!is.null(supplied$issue)) .ps_fm_stop_ids(supplied, "supplied")
      meta <- supplied$data
    }
    .ps_fm_check_ids(psobj, meta, "supplied", pair)
    if (map_ids) {
      saved_ids <- .ps_ph_recorded_ids(psobj, meta, metadata, pair)
      if (!is.null(saved_ids$issue)) .ps_fm_stop_ids(saved_ids, "recorded")
      .ps_fm_check_ids(psobj, saved_ids$data, "recorded", pair, recorded_cells = TRUE)
    }
  }
  raw <- NULL
  if (method == "edger") {
    .ps_si_require_package("edgeR", "BiocManager::install('edgeR')")
    raw <- if (is.null(counts)) psobj$fit$training_counts else counts
    if (is.null(raw))
      stop("No raw counts were saved. Supply the original counts to method='edger'.", call. = FALSE)
    raw <- .ps_fap_validate_expression(raw, "raw counts", integer_like = TRUE)
    if (!setequal(colnames(raw), colnames(expression)))
      stop("Raw-count units must exactly match recorded analysis units; names may be reordered.", call. = FALSE)
    if (!all(rownames(expression) %in% rownames(raw)))
      stop("Raw counts must cover all retained expression genes and the measured count background.", call. = FALSE)
    if (is.null(counts) && !identical(psobj$fit$parameters$input_scale, "raw_counts")) {
      stop("Supply the original raw counts. The saved fit does not identify its training counts as raw.", call. = FALSE)
    }
  }
  base <- .ps_pcon_gene_contrast_table(t(as.matrix(expression[, units, drop = FALSE])),
                                 meta, group, reference, comparison,
                                 paired_by = paired_by,
                                 test = if (method == "welch_t") method else "none",
                                 interval_features = ci_features)
  tab <- base$table
  if (!is.null(pair) && nrow(matched$excluded)) base$incomplete_pairs <- matched$excluded
  if (method != "none" && is.null(paired_by) &&
      any(table(factor(as.character(meta[[group]]), levels = c(reference, comparison))) < 2L)) {
    stop("Unpaired gene inference requires at least two independent units per group.", call. = FALSE)
  }
  provenance <- list(input_expression_sha256 = digest::digest(expression, algo = "sha256"),
                     R_version = R.version.string,
                     ps_expression_genes = rownames(expression),
                     counts_source = "not_used", packages = list(),
                     test_config = list(), ci_features = ci_features,
                     ci_definition = "descriptive_population_standardized_effect_on_plot_scale")
  tab$test_detail <- NA_character_
  tab$exact_effective <- NA
  if (method %in% c("limma", "edger")) {
    design <- .ps_fm_marker_design(meta[[group]], reference, comparison, pair)
  }
  if (method == "limma") {
    .ps_si_require_package("limma", "BiocManager::install('limma')")
    fit <- limma::lmFit(as.matrix(expression[, units, drop = FALSE]), design)
    fit <- .ps_fm_statmod_hint(limma::eBayes(fit, trend = TRUE, robust = TRUE))
    # The design changes columns only. topTable can lose a singleton row name.
    coef_id <- ncol(design)
    tab$statistic <- fit$t[, coef_id]
    tab$p_value <- fit$p.value[, coef_id]
    tab$logFC <- fit$coefficients[, coef_id]
    provenance$packages$limma <- as.character(utils::packageVersion("limma"))
    provenance$test_config <- list(trend = TRUE, robust = TRUE, design = design)
  } else if (method == "edger") {
    raw <- as.matrix(raw[, units, drop = FALSE])
    if (any(colSums(raw) <= 0)) stop("Raw counts contain an empty analysis unit.", call. = FALSE)
    dge <- edgeR::DGEList(counts = raw)
    keep <- edgeR::filterByExpr(dge, design = design)
    if (!any(keep))
      stop("No count genes pass edgeR filterByExpr; no QL contrast can be fitted.", call. = FALSE)
    dge <- .ps_tmm(dge[keep, , keep.lib.sizes = FALSE])
    dge <- .ps_fm_statmod_hint(edgeR::estimateDisp(dge, design, robust = TRUE))
    fit <- .ps_fm_statmod_hint(edgeR::glmQLFit(dge, design, robust = TRUE))
    ql <- edgeR::glmQLFTest(fit, coef = ncol(design))$table
    idx <- match(tab$gene, rownames(ql))
    tab$statistic <- ql$F[idx]
    tab$p_value <- ql$PValue[idx]
    tab$logFC <- ql$logFC[idx]
    tab$status <- ifelse(is.na(idx), "filtered_low_expression", "estimable")
    provenance$counts_source <- if (is.null(counts)) "stored_raw_training_counts" else "explicit_raw_counts"
    provenance$packages$edgeR <- as.character(utils::packageVersion("edgeR"))
    provenance$test_config <- list(normalization = "TMM", filter = "filterByExpr",
                                   dispersion_robust = TRUE, ql_robust = TRUE,
                                   design = design, count_features = rownames(raw),
                                   tested_count_features = rownames(ql),
                                   library_sizes = dge$samples$lib.size,
                                   normalization_factors = dge$samples$norm.factors)
  } else if (method == "wilcoxon") {
    model_groups <- as.character(meta[[group]])
    reference_units <- units[model_groups == reference]
    comparison_units <- units[model_groups == comparison]
    if (!is.null(pair)) {
      pair_order <- unique(pair)
      reference_units <- reference_units[match(pair_order, pair[model_groups == reference])]
      comparison_units <- comparison_units[match(pair_order, pair[model_groups == comparison])]
    }
    ref_values <- as.matrix(expression[, reference_units, drop = FALSE])
    cmp_values <- as.matrix(expression[, comparison_units, drop = FALSE])
    paired <- !is.null(paired_by)
    for (i in which(tab$status == "estimable")) {
      ref <- ref_values[tab$gene[i], ]
      cmp <- cmp_values[tab$gene[i], ]
      exact <- .ps_fm_wilcoxon_exact(cmp, ref, paired, wilcoxon_exact, tab$gene[i])
      tst <- tryCatch(stats::wilcox.test(cmp, ref, paired = paired, exact = exact),
                      error = function(e) e)
      if (inherits(tst, "error")) {
        tab$status[i] <- "not_evaluable"
        tab$error_message[i] <- conditionMessage(tst)
      } else {
        tab$statistic[i] <- unname(tst$statistic)
        tab$p_value[i] <- tst$p.value
        tab$test_detail[i] <- tst$method
        tab$exact_effective[i] <- exact
      }
    }
    provenance$test_config <- list(requested_exact = wilcoxon_exact,
                                   paired = !is.null(paired_by),
                                   effective_exact = stats::setNames(tab$exact_effective, tab$gene))
  } else if (method == "welch_t") {
    provenance$test_config <- list(var_equal = FALSE, paired = !is.null(paired_by))
  }
  family <- if (adjustment_scope == "all") tab$gene else requested
  fam <- .ps_fm_check_test_family(tab, family, method)
  tab$status[tab$status == "estimable" & method != "none" & !is.finite(tab$p_value)] <- "not_evaluable"
  tab$p_value[tab$status != "estimable"] <- NA_real_
  tab$statistic[tab$status != "estimable"] <- NA_real_
  tab$q_value <- NA_real_
  tab$q_value[fam$eligible] <- stats::p.adjust(tab$p_value[fam$eligible], method = "BH")
  effective_method <- if (method == "welch_t" && !is.null(paired_by)) "paired_t" else method
  tab$test <- effective_method
  tab$testing_family <- if (method == "none") "none" else
    if (adjustment_scope == "all") "all_retained_expression_genes" else
    "selected_expression_genes"
  tab$n_ps_expression_genes <- nrow(expression)
  tab$n_family_genes <- if (method == "none") 0L else length(family)
  tab$n_count_input_genes <- if (method == "edger") nrow(raw) else NA_integer_
  tab$n_count_model_genes <- if (method == "edger") nrow(ql) else NA_integer_
  tab$n_filtered_family_features <- length(fam$filtered_ids)
  tab$n_nonfinite_family_p <- length(fam$nonfinite_p_ids)
  tab$n_other_not_estimable_family_features <- length(fam$other_not_estimable_ids)
  tab$n_tested_features <- length(fam$tested_ids)
  tab$n_estimable_tests <- sum(fam$eligible)
  if (method != "none") tab$n_family <- tab$n_estimable_tests
  tab$test_scale <- if (method == "edger") "raw_counts_TMM_QL" else scale
  tab$plot_scale <- scale
  tab$scope_label <- if (adjustment_scope == "all") "all_PS_retained_expression_genes" else
    "selected_PS_retained_expression_genes"
  tab$logFC_definition <- if (method == "edger") "count_model_log2_fold_change" else
    if (method == "limma") "mean_difference_on_recorded_log_expression" else NA_character_
  tab <- .ps_es_choose_display_effect(tab)
  out <- list(schema = "PathwaySpectra_ps_markers_v1", table = tab,
              expression = as.matrix(expression[, units, drop = FALSE]), metadata = meta,
              long = base$long, incomplete_pairs = base$incomplete_pairs,
              pathway_registry = registry,
              settings = list(group = group, reference = reference, comparison = comparison,
                              method = method, effective_method = effective_method,
                              pathway = pathway, requested_genes = requested,
                              paired_by = paired_by, adjustment_scope = adjustment_scope,
                              adjustment_family = family,
                              tested_feature_ids = fam$tested_ids,
                              filtered_family_ids = fam$filtered_ids,
                              nonfinite_family_p_ids = fam$nonfinite_p_ids,
                              other_not_estimable_family_ids = fam$other_not_estimable_ids,
                              plot_scale = scale),
              provenance = c(list(package_version = as.character(utils::packageVersion("PathwaySpectra")),
                                  created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
                                  source_fit_type = psobj$fit_type), provenance))
  class(out) <- c("ps_markers", "list")
  out
}

###############################################################
############## Marker selection and study design ##############
###############################################################

# Some versions need statmod only when enough genes reach the robust fit.
.ps_fm_statmod_hint <- function(expr) {
  withCallingHandlers(expr, error = function(e) {
    if (grepl("statmod", conditionMessage(e), fixed = TRUE)) {
      .ps_si_require_package("statmod")
    }
  })
}

.ps_fm_marker_gene_sets <- function(psobj) {
  pools <- list(psobj$fit$known_gene_sets_identity, psobj$fit$known_gene_sets,
                psobj$fit$unknown_core,
                psobj$fit$gene_sets_combined, psobj$gene_sets)
  registry <- list()
  for (pool in Filter(is.list, pools)) {
    for (name in setdiff(names(pool), names(registry))) {
      registry[[name]] <- unique(as.character(pool[[name]]))
    }
  }
  registry
}

.ps_fm_select_marker_genes <- function(registry, expression, pathway, genes) {
  available <- rownames(expression)
  if (!is.null(pathway)) {
    if (!is.character(pathway) || length(pathway) != 1L || is.na(pathway) ||
        !pathway %in% names(registry))
      stop("The pathway was not found among the fitted gene sets.", call. = FALSE)
    available <- intersect(registry[[pathway]], available)
  }
  if (is.null(genes)) genes <- available
  if (!is.character(genes) || !length(genes) || anyNA(genes) ||
      any(!nzchar(genes)) || anyDuplicated(genes) || !all(genes %in% available)) {
    stop("genes must be unique retained expression genes within the requested pathway.", call. = FALSE)
  }
  genes
}

.ps_fm_stop_ids <- function(result, source) {
  if (is.null(result$detail)) {
    stop("Conflicting ", source, " IDs: ", result$issue, call. = FALSE)
  }
  stop(result$detail, " Use method='none' for descriptive effects. Omit counts and wilcoxon_exact if set.", call. = FALSE)
}

.ps_fm_check_ids <- function(psobj, metadata, source, pair, recorded_cells = FALSE) {
  for (identity in .ps_iu_identity_columns(metadata)) {
    ids <- .ps_iu_trim_id(metadata[[identity]])
    issue <- .ps_iu_id_issue(ids, identity, pair)
    if (is.null(issue)) next
    if (issue == "missing" && .ps_iu_sample_column(identity)) {
      unit <- rownames(metadata)[match(FALSE, .ps_iu_has_id(ids, identity))]
      stop(.ps_iu_missing_sample(psobj, identity, unit, source),
           " Use method='none' for descriptive effects. Omit counts and wilcoxon_exact if set.", call. = FALSE)
    }
    if (issue == "missing") {
      stop("Missing ", source, " ", identity,
           " values. Supply complete IDs or use method='none' for descriptive effects.", call. = FALSE)
    }
    if (identical(psobj$fit_type, "pseudobulk") && .ps_iu_sample_column(identity)) {
      from <- if (recorded_cells) "cells" else source
      .ps_fm_stop_ids(list(detail = .ps_iu_sample_conflict(identity, from, !is.null(pair))), source)
    }
    if (issue == "multiple_pairs") {
      stop("Each ", source, " ", identity, " must map to one paired_by value.", call. = FALSE)
    }
    stop("Repeated ", source, " ", identity,
         " units require paired_by; they are not independent samples. ",
         "Use method='none' for descriptive effects.", call. = FALSE)
  }
}

.ps_fm_marker_design <- function(group, reference, comparison, pairs = NULL) {
  groups <- factor(as.character(group), levels = c(reference, comparison))
  # Keep the last coefficient equal to comparison minus reference.
  design <- if (is.null(pairs)) {
    stats::model.matrix(~ groups, contrasts.arg = list(groups = "contr.treatment"))
  } else {
    pairs <- factor(as.character(pairs))
    stats::model.matrix(~ pairs + groups, contrasts.arg = list(
      pairs = "contr.treatment", groups = "contr.treatment"
    ))
  }
  if (qr(design)$rank != ncol(design) || nrow(design) <= ncol(design)) {
    stop("The marker contrast has no estimable residual degrees of freedom.", call. = FALSE)
  }
  design
}

.ps_fm_wilcoxon_exact <- function(cmp, ref, paired, requested = NULL, gene = NULL) {
  ties <- if (paired) {
    delta <- cmp - ref
    any(delta == 0) || anyDuplicated(abs(delta)) > 0L
  } else {
    anyDuplicated(c(cmp, ref)) > 0L
  }
  if (isTRUE(requested) && ties) {
    stop("Exact Wilcoxon is unavailable for tied values or zero paired differences: ",
         gene, ".", call. = FALSE)
  }
  if (!is.null(requested)) return(requested)
  !ties && length(ref) < 50L && length(cmp) < 50L
}

######################################################
############## Marker result validation ##############
######################################################

.ps_fm_check_test_family <- function(tab, family, method) {
  in_family <- tab$gene %in% family
  eligible <- method != "none" & in_family & tab$status == "estimable" &
    is.finite(tab$p_value)
  filtered_ids <- if (method == "edger") {
    tab$gene[in_family & tab$status == "filtered_low_expression"]
  } else {
    character(0)
  }
  nonfinite_p_ids <- if (method == "none") {
    character(0)
  } else {
    tab$gene[in_family & tab$status != "filtered_low_expression" &
              !is.finite(tab$p_value)]
  }
  tested_ids <- tab$gene[eligible]
  other_not_estimable_ids <- if (method == "none") {
    character(0)
  } else {
    setdiff(family, c(filtered_ids, nonfinite_p_ids, tested_ids))
  }
  list(eligible = eligible, tested_ids = tested_ids,
       filtered_ids = filtered_ids, nonfinite_p_ids = nonfinite_p_ids,
       other_not_estimable_ids = other_not_estimable_ids)
}

#' Print a saved gene contrast
#' @param x A saved `ps_markers` result.
#' @param ... Unused.
#' @return The result, invisibly.
#' @export
print.ps_markers <- function(x, ...) {
  .ps_fm_validate_markers(x)
  cat("PathwaySpectra saved gene contrast\n")
  cat("  method   : ", x$settings$effective_method, "\n", sep = "")
  cat("  contrast : ", x$settings$comparison, " - ", x$settings$reference, "\n", sep = "")
  cat("  units    : ", ncol(x$expression), "\n", sep = "")
  cat("  family   : ", length(x$settings$adjustment_family), " ",
      x$settings$adjustment_scope, " PS retained genes\n", sep = "")
  cat("  inspect  : markers$table; ps_gene_plot(markers, pathway=...)\n")
  invisible(x)
}

.ps_fm_validate_markers <- function(markers) {
  if (inherits(markers, "psobj")) {
    stop("ps_gene_plot() takes a saved ps_markers result. First run ",
         "markers <- ps_find_markers(psobj, metadata, group.by = ..., group.1 = ..., group.2 = ..., method = ...); ",
         "then ps_gene_plot(markers, pathway = ...).", call. = FALSE)
  }
  if (!inherits(markers, "ps_markers") ||
      !identical(markers$schema, "PathwaySpectra_ps_markers_v1") ||
      !is.data.frame(markers$table) || !"gene" %in% names(markers$table) ||
      !(is.matrix(markers$expression) || inherits(markers$expression, "Matrix")) || !nrow(markers$expression) ||
      !ncol(markers$expression) || is.null(rownames(markers$expression)) ||
      is.null(colnames(markers$expression)) || anyDuplicated(rownames(markers$expression)) ||
      anyDuplicated(colnames(markers$expression)) ||
      anyDuplicated(markers$table$gene) ||
      !all(markers$table$gene %in% rownames(markers$expression)) ||
      !is.data.frame(markers$metadata) ||
      anyDuplicated(rownames(markers$metadata)) ||
      !setequal(rownames(markers$metadata), colnames(markers$expression)) ||
      !is.data.frame(markers$long) || !is.list(markers$settings) ||
      !is.list(markers$pathway_registry)) {
    stop("The saved marker result is invalid. Run ps_find_markers() again.",
         call. = FALSE)
  }
  invisible(markers)
}
