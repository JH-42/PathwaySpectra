################################################################
############## Alpha sensitivity to gene deletion ##############
################################################################

#' Sensitivity of pathway alpha to deleting individual genes
#'
#' Delete one expression/dictionary row at a time, solve the same joint NNLS,
#' and score the selected pathway against its original common market.
#' `delta_alpha = alpha_original - alpha_without_gene`; positive values mean
#' the gene's presence raises this fitted alpha. This is a model sensitivity,
#' not a causal gene effect, additive attribution, or significance test.
#'
#' @param psobj A `psobj` retaining solver-scale `analysis_expression`,
#'   `fit$dictionary_matrix`, `analysis_activity`, and recorded `training_scale`.
#' @param metadata Metadata for independent analysis units or their cells.
#' @param group.by Metadata grouping column.
#' @param group.1,group.2 Explicit single levels; difference is `group.1 - group.2`.
#' @param pathway One Known pathway ID.
#' @param genes Gene IDs to delete individually. `NULL` selects nonzero rows of
#'   the selected pathway's dictionary column. Requested IDs absent from
#'   the dictionary remain in the result with missing sensitivity and a status.
#' @param output Return `"table"` (default), `"plot"`, or `"both"`.
#' @param palette Colors named `positive`, `negative`, and `zero`, or three
#'   colors in that fixed order. Categorical `"color1"`-`"color10"` presets
#'   are not valid for directional meaning.
#' @param control_total_load If `TRUE` (default), use the same contrast-local
#'   total-Known-load coordinate rule as [ps_market_plot()] for the baseline and
#'   every one-gene deletion. The common-market coefficients stay fixed.
#'   If `FALSE`, use raw-activity
#'   strength coordinates throughout the deletion run.
#' @param markers Optional saved `ps_markers` result. If omitted, an existing
#'   `psobj$gene_markers` result is used. No differential-expression calculation
#'   is performed here. The saved expression, contrast units and metadata must
#'   match this sensitivity run exactly. Expression-test statistics are appended
#'   as `de_*` columns; they are not tests of alpha sensitivity. Pairing, when
#'   present in the DE result, applies only to its expression test.
#' @param ... Named controls: `market_model`, `market_weighting`, `title`, and
#'   `top_n` (positive integer; default 30 displayed evaluable genes).
#'   `"theil_sen"` requires `market_weighting="uniform"`. No pairing,
#'   scale transformation, ridge, or dictionary rebuilding controls are accepted.
#' @return A table ranked by the absolute change in alpha (`delta_alpha`),
#'   a plot, or a list containing both. The `baseline` field gives the result
#'   before removing any gene. The `qc` field gives the numerical checks. The
#'   `settings` field records the inputs and settings. Table and plot
#'   attributes retain these details and all requested gene rows.
#' @details The plot shows baseline \eqn{\alpha} minus the value after removing one
#' gene. Positive plotted values mean that the value is lower after removal.
#' The table retains all candidate genes, including cases that could not be
#' evaluated. The plotted values are descriptive point estimates.
#'
#' Analysis units must already match the recorded solver matrix;
#'   metadata uses the same mapping and independent-unit contrast as
#'   [ps_market_plot()]. `paired_by` is not supported. Before any gene is deleted,
#'   the NNLS refit on the full dictionary must reproduce every stored Activity
#'   value and all public coordinates.
#'   Expression rows outside the dictionary are recorded and excluded. All
#'   dictionary columns remain in NNLS, including columns hidden from the
#'   public analysis matrix. A matching stored full training activity is also
#'   checked when available. Baseline activity tolerance is 1e-8 relative to its maximum scale;
#'   coordinate and alpha tolerance is 1e-8. Failure stops with diagnostic QC.
#'   The baseline common market is fitted once. Deletions keep the original
#'   dictionary columns, retained expression scale, fitted market coefficients
#'   and inverse link. Known coefficient shares are recalculated after each
#'   deletion, using their new within-Known denominator. There is no expression
#'   renormalization, dictionary normalization, NMF/HVG rerun, or market refit.
#'   Empty dictionary columns, deficient rank, Gram reciprocal condition below
#'   1e-6, failed NNLS/KKT checks, and unavailable target coordinates remain
#'   marked as not evaluable. The Gram reciprocal-condition check supplements
#'   the dictionary rank check and follows the native coefficient solver's
#'   numerical safeguards.
#' @section Baseline support prerequisite:
#' An evaluable common-market baseline is required before deletion. The default
#' support check requires at least `max(10, 0.05 * n)` positive coefficients
#' per program in the original fit. Here `n` is the total number of selected
#' comparison units across both groups. With fewer than ten units in total,
#' the default check yields no market expectation or excess return (`alpha`),
#' and the sensitivity analysis stops. The public baseline also needs at least
#' two units in each group. Sparse controls cannot be changed through `...`.
#' Constant coordinates, too few Known programs eligible for the market fit,
#' and failed market fits can also prevent a baseline. Inspect the baseline
#' table and diagnostic QC attached to the error.
#'
#' Each deletion applies the same support rule to the target's refitted
#' coefficients. The table records the positive count (`n_nonzero_without_gene`),
#' total units, threshold, and support status. Rows marked `too_sparse` retain
#' the observed coordinates but have no market expectation, alpha, quadrant, or
#' change in alpha. They are omitted from the plot.
#' @export
#' @examples
#' # Simulated expression for fitting the reference.
#' x <- outer(1:96, 1:16, function(i, j) {
#'   100 + (i * (j + 3L)) %% 37L + (i + j)^2 %% 31L
#' })
#' dimnames(x) <- list(paste0("g", 1:96), paste0("s", 1:16))
#' sets <- split(rownames(x)[1:72], rep(paste0("program", 1:12), each = 6L))
#' metadata <- data.frame(group = rep(c("control", "treated"), each = 8L),
#'   row.names = colnames(x))
#' fit <- ps_fit_bulk(x, gene_sets = sets, k = 2L)
#' target <- "program1"
#' ps_alpha_gene_sensitivity(fit, metadata, pathway = target,
#'   genes = sets[[target]][1L],
#'   group.by = "group", group.1 = "treated", group.2 = "control")
ps_alpha_gene_sensitivity <- function(psobj, metadata,
                                      pathway, genes = NULL,
                                      output = c("table", "plot", "both"),
                                      palette = NULL, control_total_load = TRUE,
                                      markers = NULL, ...,
                                      group.by = NULL, group.1 = NULL, group.2 = NULL) {
  .ps_cg_validate_contrast(group.by, group.1, group.2)
  group <- group.by
  comparison <- group.1
  reference <- group.2
  output <- match.arg(output)
  dots <- .ps_fap_check_extra_options(list(...), c("market_model", "market_weighting", "title", "top_n"),
    "ps_alpha_gene_sensitivity")
  top_n <- dots$top_n %||% 30L
  if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) ||
    top_n < 1L || top_n > .Machine$integer.max || top_n != floor(top_n)) {
    stop("top_n must be a positive integer.", call. = FALSE)
  }
  if (!inherits(psobj, "psobj")) {
    stop("psobj must be a PathwaySpectra object.", call. = FALSE)
  }
  if (!is.logical(control_total_load) || length(control_total_load) != 1L ||
    is.na(control_total_load)) {
    stop("control_total_load must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.character(pathway) || length(pathway) != 1L || is.na(pathway) || !nzchar(pathway))
    stop("pathway must be one non-empty Known pathway ID.", call. = FALSE)
  de_result <- .ps_ags_check_gene_contrast(psobj, metadata, group, reference, comparison,
    markers %||% psobj$gene_markers)
  input <- .ps_ags_gene_deletion_inputs(psobj)
  X <- input$X
  D <- input$D
  activity <- input$activity
  roles <- .ps_ph_roles_for_matrix(psobj, colnames(activity))
  if (!pathway %in% colnames(D) || !identical(unname(roles[pathway]), "known"))
    stop("pathway must name a fitted Known dictionary column.", call. = FALSE)
  if (is.null(genes)) genes <- rownames(D)[D[, pathway] > 0]
  if (!is.character(genes) || !length(genes) || anyNA(genes) || any(!nzchar(genes)) ||
    anyDuplicated(genes)) stop("genes must contain unique, non-empty gene IDs.", call. = FALSE)
  qc <- list(activity_tolerance = 1e-8, coordinate_tolerance = 1e-8,
    gram_rcond_minimum = 1e-6, kkt_tolerance = 1e-6,
    baseline_dictionary = .ps_ags_check_deletion_rank(D))
  if (qc$baseline_dictionary$status != "ok")
    .ps_ags_stop_baseline_error("Baseline dictionary is not numerically evaluable.", qc)
  solved <- .ps_ags_fit_deleted_nnls(X, D)
  qc$baseline_solver <- solved$qc
  if (solved$status != "ok") .ps_ags_stop_baseline_error("Baseline NNLS failed its numerical checks.", qc)
  A0 <- solved$activity
  qc$activity_max_abs_error <- max(abs(A0[, colnames(activity), drop = FALSE] - activity))
  qc$activity_relative_error <- qc$activity_max_abs_error / max(1, max(abs(activity)))
  if (qc$activity_relative_error > qc$activity_tolerance)
    .ps_ags_stop_baseline_error("Baseline NNLS does not reproduce the complete stored analysis_activity; deletion stopped.", qc)
  full <- input[["full_activity"]]
  qc$full_training_activity_checked <- !is.null(full)
  qc$full_training_activity_source <- input$full_activity_source
  if (!is.null(full)) {
    qc$full_activity_relative_error <- max(abs(A0 - full)) /
      max(1, max(abs(full)))
    if (qc$full_activity_relative_error > qc$activity_tolerance)
      .ps_ags_stop_baseline_error("Baseline NNLS does not reproduce the complete stored training activity; deletion stopped.", qc)
  }
  reconstructed <- psobj
  reconstructed$analysis_activity <- A0[, colnames(activity), drop = FALSE]
  coords0 <- .ps_pm_market_coordinates(
    reconstructed, metadata, group, reference, comparison,
    control_total_load = control_total_load
  )
  # Freeze the common market so every deletion uses the same reference.
  market_weighting <- match.arg(dots$market_weighting %||% "energy", c("energy", "uniform"))
  baseline <- ps_market_plot(psobj, metadata, group.by = group, group.2 = reference, group.1 = comparison,
    alpha = TRUE, output = "table", market_model = dots$market_model %||% "bounded_logit_lm",
    market_weighting = market_weighting,
    control_total_load = control_total_load)
  original_coords <- baseline
  original_coords$pathway <- baseline$Pathway
  coord_fields <- c("dShare", "dStrength")
  masks_match <- all(vapply(coord_fields, function(field) {
    identical(is.na(coords0[[field]]), is.na(original_coords[[field]])) &&
      identical(is.finite(coords0[[field]]), is.finite(original_coords[[field]]))
  }, logical(1)))
  qc$coords_max_abs_error <- if (masks_match) max(c(0, unlist(lapply(coord_fields, function(field) {
    keep <- is.finite(original_coords[[field]])
    abs(coords0[[field]][keep] - original_coords[[field]][keep])
  })))) else Inf
  qc$coordinates_reproduced <- identical(coords0$pathway, original_coords$pathway) &&
    identical(coords0$role, original_coords$role) && masks_match &&
    qc$coords_max_abs_error <= qc$coordinate_tolerance
  if (!qc$coordinates_reproduced)
    .ps_ags_stop_baseline_error("Baseline NNLS coordinates do not reproduce the ps_market_plot() coordinates. Gene deletion stopped.", qc)
  selected <- baseline[baseline$Pathway == pathway, , drop = FALSE]
  if (nrow(selected) != 1L || !is.finite(selected$alpha) ||
    !selected$status %in% c("ok", "near_axis", "delta_at_limit"))
    .ps_ags_stop_baseline_error(.ps_ags_explain_baseline(selected), c(qc, list(baseline = baseline)))
  market_fit <- list(intercept = selected$market_intercept, slope = selected$market_slope,
    coefficient_scale = selected$coefficient_scale, market_model = selected$market_model,
    market_model_id = selected$market_model_id, weighting = market_weighting,
    n_market = selected$n_market, alpha_estimand = "common_market")
  yhat0 <- .ps_ags_predict_strength(coords0$dShare, market_fit)
  scored <- match(baseline$Pathway, coords0$pathway)
  alpha0 <- coords0$dStrength[scored] - yhat0[scored]
  evaluable <- is.finite(baseline$alpha)
  qc$alpha_max_abs_error <- max(abs(alpha0[evaluable] - baseline$alpha[evaluable]))
  if (!is.finite(qc$alpha_max_abs_error) || qc$alpha_max_abs_error > qc$coordinate_tolerance)
    .ps_ags_stop_baseline_error("Reconstructed baseline does not reproduce public common-market alpha.", qc)
  rows <- lapply(genes, function(gene) {
    out <- data.frame(gene = gene,
      dictionary_member = gene %in% rownames(D) && D[gene, pathway] > 0,
      dShare_without_gene = NA_real_, dStrength_without_gene = NA_real_,
      load_adjustment_status_without_gene = NA_character_,
      n_load_fit_without_gene = NA_integer_,
      n_units_without_gene = NA_integer_, n_nonzero_without_gene = NA_integer_,
      sparse_threshold_without_gene = NA_real_, sparse_pass_without_gene = NA,
      sparse_status_without_gene = NA_character_,
      market_expected_without_gene = NA_real_, alpha_without_gene = NA_real_,
      alpha_quadrant_without_gene = NA_character_,
      delta_alpha = NA_real_, status = "gene_not_in_dictionary", error_message = NA_character_,
      dictionary_rank = NA_integer_, gram_rcond = NA_real_, kkt_relative_error = NA_real_,
      empty_columns = "", stringsAsFactors = FALSE)
    if (!gene %in% rownames(D)) return(out)
    retain <- rownames(D) != gene
    Dg <- D[retain, , drop = FALSE]
    Xg <- X[retain, , drop = FALSE]
    dq <- .ps_ags_check_deletion_rank(Dg)
    out$dictionary_rank <- dq$rank
    out$gram_rcond <- dq$gram_rcond
    out$empty_columns <- paste(dq$empty_columns, collapse = ";")
    if (dq$status != "ok") {
      out$status <- dq$status
      return(out)
    }
    deleted <- .ps_ags_fit_deleted_nnls(Xg, Dg)
    out$kkt_relative_error <- deleted$qc$kkt_relative_error %||% NA_real_
    if (deleted$status != "ok") {
      out$status <- deleted$status
      out$error_message <- deleted$message %||% NA_character_
      return(out)
    }
    changed <- psobj
    changed$analysis_activity <- deleted$activity[, colnames(activity), drop = FALSE]
    dc <- .ps_pm_market_coordinates(
      changed, metadata, group, reference, comparison,
      control_total_load = control_total_load
    )
    dc <- dc[dc$pathway == pathway, , drop = FALSE]
    out$dShare_without_gene <- dc$dShare
    out$dStrength_without_gene <- dc$dStrength
    out$load_adjustment_status_without_gene <- dc$load_adjustment_status
    out$n_load_fit_without_gene <- dc$n_load_fit
    out$n_units_without_gene <- dc$n_units
    out$n_nonzero_without_gene <- dc$n_nonzero
    out$sparse_threshold_without_gene <- dc$sparse_threshold
    out$sparse_pass_without_gene <- dc$sparse_pass
    out$sparse_status_without_gene <- dc$sparse_status
    if (!isTRUE(dc$sparse_pass)) {
      out$status <- dc$sparse_status
      return(out)
    }
    if (!is.finite(dc$dShare) || !is.finite(dc$dStrength)) {
      out$status <- "target_coordinates_not_evaluable"
      return(out)
    }
    expected <- .ps_ags_predict_strength(dc$dShare, market_fit)
    if (!is.finite(expected) || (market_fit$coefficient_scale == "logit_transformed_strength" &&
      (expected <= -1 || expected >= 1))) {
      out$status <- "prediction_not_evaluable"
      return(out)
    }
    out$market_expected_without_gene <- expected
    out$alpha_without_gene <- dc$dStrength - expected
    out$delta_alpha <- selected$alpha - out$alpha_without_gene
    out$alpha_quadrant_without_gene <- .ps_aq_label_quadrants(dc$dShare, out$alpha_without_gene)
    out$status <- if (abs(dc$dStrength) >= 1 - 1e-12) "delta_at_limit" else
      if (out$alpha_quadrant_without_gene == "boundary") "near_axis" else "ok"
    out
  })
  tab <- do.call(rbind, rows)
  tab <- tab[order(-abs(tab$delta_alpha), seq_len(nrow(tab)), na.last = TRUE), , drop = FALSE]
  rownames(tab) <- NULL
  if (!is.null(de_result)) tab <- .ps_ags_add_gene_contrast(tab, de_result)
  unit_meta <- .ps_ph_metadata_for_units(psobj, metadata, rownames(activity), group,
    "ps_alpha_gene_sensitivity", analysis = TRUE)
  labels <- .ps_iu_as_id(unit_meta[[group]])
  used <- !is.na(labels) & labels %in% c(reference, comparison)
  settings <- list(
    reference = reference, comparison = comparison, group = group, pathway = pathway,
    requested_genes = genes, training_scale = psobj$training_scale,
    control_total_load_requested = control_total_load,
    market = market_fit, analysis_units = rownames(activity), dictionary_columns = colnames(D),
    contrast_unit_ids = rownames(activity)[used], n_reference = sum(labels == reference, na.rm = TRUE),
    n_comparison = sum(labels == comparison, na.rm = TRUE), excluded_unit_count = sum(!used),
    analysis_columns = colnames(activity), hidden_solver_columns = setdiff(colnames(D), colnames(activity)),
    extra_expression_genes = input$extra_expression_genes,
    extra_expression_gene_count = length(input$extra_expression_genes),
    market_peer_table = baseline[is.finite(baseline$alpha) & baseline$role == "known",
      c("Pathway", "dShare", "dStrength", "weight", "weight_source", "excluded"), drop = FALSE],
    source_settings = psobj$provenance)
  if (!is.null(de_result)) {
    settings$expression_DE <- list(method = de_result$settings$effective_method,
      paired_by = de_result$settings$paired_by,
      adjustment_scope = de_result$settings$adjustment_scope,
      adjustment_family = de_result$settings$adjustment_family)
  }
  if (output == "table") {
    attr(tab, "ps_baseline") <- baseline
    attr(tab, "ps_qc") <- qc
    attr(tab, "ps_settings") <- settings
    return(tab)
  }
  plot <- .ps_ags_plot_gene_sensitivity(tab, pathway, selected$alpha, palette, top_n, dots$title)
  attr(plot, "ps_data") <- tab
  if (output == "plot") {
    attr(plot, "ps_baseline") <- baseline
    attr(plot, "ps_qc") <- qc
    attr(plot, "ps_settings") <- settings
    return(plot)
  }
  list(table = tab, plot = plot, baseline = baseline, qc = qc, settings = settings)
}

#############################################################
############## Input checks and NNLS refitting ##############
#############################################################

.ps_ags_check_gene_contrast <- function(psobj, metadata, group, reference, comparison, markers) {
  if (is.null(markers)) return(NULL)
  .ps_fm_validate_markers(markers)
  settings <- markers$settings
  if (!identical(settings$group, group) || !identical(settings$reference, reference) ||
    !identical(settings$comparison, comparison)) {
    stop("Saved markers have a different grouping variable or contrast direction than this gene sensitivity analysis.", call. = FALSE)
  }
  genes <- rownames(psobj$analysis_expression)
  if (!identical(settings$plot_scale, psobj$training_scale) ||
    !setequal(rownames(markers$expression), genes)) {
    stop("Saved marker genes or training scale do not match this input; recompute markers.", call. = FALSE)
  }
  units <- colnames(psobj$analysis_expression)
  meta <- .ps_ph_metadata_for_units(psobj, metadata, units, c(group, settings$paired_by),
    "ps_alpha_gene_sensitivity", analysis = TRUE)
  labels <- .ps_iu_as_id(meta[[group]])
  contrast_units <- units[!is.na(labels) & labels %in% c(reference, comparison)]
  if (!setequal(contrast_units, colnames(markers$expression)) ||
    !setequal(contrast_units, rownames(markers$metadata))) {
    stop("Saved marker contrast units differ from sensitivity units; incomplete pairs or another subset cannot be joined.", call. = FALSE)
  }
  # A whole-fit hash also changes for reordered or out-of-contrast samples.
  saved <- markers$expression
  current <- psobj$analysis_expression[rownames(saved), colnames(saved), drop = FALSE]
  if (!isTRUE(all(saved == current))) {
    stop("Saved marker expression values differ from this input; recompute markers.", call. = FALSE)
  }
  meta <- meta[contrast_units, , drop = FALSE]
  recorded <- markers$metadata[contrast_units, , drop = FALSE]
  for (column in c(group, settings$paired_by)) {
    if (!identical(.ps_iu_as_id(meta[[column]]), .ps_iu_as_id(recorded[[column]]))) {
      stop("Saved marker metadata labels differ from this gene sensitivity analysis in column: ", column, ".", call. = FALSE)
    }
  }
  markers
}


.ps_ags_gene_deletion_inputs <- function(psobj) {
  if (!is.character(psobj$training_scale) || length(psobj$training_scale) != 1L ||
    is.na(psobj$training_scale) || !nzchar(psobj$training_scale))
    stop("The recorded training_scale is required; expression scale will not be guessed.", call. = FALSE)
  mats <- list(X = psobj$analysis_expression, D = psobj$fit$dictionary_matrix,
    activity = psobj$analysis_activity)
  for (name in names(mats)) {
    M <- mats[[name]]
    if (is.null(M) || length(dim(M)) != 2L || !all(dim(M) > 0))
      stop("Missing/empty matrix: ", name, call. = FALSE)
    M <- as.matrix(M)
    if (!is.numeric(M) || any(!is.finite(M)) || any(M < 0))
      stop(name, " must be finite non-negative solver-scale values.", call. = FALSE)
    axes <- dimnames(M)
    if (is.null(axes)) stop(name, " requires row and column names.", call. = FALSE)
    if (any(vapply(axes, function(ids) {
      is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) > 0L
    }, logical(1)))) stop(name, " requires unique, non-empty row and column names.", call. = FALSE)
    mats[[name]] <- M
  }
  if (!all(rownames(mats$D) %in% rownames(mats$X))) {
    missing <- setdiff(rownames(mats$D), rownames(mats$X))
    stop("Missing dictionary genes in expression rows: ", length(missing), ". Examples: ",
         paste(utils::head(missing, 5L), collapse = ", "), ".", call. = FALSE)
  }
  if (!setequal(colnames(mats$X), rownames(mats$activity))) {
    expression_only <- setdiff(colnames(mats$X), rownames(mats$activity))
    activity_only <- setdiff(rownames(mats$activity), colnames(mats$X))
    expression_examples <- if (length(expression_only)) {
      paste(utils::head(expression_only, 5L), collapse = ", ")
    } else "none"
    activity_examples <- if (length(activity_only)) {
      paste(utils::head(activity_only, 5L), collapse = ", ")
    } else "none"
    stop("Expression columns and Activity rows must identify the same analysis units. ",
         "Only in expression (", length(expression_only), "): ", expression_examples,
         ". Only in Activity (", length(activity_only), "): ", activity_examples,
         ".", call. = FALSE)
  }
  if (!all(colnames(mats$activity) %in% colnames(mats$D))) {
    missing <- setdiff(colnames(mats$activity), colnames(mats$D))
    stop("Activity components missing from dictionary columns: ", length(missing), ". Examples: ",
         paste(utils::head(missing, 5L), collapse = ", "), ".", call. = FALSE)
  }
  mats$extra_expression_genes <- setdiff(rownames(mats$X), rownames(mats$D))
  mats$X <- mats$X[rownames(mats$D), rownames(mats$activity), drop = FALSE]
  mats$full_activity_source <- NA_character_
  projected <- psobj$origin_api %in% c("ps_project_sc", "ps_project_spatial", "ps_project")
  candidates <- if (isTRUE(projected))
    list(projection_raw_activity_matrix = psobj$projection[["raw_activity_matrix", exact = TRUE]]) else
    list(raw_activity_matrix = psobj$fit[["raw_activity_matrix", exact = TRUE]],
      raw_activity_matrix_raw = psobj$fit[["raw_activity_matrix_raw", exact = TRUE]])
  for (name in names(candidates)) {
    saved <- candidates[[name]]
    if (!is.null(saved) && setequal(rownames(saved), rownames(mats$activity)) &&
      setequal(colnames(saved), colnames(mats$D))) {
      saved <- as.matrix(saved[rownames(mats$activity), colnames(mats$D), drop = FALSE])
      if (any(!is.finite(saved)) || any(saved < 0))
        stop("Stored full training activity is invalid.", call. = FALSE)
      mats[["full_activity"]] <- saved
      mats$full_activity_source <- name
      break
    }
  }
  mats
}

.ps_ags_check_deletion_rank <- function(D) {
  empty <- colnames(D)[colSums(D) == 0]
  out <- list(status = "ok", rank = 0L, gram_rcond = NA_real_, empty_columns = empty)
  if (length(empty)) {
    out$status <- "deleted_empty_column"
    return(out)
  }
  singular <- svd(D, nu = 0, nv = 0)$d
  out$rank <- as.integer(sum(singular > max(dim(D)) * max(singular) * .Machine$double.eps))
  if (out$rank != ncol(D)) {
    out$status <- "deleted_rank_deficient"
    return(out)
  }
  out$gram_rcond <- rcond(crossprod(D))
  if (!is.finite(out$gram_rcond) || out$gram_rcond < 1e-6) out$status <- "unsupported_ill_conditioned"
  out
}

.ps_ags_stop_baseline_error <- function(message, qc) {
  .ps_u_stop_error(message, "ps_gene_sensitivity_baseline_error", qc = qc)
}

.ps_ags_fit_deleted_nnls <- function(X, D) {
  A <- tryCatch(
    .ps_fd_solve_direct_nnls(X, D, num_cores = 1L),
    error = function(e) {
      if (inherits(e, "ps_native_control_error")) stop(e)
      e
    }
  )
  if (inherits(A, "error")) return(list(status = "nnls_failed", message = conditionMessage(A), qc = list()))
  if (!is.matrix(A) || !identical(dimnames(A), list(colnames(X), colnames(D))) ||
    any(!is.finite(A)) || any(A < 0)) return(list(status = "nnls_invalid_activity", qc = list()))
  H <- t(A)
  gradient <- crossprod(D, D %*% H - X)
  scale <- max(1, max(abs(crossprod(D, X))))
  active <- H > 1e-10 * max(1, max(H))
  violation <- max(c(0, -gradient, abs(gradient[active]))) / scale
  list(status = if (violation <= 1e-6) "ok" else "nnls_kkt_failed", activity = A,
    qc = list(kkt_relative_error = violation))
}

###################################################################
############## Baseline and gene sensitivity results ##############
###################################################################

.ps_ags_explain_baseline <- function(selected) {
  if (nrow(selected) != 1L)
    return("Selected pathway has no unique baseline common-market row; inspect diagnostic QC.")
  fields <- intersect(c("status", "market_evaluability_reason", "load_adjustment_status"), names(selected))
  reasons <- unique(unlist(lapply(fields, function(nm) {
    v <- as.character(selected[[nm]][1])
    if (!is.na(v) && nzchar(v)) paste0(nm, "=", v) else NULL
  })))
  support <- if (all(c("n_nonzero", "n_units", "sparse_threshold", "sparse_pass") %in% names(selected)))
    paste0(" Raw H>0 support: ", selected$n_nonzero[1], "/", selected$n_units[1],
      "; required >= ", selected$sparse_threshold[1], "; sparse_pass=", selected$sparse_pass[1], ".") else ""
  paste0("Selected pathway has no evaluable baseline common-market alpha (",
    paste(reasons, collapse = "; "), ").", support,
    " Default support requires max(10, 0.05 * total comparison n) original positive H coefficients; n<10 gives no default alpha. Other coordinate, reference or market-fit failures can also prevent evaluation. Inspect the baseline table in diagnostic QC.")
}

.ps_ags_predict_strength <- function(x, market) {
  eta <- market$intercept + market$slope * x
  switch(market$coefficient_scale, logit_transformed_strength = 2 * stats::plogis(eta) - 1,
    original_strength = eta,
    stop("Use a market fit on the logit-transformed or original dStrength scale.", call. = FALSE))
}

.ps_ags_add_gene_contrast <- function(tab, markers) {
  columns <- intersect(c("p_value", "q_value", "delta", "median_delta", "logFC",
    "statistic", "cohens_d", "hedges_g", "effect_status", "effect_ci_low",
    "effect_ci_high", "ci_status", "display_effect", "display_effect_metric",
    "n_reference", "n_comparison", "test", "test_detail", "exact_effective",
    "test_scale", "plot_scale", "direction", "contrast", "logFC_definition",
    "testing_family", "n_family_genes",
    "n_estimable_tests", "scope_label"), names(markers$table))
  idx <- match(tab$gene, markers$table$gene)
  for (column in columns) tab[[paste0("de_", column)]] <- markers$table[[column]][idx]
  tab$de_status <- markers$table$status[idx]
  tab$de_status[is.na(idx)] <- "not_in_markers"
  outside <- !is.na(idx) & !tab$gene %in% markers$settings$adjustment_family
  tab$de_status[outside] <- "outside_adjustment_family"
  tab$de_p_value[outside] <- NA_real_
  tab$de_q_value[outside] <- NA_real_
  tab$de_statistic[outside] <- NA_real_
  tab
}

.ps_ags_plot_gene_sensitivity <- function(tab, pathway, original_alpha, palette, top_n, title) {
  shown <- utils::head(tab[is.finite(tab$delta_alpha), , drop = FALSE], top_n)
  shown$direction <- ifelse(shown$delta_alpha > 0, "positive",
    ifelse(shown$delta_alpha < 0, "negative", "zero"))
  shown$gene <- factor(shown$gene, levels = rev(shown$gene))
  colours <- .ps_ph_map_role_colors(
    c("positive", "negative", "zero"), palette,
    c(positive = "#D23C77", negative = "#237D80", zero = "#8C8C8C"),
    semantic_levels = c("positive", "negative", "zero")
  )
  ggplot2::ggplot(shown, ggplot2::aes(x = .data$delta_alpha, y = .data$gene, colour = .data$direction)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$delta_alpha, yend = .data$gene),
      linewidth = .4, show.legend = TRUE) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_colour_manual(values = colours,
      labels = c(positive = "Lower after removal", negative = "Higher after removal", zero = "Unchanged"),
      name = NULL) +
    ggplot2::scale_x_continuous(labels = .ps_ph_format_number) +
    ggplot2::labs(x = "\u03b1 before \u2212 \u03b1 after gene removal", y = NULL,
      title = title %||% paste(.ps_ph_short_component_names(pathway), "gene removal"),
      subtitle = paste0("\u03b1 = ", .ps_ph_format_fixed(original_alpha, 3L))) +
    .ps_ph_plot_theme()
}
