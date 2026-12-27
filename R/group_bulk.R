##################################################
############## Bulk sample grouping ##############
##################################################

#' Group fitted bulk samples by gene expression or a continuous phenotype
#'
#' Supply exactly one of `gene` and `phenotype`. Thresholds use fitted samples
#' with observed values. Ties stay together. Each group needs at least two
#' samples. Grouping does not change or refit the model.
#'
#' @param fit A bulk `psobj` returned by [ps_fit_bulk()].
#' @param metadata A data frame covering every fitted sample. Extra rows are
#'   ignored. Existing `ps_group` and `ps_value` columns are not overwritten.
#' @param gene One or more exact retained gene IDs, as a character vector or
#'   one string separated by commas (including full-width commas) or whitespace.
#'   A single gene uses its fitted log2(CPM or TPM + 1) expression directly.
#' @param phenotype Name of one numeric metadata column. Numeric text is
#'   accepted. Missing values, blanks and `"NA"` are treated as missing.
#' @param split_method `"tertiles"` (default) uses values at or below the lower
#'   third and strictly above the upper third, as in the paper's RNA contrast.
#'   All four breaks including the minimum and maximum must be distinct.
#'   `"quartiles"` includes both outer boundaries (at or below Q1 and at or
#'   above Q3). Quantiles use type 7. For `"median"` and `"cutoff"`, High means
#'   strictly above the threshold. For one gene, `"detected"` compares positive
#'   expression (High) with zero (Low).
#' @param cutoff One finite numeric threshold for `"cutoff"` only.
#' @param sample_column Name of the sample ID column, or `NULL` for row names.
#' @param score_method For multiple genes, `NULL` selects `"mean_z"`. Each gene
#'   is centered at its mean and divided by its sample standard deviation
#'   (denominator n - 1) across all fitted samples before averaging the
#'   z-scores per sample. Genes with zero variance cause an error.
#'   `"mean_expression"` averages fitted expression directly. Leave this
#'   argument `NULL` for a single gene or a phenotype.
#' @return Metadata in fitted sample order with sample IDs as row names,
#'   `ps_group` (High, Low or `NA` for middle or missing values) and numeric
#'   `ps_value`. The `ps_grouping` attribute records the source, variable IDs,
#'   split method, lower and upper thresholds and, for multiple genes,
#'   the effective `score_method`.
#' @export
ps_group_bulk <- function(fit, metadata, gene = NULL, phenotype = NULL,
                          split_method = c("tertiles", "median", "quartiles",
                                           "cutoff", "detected"),
                          cutoff = NULL, sample_column = NULL,
                          score_method = NULL) {
  if (!inherits(fit, "psobj") || !identical(fit$fit_type, "bulk")) {
    stop("Supply a bulk psobj from ps_fit_bulk().", call. = FALSE)
  }
  if (is.null(gene) == is.null(phenotype)) {
    stop("Supply exactly one of gene and phenotype.", call. = FALSE)
  }
  if (!is.null(phenotype) && identical(phenotype, sample_column)) {
    stop("Choose a phenotype other than the sample ID.", call. = FALSE)
  }
  gene <- .ps_gb_genes(gene)
  score_method <- .ps_gb_score_method(gene, score_method)
  method <- match.arg(split_method)
  if (method == "detected" && length(gene) != 1L) {
    stop("The detected split requires a single gene.", call. = FALSE)
  }
  if (method == "cutoff") {
    if (!is.numeric(cutoff) || length(cutoff) != 1L ||
        !is.null(dim(cutoff)) || !is.finite(cutoff)) {
      stop("Supply one finite numeric cutoff.", call. = FALSE)
    }
  } else if (!is.null(cutoff)) {
    stop("Use cutoff only with split_method = 'cutoff'.", call. = FALSE)
  }

  ids <- rownames(fit$analysis_activity)
  .ps_gb_check_ids(ids, "Fitted sample IDs")
  meta <- .ps_gb_metadata(metadata, ids, sample_column)
  if (!is.null(gene)) {
    value <- .ps_gb_expression(fit, gene, ids, score_method)
  } else {
    value <- .ps_gb_phenotype(meta, phenotype)
  }

  observed <- value[!is.na(value)]
  if (length(observed) < 4L) {
    stop("At least four observed fitted samples are required.", call. = FALSE)
  }
  if (method == "tertiles") {
    breaks <- stats::quantile(observed, c(0, 1 / 3, 2 / 3, 1), type = 7, names = FALSE)
    if (anyDuplicated(breaks)) {
      stop("Tertile breaks coincide with each other or the minimum or maximum. ",
           "Choose another split method.", call. = FALSE)
    }
    lower <- breaks[2L]
    upper <- breaks[3L]
  } else if (method == "quartiles") {
    breaks <- stats::quantile(observed, c(0.25, 0.75), type = 7, names = FALSE)
    if (breaks[1L] == breaks[2L]) {
      stop("Quartile breaks coincide. Choose another split method.", call. = FALSE)
    }
    lower <- breaks[1L]
    upper <- breaks[2L]
  } else {
    lower <- upper <- switch(
      method,
      median = stats::median(observed),
      cutoff = as.numeric(cutoff),
      detected = 0
    )
  }
  group <- rep(NA_character_, length(value))
  group[value <= lower] <- "Low"
  high <- if (method == "quartiles") value >= upper else value > upper
  group[high] <- "High"
  n_low <- sum(group == "Low", na.rm = TRUE)
  n_high <- sum(group == "High", na.rm = TRUE)
  if (min(n_low, n_high) < 2L) {
    stop("Need at least two fitted samples per group (Low = ", n_low,
         ", High = ", n_high, "). Choose another split method or threshold.",
         call. = FALSE)
  }

  meta$ps_group <- group
  meta$ps_value <- value
  grouping <- list(
    source = if (is.null(gene)) "phenotype" else "gene",
    variable = if (is.null(gene)) phenotype else gene,
    method = method, lower = lower, upper = upper
  )
  if (!is.null(score_method)) grouping$score_method <- score_method
  attr(meta, "ps_grouping") <- grouping
  meta
}

##################################################################
############## Sample alignment and grouping scores ##############
##################################################################

.ps_gb_check_ids <- function(x, label) {
  if (!is.character(x) || !is.null(dim(x)) || !length(x) || anyNA(x) ||
      any(!nzchar(trimws(x))) || anyDuplicated(x)) {
    stop(label, " must be unique, nonempty strings.", call. = FALSE)
  }
}

.ps_gb_genes <- function(gene) {
  if (is.null(gene)) return(NULL)
  if (!is.character(gene) || !length(gene) || !is.null(dim(gene)) || anyNA(gene)) {
    stop("Supply gene IDs as a nonempty character vector or string.", call. = FALSE)
  }
  gene <- gsub("\uff0c", ",", gene, fixed = TRUE)
  gene <- trimws(gsub("[\\h\\v]+", " ", gene, perl = TRUE))
  if (length(gene) == 1L) {
    if (grepl("^,|,$|, *,", gene)) {
      stop("Empty gene ID in comma-separated input.", call. = FALSE)
    }
    gene <- strsplit(gene, "[, ]+")[[1L]]
  } else if (any(grepl("[, ]", gene))) {
    stop("Supply one ID per gene vector element or a single string.",
         call. = FALSE)
  }
  .ps_gb_check_ids(gene, "Requested gene IDs")
  unname(gene)
}

.ps_gb_score_method <- function(gene, score_method) {
  if (length(gene) <= 1L) {
    if (is.null(score_method)) return(NULL)
    stop("Use score_method only with multiple genes.", call. = FALSE)
  }
  if (is.null(score_method)) return("mean_z")
  if (!.ps_cg_is_label(score_method) || !is.null(dim(score_method)) ||
      !score_method %in% c("mean_z", "mean_expression")) {
    stop("Set score_method to 'mean_z' or 'mean_expression'.", call. = FALSE)
  }
  unname(score_method)
}

.ps_gb_metadata <- function(metadata, ids, sample_column) {
  if (!is.data.frame(metadata)) {
    stop("metadata must be a data frame.", call. = FALSE)
  }
  if (anyDuplicated(names(metadata)) ||
      any(c("ps_group", "ps_value") %in% names(metadata))) {
    stop("Use unique metadata columns and reserve ps_group and ps_value.",
         call. = FALSE)
  }
  meta <- as.data.frame(metadata)
  if (is.null(sample_column)) {
    samples <- rownames(meta)
  } else {
    if (!.ps_cg_is_label(sample_column) || !sample_column %in% names(meta)) {
      stop("sample_column must name one metadata column.", call. = FALSE)
    }
    samples <- meta[[sample_column]]
    if (is.factor(samples)) samples <- as.character(samples)
  }
  .ps_gb_check_ids(samples, "Metadata sample IDs")
  missing_ids <- setdiff(ids, samples)
  if (length(missing_ids)) {
    stop("Missing fitted sample IDs in metadata: ",
         paste(missing_ids, collapse = ", "), ".", call. = FALSE)
  }
  meta <- meta[match(ids, samples), , drop = FALSE]
  rownames(meta) <- ids
  meta
}

.ps_gb_expression <- function(fit, gene, ids, score_method) {
  expr <- fit$analysis_expression
  .ps_gb_check_ids(rownames(expr), "Fitted gene IDs")
  .ps_gb_check_ids(colnames(expr), "Expression sample IDs")
  if (!setequal(ids, colnames(expr))) {
    stop("Expression sample IDs must match fitted sample IDs.", call. = FALSE)
  }
  absent <- setdiff(gene, rownames(expr))
  if (length(absent)) {
    stop("Gene IDs absent from fitted expression: ", paste(absent, collapse = ", "),
         ".", call. = FALSE)
  }
  selected <- as.matrix(expr[gene, ids, drop = FALSE])
  .ps_fap_validate_expression(selected, "Selected fitted expression")
  training <- fit[["fit"]]$training_expression
  if (!is.null(training) &&
      (!all(gene %in% rownames(training)) || !all(ids %in% colnames(training)) ||
       !identical(as.numeric(selected), as.numeric(training[gene, ids, drop = FALSE])))) {
    stop("Selected analysis expression differs from training expression.",
         call. = FALSE)
  }
  if (is.null(score_method) || score_method != "mean_z") {
    return(unname(colMeans(selected)))
  }

  z <- scale(t(selected))
  sds <- attr(z, "scaled:scale")
  invalid <- !is.finite(sds) | sds == 0
  if (any(invalid)) {
    stop("Cannot compute mean_z for genes with zero or non-finite variance: ",
         paste(gene[invalid], collapse = ", "), ".", call. = FALSE)
  }
  unname(rowMeans(z))
}

.ps_gb_phenotype <- function(meta, phenotype) {
  if (!.ps_cg_is_label(phenotype) || !phenotype %in% names(meta)) {
    stop("phenotype must name one metadata column.", call. = FALSE)
  }
  x <- meta[[phenotype]]
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x) && is.null(dim(x))) {
    x <- trimws(x)
    x[x %in% c("", "NA")] <- NA_character_
    value <- suppressWarnings(as.numeric(x))
    if (any(is.na(value) & !is.na(x))) {
      stop("Phenotype values must be finite numbers or missing.", call. = FALSE)
    }
    x <- value
  }
  if (!is.numeric(x) || !is.null(dim(x)) || any(is.nan(x) | is.infinite(x))) {
    stop("Phenotype values must be finite numbers or missing.", call. = FALSE)
  }
  as.numeric(x)
}
