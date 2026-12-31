#################################################
############## Seurat assay layers ##############
#################################################

#' @noRd
.ps_si_require_package <- function(pkg, install = sprintf("install.packages('%s')", pkg)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Missing package '", pkg, "'. Install it with ", install, ".", call. = FALSE)
  }
  invisible(TRUE)
}

#' @noRd
.ps_si_get_assay_matrix <- function(seu, assay) {
  assay_obj <- seu[[assay]]
  layer <- "counts"
  if (inherits(assay_obj, "StdAssay")) {
    layers <- SeuratObject::Layers(assay_obj)
    count_layers <- layers[layers == "counts" | startsWith(layers, "counts.")]
    if (length(count_layers) > 1L) {
      stop("Assay '", assay, "' has multiple raw counts layers: ",
           paste(count_layers, collapse = ", "),
           ". Use SeuratObject::JoinLayers() on the raw-count assay before fitting or projecting.",
           call. = FALSE)
    }
    if (!length(count_layers)) {
      stop("Assay '", assay, "' has no raw counts layer.", call. = FALSE)
    }
    layer <- count_layers[[1L]]
  }
  m <- .ps_si_read_assay_layer(assay_obj, layer)
  if (is.null(m)) {
    stop("Could not read assay '", assay, "' layer '", layer,
         "' as a named gene-by-cell matrix. Check the stored assay layer and its dimensions.",
         call. = FALSE)
  }
  assay_cells <- colnames(assay_obj)
  if (ncol(m) != length(assay_cells) || !setequal(colnames(m), assay_cells)) {
    stop("Raw counts layer '", layer, "' does not cover all cells in assay '", assay,
         "'. Supply complete raw counts for this assay.", call. = FALSE)
  }
  if (!identical(colnames(m), assay_cells)) m <- m[, assay_cells, drop = FALSE]
  m
}

.ps_si_read_assay_layer <- function(assay_obj, layer) {
  valid <- function(m) length(dim(m)) == 2L && !is.null(rownames(m)) && !is.null(colnames(m))
  has_layers <- "LayerData" %in% getNamespaceExports("SeuratObject")
  m <- NULL
  if (has_layers) {
    m <- tryCatch(SeuratObject::LayerData(assay_obj, layer = layer), error = function(e) NULL)
  }
  if (!valid(m)) {
    m <- tryCatch({
      if (has_layers) SeuratObject::GetAssayData(assay_obj, layer = layer)
      else SeuratObject::GetAssayData(assay_obj, slot = layer)
    }, error = function(e) NULL)
  }
  if (valid(m)) m else NULL
}

###################################################################
############## Expression checks and duplicate genes ##############
###################################################################

.ps_raw_count_tolerance <- 1e-8

.ps_fap_validate_expression <- function(x, label = "expression", integer_like = FALSE,
                                    allow_duplicate_genes = FALSE) {
  if (!is.matrix(x) && !inherits(x, "Matrix")) {
    stop(label, " must be a matrix. Put genes in rows and samples or other units in columns.",
         call. = FALSE)
  }
  if (!nrow(x) || !ncol(x))
    stop(label, " is empty. Supply at least one gene and one unit.", call. = FALSE)
  gene_names <- rownames(x)
  unit_names <- colnames(x)
  bad_genes <- if (is.null(gene_names)) nrow(x) else
    sum(is.na(gene_names) | !nzchar(trimws(gene_names)))
  if (bad_genes) {
    stop(label, " has ", bad_genes, " rows without gene names. Name or remove those rows.", call. = FALSE)
  }
  if (is.null(unit_names) || anyNA(unit_names) || any(!nzchar(.ps_iu_trim_id(unit_names)))) {
    stop(label, " has unnamed columns. Name every sample or other unit.", call. = FALSE)
  }
  if (anyDuplicated(unit_names)) {
    stop(label, " has duplicated unit/sample names: ",
         paste(utils::head(unique(unit_names[duplicated(unit_names)]), 5L), collapse = ", "), ".",
         call. = FALSE)
  }
  if (!allow_duplicate_genes && anyDuplicated(gene_names)) {
    counts <- table(gene_names)
    repeated <- counts[counts > 1L]
    example <- utils::head(repeated, 5L)
    stop(label, " has ", length(repeated), " duplicated gene name(s), e.g. ",
         paste0(names(example), " (", as.integer(example), " rows)", collapse = ", "),
         ". In ps_fit_bulk(), set duplicate_genes = 'sum' or 'max_mean' to handle duplicates.", call. = FALSE)
  }
  if (!is.numeric(x) && !inherits(x, "dMatrix")) {
    stop(label, " contains nonnumeric values. Supply a numeric matrix.", call. = FALSE)
  }
  stored <- if (inherits(x, "sparseMatrix")) x@x else as.numeric(x)
  if (any(!is.finite(stored)) || any(stored < 0)) {
    stop(label, " contains negative or non-finite values. Supply finite, non-negative expression.", call. = FALSE)
  }
  if (isTRUE(integer_like) &&
      any(abs(stored - round(stored)) > .ps_raw_count_tolerance)) {
    stop(label, " contains values that are not whole counts. Supply the original raw counts.",
         call. = FALSE)
  }
  x
}

.ps_fap_merge_duplicate_genes <- function(x, rule = c("error", "sum", "max_mean"),
                                     log = TRUE) {
  rule <- match.arg(rule)
  if (rule == "sum" && !isTRUE(log)) {
    stop("duplicate_genes='sum' requires unlogged CPM or TPM. Supply unlogged values and set log=TRUE.", call. = FALSE)
  }
  x <- .ps_fap_check_bulk_expression(x, logged = !isTRUE(log),
                                      allow_duplicate_genes = rule != "error")
  gene_names <- rownames(x)
  unique_genes <- unique(gene_names)
  rows_per_gene <- tabulate(match(gene_names, unique_genes), nbins = length(unique_genes))
  repeated_genes <- unique_genes[rows_per_gene > 1L]
  audit <- data.frame(
    gene = repeated_genes, n_rows = rows_per_gene[rows_per_gene > 1L],
    stringsAsFactors = FALSE
  )

  merged_expression <- x
  if (length(repeated_genes)) {
    gene_index <- match(gene_names, unique_genes)
    if (rule == "sum" && inherits(x, "sparseMatrix")) {
      aggregator <- Matrix::sparseMatrix(
        i = gene_index, j = seq_len(nrow(x)), x = 1,
        dims = c(length(unique_genes), nrow(x))
      )
      merged_expression <- aggregator %*% x
      dimnames(merged_expression) <- list(unique_genes, colnames(x))
    } else if (rule == "sum") {
      merged_expression <- rowsum(as.matrix(x), group = gene_index, reorder = FALSE)
      rownames(merged_expression) <- unique_genes
    } else {
      mean_expression <- if (inherits(x, "Matrix")) Matrix::rowMeans(x) else rowMeans(x)
      selected_rows <- match(unique_genes, gene_names)
      duplicate_rows <- which(rows_per_gene[gene_index] > 1L)
      # The stable sort keeps the first input row when the means tie.
      ranked_rows <- duplicate_rows[order(
        gene_index[duplicate_rows], -mean_expression[duplicate_rows], method = "radix"
      )]
      best_rows <- ranked_rows[!duplicated(gene_index[ranked_rows])]
      selected_rows[gene_index[best_rows]] <- best_rows
      merged_expression <- x[selected_rows, , drop = FALSE]
      audit$kept_input_row <- selected_rows[match(repeated_genes, unique_genes)]
    }
    message("[ps_fit_bulk] duplicate_genes='", rule, "': ", nrow(x), " input rows -> ",
            nrow(merged_expression), " output rows; ", length(repeated_genes), " gene name(s) collapsed")
  } else if (rule == "max_mean") {
    audit$kept_input_row <- integer()
  }

  list(
    expression = merged_expression,
    provenance = list(
      rule = rule, n_input_rows = nrow(x), n_output_rows = nrow(merged_expression),
      n_names_collapsed = length(repeated_genes), table = audit
    )
  )
}

.ps_fap_check_bulk_expression <- function(x, logged = FALSE, allow_duplicate_genes = FALSE) {
  label <- if (isTRUE(logged)) {
    "bulk precomputed log2(CPM/TPM + 1) expression"
  } else "bulk CPM/TPM expression"
  tryCatch(
    .ps_fap_validate_expression(x, label, allow_duplicate_genes = allow_duplicate_genes),
    error = function(e) {
      if (isTRUE(logged) && grepl("non-negative", conditionMessage(e), fixed = TRUE)) {
        stop(
          conditionMessage(e),
          " For negative edgeR or voom logCPM values, supply ",
          "non-negative log2(CPM/TPM + 1) or linear CPM/TPM with log=TRUE.",
          call. = FALSE
        )
      }
      stop(conditionMessage(e), call. = FALSE)
    }
  )
}

.ps_pp_log2 <- function(x) {
  .Call(C_ps_cr_log2, x)
}

.ps_fap_bulk_log2_plus_1 <- function(x) {
  if (inherits(x, "sparseMatrix")) {
    # Triplet entries at one coordinate are additive before the nonlinear transform.
    out <- if (inherits(x, "TsparseMatrix")) methods::as(x, "CsparseMatrix") else x
    out@x <- .ps_pp_log2(out@x + 1)
    return(out)
  }
  out <- x + 1
  if (inherits(out, "Matrix")) {
    out@x <- .ps_pp_log2(out@x)
    return(out)
  }
  .ps_pp_log2(out)
}

########################################################
############## Seurat counts and metadata ##############
########################################################

.ps_fap_get_seurat_counts <- function(seuobj, assay, counts_layer) {
  .ps_si_require_package("Seurat")
  if (!inherits(seuobj, "Seurat")) stop("seuobj must be a Seurat object.", call. = FALSE)
  if (!assay %in% names(seuobj@assays)) {
    stop("assay='", assay, "' not found. Available: ",
         paste(names(seuobj@assays), collapse = ", "), ".", call. = FALSE)
  }
  if (!identical(counts_layer, "counts")) {
    stop("counts_layer must be named 'counts'. Set counts_layer = 'counts'.",
         call. = FALSE)
  }
  if (identical(assay, "SCT") || inherits(seuobj[[assay]], "SCTAssay")) {
    stop("assay='", assay, "' is an SCT corrected/normalized assay. Supply a raw-count assay.",
         call. = FALSE)
  }
  counts <- .ps_si_get_assay_matrix(seuobj, assay)
  if (!inherits(counts, "dgCMatrix")) counts <- Matrix::Matrix(counts, sparse = TRUE)
  counts <- .ps_fap_validate_expression(counts, "raw counts", integer_like = TRUE)
  empty <- colnames(counts)[Matrix::colSums(counts) <= 0]
  if (length(empty)) {
    stop("Raw counts contain a zero-library cell: ", empty[[1L]], ".", call. = FALSE)
  }
  counts
}

.ps_fap_check_metadata_column <- function(meta, column, label) {
  if (!is.character(column) || length(column) != 1L || is.na(column) || !nzchar(column)) {
    stop(label, " must name one metadata column.", call. = FALSE)
  }
  if (!column %in% colnames(meta)) {
    stop(label, "='", column, "' not found. Available: ",
         paste(colnames(meta), collapse = ", "), ".", call. = FALSE)
  }
  value <- .ps_iu_as_id(meta[[column]])
  if (anyNA(value) || any(!nzchar(.ps_iu_trim_id(value)))) {
    stop(label, " contains missing or empty values.", call. = FALSE)
  }
  .ps_iu_check_spelling(value, label)
  value
}
