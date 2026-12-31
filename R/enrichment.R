##########################################################
############## Gene set enrichment analysis ##############
##########################################################

#' Annotate ranked genes with GSEA
#'
#' Runs preranked gene-set enrichment analysis with a complete ranked gene
#' table. Use `"hallmark"`, `"kegg"`, `"reactome"`, `"go:bp"` (default),
#' `"go:mf"`, `"go:cc"`, a local GMT file, or a named list of genes.
#' The returned table always contains every pathway reported by
#' [fgsea::fgseaMultilevel()]; `top_n` and `direction` affect the plot only.
#'
#' @param gene_stats Either a data frame with one gene identifier and one
#'   numeric rank statistic per row, or a fitted `psobj` when annotating an
#'   Unknown core. GSEA requires a complete tested/ranked table, not a
#'   significance-filtered gene list.
#' @param gene_sets One preset name, a local GMT path, or a non-empty named
#'   gene-set list.
#' @param species Either `"human"` or `"mouse"`. When omitted for a fitted
#'   object, inherits its recorded species when available.
#' @param pathway Required when `gene_stats` is a `psobj`; it must name one
#'   retained Unknown module. Genes are ranked by their NMF loadings across
#'   all discovery genes (Known pathway members and highly variable genes
#'   remaining after exclusions).
#' @param gene_column Gene-identifier column. When `NULL`, checks columns
#'   for the selected ID type before falling back to informative row names.
#' @param rank_column Numeric signed rank-statistic column. When `NULL`,
#'   directional effect columns are checked in this order: `delta`,
#'   `cohens_d`, `d`, `estimate`, `effect`, `effect_size`, `log2FoldChange`,
#'   `avg_log2FC`, `avg_logFC`, `logFC`, `mean_diff`, `median_delta`, `score`,
#'   `signed_statistic`, and `signed_stat`. Generic `statistic` and `stat`
#'   columns are not selected automatically because they may contain an
#'   unsigned Wilcoxon W statistic; a known signed statistic can still be
#'   supplied explicitly.
#' @param top_n Number of pathways shown in the summary plot. For
#'   `direction = "both"`, this is the total number and the function first
#'   balances positive and negative pathways before filling unused places.
#' @param direction Which end of the ranking to show: `"both"`, `"up"`, or
#'   `"down"`. This does not filter the returned result table.
#' @param min_size,max_size Minimum and maximum gene-set size after overlap with
#'   the ranked genes.
#' @param palette Optional colors for `up`, `down`, and `neutral` enrichment.
#'   Supply a named vector for explicit matching or three colors in that
#'   fixed order, including when only one direction is plotted. Categorical
#'   `"color1"`-`"color10"` presets are not valid for directional meaning.
#'   Point size is fixed; significance is shown by opacity and printed FDR.
#' @param seed Integer seed used by the multilevel Monte Carlo procedure. The
#'   caller's random-number state is restored before return.
#' @param gene_id_type `"symbol"` or `"ensembl"` for presets and rank-column
#'   selection. `NULL` inherits a fitted object's recorded ID type, or
#'   defaults to symbols when the ID type was not recorded.
#'
#' @details `pathways` contains the gene sets that meet the size limits after
#'   restricting them to genes with finite ranks. It is returned even if fgsea
#'   fails to test some or all of those sets.
#'   Point size is fixed and opacity describes the reported BH FDR. The plotted
#'   subset and legend do not change the submitted gene-set family or the
#'   returned enrichment table.
#' @return A named list with `plot`, `table`, `ranks`, `pathways`, `status`, and
#'   `parameters`. `table$status` distinguishes estimated rows, rows with a
#'   point estimate but unavailable adjusted P value, and non-evaluable rows;
#'   missing values are retained. The call uses
#'   `fgseaMultilevel(gseaParam = 1)` and records the installed fgsea version
#'   when the call is attempted. `eps` and `nproc` are not set by this wrapper.
#'   Duplicate ranked gene identifiers retain the largest absolute score;
#'   exact absolute-score ties retain the first input row. This policy and the
#'   number removed are recorded in `parameters`.
#'
#' @examples
#' \dontrun{
#' gsea <- ps_gsea(
#'   gene_stats = differential_expression,
#'   gene_sets = "go:bp",
#'   species = "human",
#'   gene_column = "symbol",
#'   rank_column = "log2FoldChange"
#' )
#' gsea$plot
#' gsea$table
#' }
#' @export
ps_gsea <- function(
    gene_stats,
    gene_sets = "go:bp",
    species = "human",
    pathway = NULL,
    gene_column = NULL,
    rank_column = NULL,
    top_n = 10L,
    direction = c("both", "up", "down"),
    min_size = 15L,
    max_size = 500L,
    palette = NULL,
    seed = 1L,
    gene_id_type = NULL
) {
  requested_id <- if (is.null(gene_id_type)) NULL else
    .ps_gs_match_gene_id_type(gene_id_type)
  effective_id <- requested_id %||% "symbol"
  id_basis <- if (is.null(requested_id)) "default_unverified" else "user_declared"
  species_omitted <- missing(species)
  species_basis <- if (species_omitted) "default" else "user_declared"
  species <- .ps_fap_validate_species(species)
  source_context <- list(type = "ranked_gene_table")
  if (inherits(gene_stats, "psobj")) {
    source <- gene_stats$gene_sets_source
    source_id <- source$gene_id_type
    if (!is.null(source_id) && source_id %in% c("symbol", "ensembl") &&
        isTRUE(source$id_type_basis %in% c("msigdbr_column", "user_declared"))) {
      if (!is.null(requested_id) && !identical(requested_id, source_id)) {
        stop("gene_id_type does not match the fitted object's recorded ID type.",
             call. = FALSE)
      }
      effective_id <- source_id
      if (is.null(requested_id)) id_basis <- "fit_provenance"
    } else if (is.null(requested_id)) {
      id_basis <- "default_without_verified_fit_gene_id"
    }
    source_species <- source$species
    if (!is.null(source_species) && source_species %in% c("human", "mouse")) {
      if (species_omitted) {
        species <- source_species
        species_basis <- "fit_provenance"
      } else if (!identical(species, source_species)) {
        stop("species does not match the fitted object's recorded species.",
             call. = FALSE)
      }
    }
    extracted <- .ps_g_rank_unknown_loadings(gene_stats, pathway)
    gene_stats <- extracted$gene_stats
    source_context <- extracted$source_context
    if (is.null(gene_column)) gene_column <- "gene"
    if (is.null(rank_column)) rank_column <- "score"
  } else if (!is.null(pathway)) {
    stop("pathway is used only when gene_stats is a fitted psobj.", call. = FALSE)
  }
  if (!is.data.frame(gene_stats)) {
    stop("gene_stats has the wrong type. Supply a data frame or a fitted psobj.", call. = FALSE)
  }
  if (!nrow(gene_stats)) {
    stop("gene_stats is empty. Supply a table with ranked genes.", call. = FALSE)
  }
  direction <- match.arg(direction)
  if (!is.null(palette)) {
    directions <- c("up", "down", "neutral")
    # Validate all three directions before running enrichment.
    .ps_ph_map_role_colors(directions, palette, default = NULL, semantic_levels = directions)
    grDevices::col2rgb(palette)
  }
  top_n <- .ps_g_gsea_positive_integer(top_n, "top_n")
  min_size <- .ps_g_gsea_positive_integer(min_size, "min_size")
  max_size <- .ps_g_gsea_positive_integer(max_size, "max_size")
  seed <- .ps_g_gsea_integer(seed, "seed")
  if (max_size < min_size) {
    stop("max_size must be greater than or equal to min_size.", call. = FALSE)
  }
  gene_column <- .ps_g_find_gene_column(gene_stats, gene_column, effective_id)
  rank_column <- .ps_g_find_rank_column(gene_stats, rank_column)
  if (!is.null(gene_column) && gene_column == rank_column) {
    stop("Use different columns for gene_column and rank_column.", call. = FALSE)
  }
  rank_values <- gene_stats[[rank_column]]
  if (!is.numeric(rank_values)) {
    stop("rank_column must identify a numeric column: ", rank_column, ".",
         call. = FALSE)
  }
  # An explicit column may itself be named .rownames.
  from_rows <- is.null(gene_column)
  gene_values <- if (from_rows) rownames(gene_stats) else gene_stats[[gene_column]]
  if (!requireNamespace("fgsea", quietly = TRUE)) {
    stop("ps_gsea() requires the suggested package 'fgsea'.", call. = FALSE)
  }

  rank_frame <- data.frame(
    gene = trimws(as.character(gene_values)),
    score = as.numeric(rank_values),
    input_row = seq_len(nrow(gene_stats)),
    stringsAsFactors = FALSE
  )
  finite_row <- !is.na(rank_frame$gene) & nzchar(rank_frame$gene) &
    is.finite(rank_frame$score)
  n_removed_nonfinite <- sum(!finite_row)
  rank_frame <- rank_frame[finite_row, , drop = FALSE]

  # fgsea needs unique genes. Keep the largest absolute statistic and use
  # input order for exact ties.
  duplicate_count <- sum(duplicated(rank_frame$gene))
  rank_frame <- rank_frame[
    order(rank_frame$gene, -abs(rank_frame$score), rank_frame$input_row),
    , drop = FALSE
  ]
  rank_frame <- rank_frame[!duplicated(rank_frame$gene), , drop = FALSE]
  rank_frame <- rank_frame[order(-rank_frame$score, rank_frame$gene), , drop = FALSE]
  ranks <- stats::setNames(rank_frame$score, rank_frame$gene)

  resolved_sets <- .ps_fap_resolve_gene_sets(
    gene_sets, species, effective_id, gene_id_type_declared = !is.null(requested_id),
    gsea = TRUE
  )
  source_parameters <- resolved_sets[setdiff(names(resolved_sets), "value")]
  base_parameters <- list(
    method = "fgseaMultilevel",
    species = species,
    species_basis = species_basis,
    gene_id_type_requested = requested_id %||% NA_character_,
    gene_id_type = effective_id,
    id_type_basis = id_basis,
    gene_column = gene_column %||% ".rownames",
    gene_from_rownames = from_rows,
    rank_column = rank_column,
    top_n = top_n,
    direction = direction,
    min_size = min_size,
    max_size = max_size,
    palette = palette,
    seed = seed,
    n_input_rows = nrow(gene_stats),
    n_removed_missing_or_nonfinite = n_removed_nonfinite,
    n_duplicate_gene_rows_removed = duplicate_count,
    duplicate_gene_policy = "largest_absolute_score_then_first_input_row",
    n_ranked_genes = length(ranks),
    rank_source = source_context,
    gene_set_source = source_parameters
  )

  if (!length(ranks)) {
    return(.ps_g_gsea_not_evaluable(
      ranks = ranks,
      pathways = list(),
      status = "not_evaluable_no_finite_ranks",
      message = "No non-missing gene identifiers with finite rank statistics were available.",
      parameters = base_parameters
    ))
  }
  if (length(unique(unname(ranks))) < 2L) {
    return(.ps_g_gsea_not_evaluable(
      ranks = ranks,
      pathways = list(),
      status = "not_evaluable_constant_ranks",
      message = "GSEA requires a ranked vector with at least two distinct values.",
      parameters = base_parameters
    ))
  }

  pathways_all <- lapply(resolved_sets$value, function(x) {
    unique(x[x %in% names(ranks)])
  })
  pathway_sizes <- lengths(pathways_all)
  keep <- pathway_sizes >= min_size & pathway_sizes <= max_size
  pathways <- pathways_all[keep]
  base_parameters$n_gene_sets_input <- length(pathways_all)
  base_parameters$n_gene_sets_after_overlap_and_size <- length(pathways)
  base_parameters$n_gene_sets_below_min_size <- sum(pathway_sizes < min_size)
  base_parameters$n_gene_sets_above_max_size <- sum(pathway_sizes > max_size)

  if (!length(pathways)) {
    return(.ps_g_gsea_not_evaluable(
      ranks = ranks,
      pathways = pathways,
      status = "not_evaluable_no_pathways_after_overlap",
      message = paste0(
        "No gene set has between ", min_size, " and ", max_size,
        " genes in the ranked list."
      ),
      parameters = base_parameters
    ))
  }

  score_type <- if (all(ranks >= 0)) {
    "pos"
  } else if (all(ranks <= 0)) {
    "neg"
  } else {
    "std"
  }
  base_parameters$score_type <- score_type
  base_parameters$gsea_param <- 1
  base_parameters$fgsea_version <- as.character(utils::packageVersion("fgsea"))

  fgsea_result <- tryCatch(
    .ps_g_gsea_with_seed(seed, fgsea::fgseaMultilevel(
      pathways = pathways,
      stats = ranks,
      minSize = min_size,
      maxSize = max_size,
      scoreType = score_type,
      gseaParam = 1
    )),
    error = function(e) e
  )
  if (inherits(fgsea_result, "error")) {
    base_parameters$error_message <- conditionMessage(fgsea_result)
    return(.ps_g_gsea_not_evaluable(
      ranks = ranks,
      pathways = pathways,
      status = "failed_fgsea",
      message = paste("fgseaMultilevel failed:", conditionMessage(fgsea_result)),
      parameters = base_parameters
    ))
  }

  result_table <- as.data.frame(fgsea_result, stringsAsFactors = FALSE)
  if (!nrow(result_table)) {
    return(.ps_g_gsea_not_evaluable(
      ranks = ranks,
      pathways = pathways,
      status = "not_evaluable_fgsea_returned_no_rows",
      message = "fgseaMultilevel returned no pathway rows.",
      parameters = base_parameters
    ))
  }
  result_table$direction <- ifelse(
    is.na(result_table$NES), NA_character_,
    ifelse(result_table$NES > 0, "up",
           ifelse(result_table$NES < 0, "down", "neutral"))
  )
  result_table$status <- ifelse(
    !is.finite(result_table$NES),
    "not_evaluable",
    ifelse(is.na(result_table$padj), "point_estimate_padj_na", "estimated")
  )
  ord <- order(
    is.na(result_table$padj), result_table$padj,
    -abs(result_table$NES), result_table$pathway,
    na.last = TRUE
  )
  result_table <- result_table[ord, , drop = FALSE]
  rownames(result_table) <- NULL

  plotted_pathways <- .ps_g_select_gsea_pathways(
    result_table, top_n = top_n, direction = direction
  )
  base_parameters$plotted_pathways <- plotted_pathways

  if (!length(plotted_pathways)) {
    return(list(
      plot = .ps_g_gsea_status_plot(
        paste0("No evaluable pathway was available for direction = '", direction, "'.")
      ),
      table = result_table,
      ranks = ranks,
      pathways = pathways,
      status = "not_evaluable_no_pathways_for_requested_direction",
      parameters = base_parameters
    ))
  }

  plot_result <- tryCatch(
    .ps_g_gsea_summary_plot(
      result_table = result_table,
      plotted_pathways = plotted_pathways,
      palette = palette,
      source_context = source_context
    ),
    error = function(e) e
  )
  if (inherits(plot_result, "error")) {
    base_parameters$plot_error_message <- conditionMessage(plot_result)
    return(list(
      plot = .ps_g_gsea_status_plot(
        paste("GSEA results were computed, but the summary plot failed:",
              conditionMessage(plot_result))
      ),
      table = result_table,
      ranks = ranks,
      pathways = pathways,
      status = "ok_table_plot_failed",
      parameters = base_parameters
    ))
  }

  list(
    plot = plot_result,
    table = result_table,
    ranks = ranks,
    pathways = pathways,
    status = "ok",
    parameters = base_parameters
  )
}

##########################################################
############## GSEA inputs, status and seed ##############
##########################################################

.ps_g_rank_unknown_loadings <- function(psobj, pathway) {
  if (!is.character(pathway) || length(pathway) != 1L || is.na(pathway) ||
      !nzchar(pathway)) {
    stop("pathway must name one retained Unknown core.", call. = FALSE)
  }
  fit <- psobj$fit
  if (!is.list(fit$unknown_core) || !pathway %in% names(fit$unknown_core)) {
    stop(
      "pathway must name one retained discovery-derived Unknown core. Available: ",
      paste(names(fit$unknown_core), collapse = ", "), ".", call. = FALSE
    )
  }
  source_map <- fit$unknown_source_map
  required <- c("unknown_core", "source_module", "w_column")
  if (!is.data.frame(source_map) || !all(required %in% names(source_map))) {
    stop(
      "Unknown annotation requires a fitted object with its Unknown-to-NMF source map.",
      call. = FALSE
    )
  }
  row <- source_map[source_map$unknown_core == pathway, , drop = FALSE]
  if (nrow(row) != 1L) {
    stop("The Unknown-to-NMF source map is missing or duplicated for ", pathway,
         ".", call. = FALSE)
  }
  W <- fit$nmf$W
  if ((!is.matrix(W) && !inherits(W, "Matrix")) || is.null(rownames(W)) ||
      is.null(colnames(W)) || !row$w_column %in% colnames(W)) {
    stop("The fitted NMF loading matrix does not contain the mapped Unknown module.",
         call. = FALSE)
  }
  source_sets <- fit$nmf$gene_sets
  if (!is.list(source_sets) || !row$source_module %in% names(source_sets) ||
      !setequal(
        as.character(fit$unknown_core[[pathway]]),
        as.character(source_sets[[row$source_module]])
      )) {
    stop("The retained Unknown core does not match the source NMF module.",
         call. = FALSE)
  }
  score <- as.numeric(W[, row$w_column])
  gene_stats <- data.frame(
    gene = rownames(W), score = score, stringsAsFactors = FALSE
  )
  list(
    gene_stats = gene_stats,
    source_context = list(
      type = "unknown_nmf_loading_rank",
      pathway = pathway,
      source_module = row$source_module,
      w_column = row$w_column,
      n_discovery_genes = nrow(W),
      n_discovery_hvg = if (is.null(fit$hvg_genes)) NA_integer_ else
        length(intersect(fit$hvg_genes, rownames(W))),
      discovery_hvg_record_status = if (is.null(fit$hvg_genes))
        "HVG_RECORD_NOT_AVAILABLE" else "STORED_HVG_AXIS_INTERSECTION"
    )
  )
}

.ps_g_gsea_positive_integer <- function(x, argument) {
  x <- .ps_g_gsea_integer(x, argument)
  if (x < 1L) stop(argument, " must be at least 1.", call. = FALSE)
  x
}

.ps_g_gsea_integer <- function(x, argument) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x != trunc(x)) {
    stop(argument, " must be one finite integer.", call. = FALSE)
  }
  if (x < -.Machine$integer.max || x > .Machine$integer.max) {
    stop(argument, " must be between -2147483647 and 2147483647.", call. = FALSE)
  }
  as.integer(x)
}

.ps_g_find_gene_column <- function(x, requested, gene_id_type = "symbol") {
  if (!is.null(requested)) {
    return(.ps_g_gsea_check_column(x, requested, "gene_column"))
  }
  candidates <- if (identical(gene_id_type, "ensembl")) {
    c("ensembl_gene", "ensembl", "ensembl_gene_id", "gene", "gene_id",
      "Gene", "feature", "feature_id")
  } else {
    c("symbol", "gene", "gene_symbol", "SYMBOL", "Gene", "feature", "feature_id")
  }
  hit <- candidates[candidates %in% names(x)]
  if (length(hit)) return(.ps_g_gsea_check_column(x, hit[[1L]], "gene_column"))
  rn <- rownames(x)
  default_rn <- !is.null(rn) && identical(rn, as.character(seq_len(nrow(x))))
  if (!is.null(rn) && !default_rn && !anyNA(rn) && all(nzchar(rn))) {
    return(NULL)
  }
  stop(
    "Could not identify a gene column. Supply gene_column explicitly.",
    call. = FALSE
  )
}

.ps_g_gsea_check_column <- function(x, column, argument) {
  if (!is.character(column) || !is.null(dim(column)) || length(column) != 1L || is.na(column) ||
      !nzchar(column)) {
    stop(argument, " must be one non-empty column name.", call. = FALSE)
  }
  if (!column %in% names(x)) {
    stop(argument, " was not found in gene_stats: ", column, ".", call. = FALSE)
  }
  if (sum(names(x) %in% column) != 1L)
    stop(argument, " is ambiguous because gene_stats has duplicate columns named ", column, ".", call. = FALSE)
  values <- x[[column]]
  if (!is.atomic(values) || length(values) != nrow(x)) {
    stop(argument, " must contain one value per row.", call. = FALSE)
  }
  column
}

.ps_g_find_rank_column <- function(x, requested) {
  if (!is.null(requested)) {
    return(.ps_g_gsea_check_column(x, requested, "rank_column"))
  }
  candidates <- c(
    "delta", "cohens_d", "d", "estimate", "effect", "effect_size",
    "log2FoldChange", "avg_log2FC", "avg_logFC", "logFC", "mean_diff",
    "median_delta", "score", "signed_statistic", "signed_stat"
  )
  hit <- candidates[candidates %in% names(x)]
  if (length(hit)) return(.ps_g_gsea_check_column(x, hit[[1L]], "rank_column"))
  ambiguous <- intersect(c("statistic", "stat"), names(x))
  if (length(ambiguous)) {
    stop(
      "Could not identify a directional rank statistic. Column(s) ",
      paste(ambiguous, collapse = ", "),
      " are not selected automatically because they may contain an unsigned ",
      "Wilcoxon W statistic; supply rank_column explicitly only when the ",
      "chosen column is known to be signed.",
      call. = FALSE
    )
  }
  stop(
    "Could not identify a directional rank statistic. Supply a signed ",
    "rank_column explicitly.",
    call. = FALSE
  )
}

.ps_g_gsea_not_evaluable <- function(
    ranks, pathways, status, message, parameters
) {
  list(
    plot = .ps_g_gsea_status_plot(message),
    table = .ps_g_gsea_empty_table(),
    ranks = ranks,
    pathways = pathways,
    status = status,
    parameters = parameters
  )
}

.ps_g_gsea_status_plot <- function(message) {
  ggplot2::ggplot() +
    ggplot2::annotate(
      "text", x = 0, y = 0, label = message,
      colour = "#6B7280", size = 3.2
    ) +
    ggplot2::xlim(-1, 1) +
    ggplot2::ylim(-1, 1) +
    ggplot2::theme_void()
}

.ps_g_gsea_empty_table <- function() {
  data.frame(
    pathway = character(),
    pval = numeric(),
    padj = numeric(),
    log2err = numeric(),
    ES = numeric(),
    NES = numeric(),
    size = integer(),
    leadingEdge = I(list()),
    direction = character(),
    status = character(),
    stringsAsFactors = FALSE
  )
}

.ps_g_gsea_with_seed <- function(seed, expression) {
  expression <- substitute(expression)
  global <- globalenv()
  had_seed <- exists(".Random.seed", envir = global, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = global, inherits = FALSE)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = global)
    } else if (exists(".Random.seed", envir = global, inherits = FALSE)) {
      rm(".Random.seed", envir = global)
    }
  }, add = TRUE)
  set.seed(seed)
  eval(expression, envir = parent.frame())
}

####################################################################
############## Pathway selection and enrichment plots ##############
####################################################################

.ps_g_select_gsea_pathways <- function(result_table, top_n, direction) {
  evaluable <- result_table[
    is.finite(result_table$NES) & !is.na(result_table$padj), , drop = FALSE
  ]
  if (direction == "up") {
    return(utils::head(evaluable$pathway[evaluable$NES > 0], top_n))
  }
  if (direction == "down") {
    return(utils::head(evaluable$pathway[evaluable$NES < 0], top_n))
  }
  n_up <- floor(top_n / 2)
  n_down <- top_n - n_up
  selected <- c(
    utils::head(evaluable$pathway[evaluable$NES > 0], n_up),
    utils::head(evaluable$pathway[evaluable$NES < 0], n_down)
  )
  if (length(selected) < top_n) {
    selected <- c(
      selected,
      utils::head(setdiff(evaluable$pathway, selected), top_n - length(selected))
    )
  }
  unique(selected)
}

.ps_g_gsea_summary_plot <- function(result_table, plotted_pathways, palette,
                                  source_context) {
  plot_tab <- result_table[
    match(plotted_pathways, result_table$pathway), , drop = FALSE
  ]
  plot_tab$pathway <- factor(
    plot_tab$pathway, levels = rev(as.character(plot_tab$pathway))
  )
  plot_tab$direction <- factor(
    plot_tab$direction, levels = c("up", "down", "neutral")
  )
  plot_tab$significance <- factor(
    ifelse(
      is.na(plot_tab$padj), "not_evaluable",
      ifelse(plot_tab$padj < 0.05, "significant", "not_significant")
    ),
    levels = c("significant", "not_significant", "not_evaluable")
  )
  plot_tab$fdr_label <- ifelse(is.finite(plot_tab$padj),
    paste0("FDR = ", .ps_ph_format_pvalue(plot_tab$padj)), "")
  span <- diff(range(c(0, plot_tab$NES), na.rm = TRUE))
  if (!is.finite(span) || span <= 0) span <- 1
  offset <- 0.055 * span
  plot_tab$label_x <- plot_tab$NES + ifelse(plot_tab$NES >= 0, offset, -offset)
  plot_tab$label_hjust <- ifelse(plot_tab$NES >= 0, 0, 1)

  default_palette <- c(
    up = "#D23C77", down = "#237D80", neutral = "#8C8C8C"
  )
  semantic_directions <- c("up", "down", "neutral")
  shown_directions <- semantic_directions[
    semantic_directions %in% as.character(plot_tab$direction)
  ]
  pal <- .ps_ph_map_role_colors(
    shown_directions, palette = palette, default = default_palette,
    semantic_levels = semantic_directions
  )
  title <- if (identical(source_context$type, "unknown_nmf_loading_rank")) {
    paste("Functional annotation of", .ps_ph_short_component_names(source_context$pathway))
  } else {
    "Functional annotation of ranked genes"
  }

  p <- ggplot2::ggplot(
    plot_tab, ggplot2::aes(x = .data$NES, y = .data$pathway)
  ) +
    ggplot2::geom_segment(
      ggplot2::aes(
        x = 0, xend = .data$NES, yend = .data$pathway,
        colour = .data$direction, alpha = .data$significance
      ),
      linewidth = .78
    ) +
    ggplot2::geom_point(
      ggplot2::aes(
        colour = .data$direction, alpha = .data$significance
      ),
      size = 2.45
    ) +
    ggplot2::geom_text(
      data = plot_tab,
      ggplot2::aes(
        x = .data$label_x, label = .data$fdr_label,
        hjust = .data$label_hjust
      ),
      colour = "#20242B", size = 2.25, show.legend = FALSE
    ) +
    ggplot2::geom_vline(
      xintercept = 0, linetype = 2, colour = "#8C939D", linewidth = .35
    ) +
    ggplot2::scale_colour_manual(
      values = pal,
      labels = c(up = "Positive NES", down = "Negative NES", neutral = "Zero NES"),
      guide = if (length(shown_directions) > 1L) "legend" else "none") +
    ggplot2::scale_alpha_manual(
      values = c(
        significant = 1, not_significant = .68, not_evaluable = .35
      ),
      labels = c(
        significant = "FDR < 0.05",
        not_significant = "FDR \u2265 0.05",
        not_evaluable = "FDR unavailable"
      )
    ) +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = .52), labels = .ps_ph_format_number
    ) +
    ggplot2::scale_y_discrete(labels = .ps_ph_pathway_labels) +
    ggplot2::labs(
      x = "Normalized enrichment score (NES)", y = NULL,
      colour = NULL, alpha = NULL, title = title
    ) +
    .ps_ph_plot_theme() +
    ggplot2::theme(plot.title.position = "plot", legend.location = "plot")
  attr(p, "ps_data") <- plot_tab
  p
}
