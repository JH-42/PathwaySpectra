##################################################
############## Guided bulk analysis ##############
##################################################

#' Fit bulk samples together and choose groups for each plot
#'
#' Call without arguments to fit samples or open a saved bulk fit. Each
#' expression column represents one biological sample. Export Excel sheets
#' as CSV before running the analysis.
#'
#' @param expression Path to a CSV or tab-delimited TSV/TXT expression file.
#'   The first column contains gene IDs and all remaining columns are samples.
#'   Omit this argument when using `fit_rds`.
#' @param metadata Path to a CSV or tab-delimited TSV/TXT sample table. With
#'   `fit_rds`, supply new groups here or use `aligned_metadata.csv` beside the fit.
#' @param sample_column Column of unique sample IDs matching the expression headers
#'   or fitted samples. A saved fit can identify the single best matching column.
#' @param group.by Column of group labels in the sample table. A blank field
#'   or unquoted `NA` denotes a missing group. Quote the literal label `"NA"`.
#'   For counts, give every sample selected for fitting a group. Labels
#'   that differ only in leading or trailing whitespace must be corrected
#'   before use. The function never merges them.
#' @param group.2 Reference group label.
#' @param group.1 Comparison group label. Effects are `group.1 - group.2`.
#' @param paired_by Sample-table column identifying pairs. Use NULL for independent
#'   groups. Only complete pairs with one sample per group are analyzed.
#' @param input_type One of "counts", "cpm_tpm" (linear CPM or TPM) or
#'   "log2" (non-negative log2(CPM or TPM + 1)). Confirm the units if any
#'   log2 value exceeds 20 or all linear CPM or TPM values are integers.
#'   Scripts issue a warning and keep the specified units.
#' @param species "human" or "mouse".
#' @param gene_id_type "symbol" or "ensembl".
#' @param gene_sets "hallmark" or "kegg". Scripts can also supply a named
#'   list of gene sets, for example a saved dictionary.
#' @param output_dir A new output directory. By default a time-stamped
#'   directory is created beside the expression file or the saved fit.
#' @param allow_fractional_counts Set TRUE only after confirming that fractional
#'   counts are expected. The interactive workflow requests confirmation.
#' @param language "auto" (default), "en" for English or "zh" for Chinese.
#'   Automatic selection uses Chinese if the current R language or locale
#'   is Chinese. Otherwise it uses English.
#' @param plots One or more plot sets, or `"all"`. For a new fit, use
#'   `character()` to save the fit without choosing two groups or drawing
#'   plots. With `NULL`, scripts with complete inputs produce three basic
#'   plots. The interactive batch checklist recommends `"basic"` and
#'   `"quadrants"`. With fewer than ten retained
#'   samples it recommends `"basic"` and `"observed"`, since alpha requires
#'   positive Activity in at least 10 samples and at least 5% of all included
#'   samples per pathway. With more than 50 fitted Known pathways, both
#'   defaults also include `"ledger"`. Explicit plot choices take precedence.
#' @param pathway Exact Known pathway ID for the sample, gene, single-pathway
#'   Share and condition cost plots. The default is the pathway with the largest
#'   absolute difference in mean Activity. The checklist also offers a choice
#'   from all fitted Known pathways. Canceling that selection
#'   uses the default pathway.
#' @param pptx Save editable PowerPoint slides in addition to PNG and PDF.
#'   The default is TRUE when the optional export package is available.
#'   Both preview save options create `plot.pptx` unless disabled with `pptx = FALSE`
#'   or export is unavailable. Other files are kept if slide export fails.
#' @param fit_rds Path to a saved bulk `ps_result.rds`. Use a trusted file.
#'   Change groups or pairing using samples included in the fit. Omit
#'   expression, input type, species, gene ID type, gene sets and fit_samples.
#' @param fit_samples Optional character vector of sample IDs to fit, in any
#'   order. All samples are selected by default. The expression matrix
#'   determines the sample order.
#' @param sample_test Test for single-pathway Activity, Known Share and member
#'   gene distributions. Choose `"none"`, `"wilcoxon"`, `"welch_t"` or `"limma"`.
#'   The default `NULL` prompts in the dialog and uses `"none"` in scripts.
#'   For unpaired comparisons, missing IDs in a declared patient or donor
#'   column leave the plots descriptive, without P values.
#'   Paired comparisons use signed-rank, paired t or paired limma tests.
#'   Paired plots omit P values if an individual appears in more than one
#'   complete pair or a declared identity column has missing values among
#'   the samples in those pairs.
#' @param sample_fdr Show BH-adjusted q values instead of unadjusted P values
#'   when testing. In single-plot mode these settings preselect a menu option.
#' @param cc_rank_top_n Maximum number of certified programs to show in the
#'   condition cost ranking plot. The default is 8. This does not limit the CSV.
#' @param cc_rank_prefilter By default, compute condition cost for all programs
#'   in scope with an estimable mean Activity difference. Supply a positive
#'   integer to screen by absolute mean Activity difference before computing
#'   condition cost.
#' @param gene One or more retained gene IDs. Use a vector or separate IDs
#'   with commas or spaces. A single gene uses its fitted expression.
#' @param phenotype Continuous sample-table column for [ps_group_bulk()].
#'   For categorical labels use `group.by`, `group.1` and `group.2` instead.
#' @param split_method Split by `"tertiles"` (default), `"median"`, `"quartiles"`,
#'   `"cutoff"` or, for one gene, `"detected"`. See [ps_group_bulk()].
#' @param cutoff Numeric threshold used with `split_method = "cutoff"`.
#' @param score_method For multiple genes, use `"mean_z"` (default) to
#'   standardize each gene across all fitted samples before averaging, or
#'   `"mean_expression"` to average the fitted expression values directly.
#' @param cc_rank_scope Rank Known pathways only (`"known"`, the default) or
#'   rank them together with all retained Unknown modules (`"known_unknown"`).
#'   Background stays in the fit and is never ranked.
#' @param gsea_module A retained Unknown ID or `"all"` for every retained
#'   module. The default selects the module with the highest mean Activity
#'   across both groups, using only complete pairs for paired comparisons.
#' @param gsea_gene_sets Use the gene sets from the fit (`"fitted"`, the
#'   default) or GO Biological Process (`"go:bp"`). The first use of GO BP
#'   may require internet access.
#' @return Invisibly, a list containing the output directory, fitted psobj,
#'   aligned metadata, chosen pathway, plots and `fit_rds` path. A new fit
#'   returns all selected samples. A batch run on a previously saved fit
#'   returns the comparison subset for categorical groups and the full fit
#'   with labeled metadata for derived groups. Interactive batch output
#'   goes to a separate directory beside the fit.
#' @details Supply either `gene` or `phenotype` to compare High minus Low
#'   after fitting all selected samples. For these independent samples, raw
#'   counts use one group for edgeR filtering before TMM normalization.
#'   To keep a previous filtering design, supply its saved fit. Middle and
#'   missing values remain in the fit with zero contrast weight. The file
#'   `grouping.csv` lists values, thresholds and labels for every fitted sample.
#'   Analyze each cohort separately. If a grouping gene belongs to a pathway,
#'   their association may reflect this overlap.
#'
#'   The dialog saves the fit before asking which plots to make.
#'   Draw one plot at a time, select a batch of plots or finish after saving.
#'   In single-plot mode, supplied group and pairing arguments set the first
#'   comparison. Passing `paired_by = NULL` explicitly chooses an unpaired
#'   comparison. A supplied pathway is preselected. Switch groups, pathways or
#'   colors without refitting.
#'   Resize the plot window or enter the width and height in centimeters.
#'   Each saved plot has a PNG, PDF, metadata snapshot and editable `replot.R`.
#'
#'   For distributions, the dialog offers a test and either P or BH q labels.
#'   Independent tests need at least two samples per group. Two complete pairs
#'   give descriptive boxplots only. With at least three pairs, the pathway
#'   plots show within-pair differences. Wilcoxon tests use exact P values
#'   for fewer than 50 observations per group or fewer than 50 pairs when
#'   there are no tied ranks or zero paired differences. Otherwise they use
#'   the normal approximation with continuity correction. For each measure,
#'   BH adjustment covers all estimable Known pathways. Unknown components
#'   form a separate family. For genes it covers all tested members of the
#'   selected pathway, including those outside the displayed top genes.
#'   Gene boxplots rank tested members by increasing P value and break ties
#'   by larger absolute mean differences. Without a test they rank by absolute
#'   mean difference alone. Gene-level limma uses all retained expression
#'   genes to estimate the variance trend.
#'   Single plots with tests include `statistics.csv`. In batch mode one choice
#'   applies to distributions in `"basic"` and `"share"`. Their statistics
#'   tables end in `_statistics.csv`. Lollipop plots stay descriptive.
#'
#'   For raw counts, edgeR filters the selected samples by `group.by` for
#'   categorical labels or as one group when deriving High and Low. Counts
#'   are converted to linear TMM-adjusted CPM before fitting. Only the chosen
#'   groups and, for paired analyses, complete pairs enter the comparison.
#'   Linear CPM/TPM and the converted counts are logged once
#'   during fitting. Prelogged input is used on its supplied scale.
#'   Changing groups after fitting retains the original gene filter.
#'   To filter counts by another column, start a new analysis.
#'
#'   Choose any combination of the following plot sets, for example
#'   `plots = c("basic", "quadrants", "cc")`:
#'
#'   * `"basic"`: Activity differences, sample distribution and member genes.
#'   * `"observed"`: Share and Activity quadrants (delta).
#'   * `"quadrants"`: Share and excess return quadrants (alpha).
#'     If alpha is unavailable, see
#'     the saved table and `output_summary.txt` for the reason.
#'   * `"cc"`: condition cost for one pathway, with gene, sample and
#'     compensation plots.
#'   * `"cc_rank"`: rank programs by certified condition cost. `cc_rank.csv`
#'     lists every program in scope, including failures and programs outside
#'     the optional prefilter. Only certified costs receive a rank.
#'     With `cc_rank_scope = "known_unknown"`, the `role` column identifies
#'     Known pathways and Unknown modules. Both use the same fitted model.
#'     Use `cc_rank_top_n = 5` to display five programs, or add
#'     `cc_rank_prefilter = 20` to compute costs for at most 20 candidates.
#'     These settings affect only `"cc_rank"`, including in `"all"`.
#'   * `"share"`: Known Share differences and the selected pathway's
#'     distribution. `"genes"`: gene differences within the selected pathway.
#'   * `"composition"`, `"unknown"` and `"phenotype"`: composition, Unknown
#'     components and phenotype plots.
#'   * `"gsea"`: annotate Unknown modules by NMF loading with fgsea.
#'     This does not compare groups. The dialog shows CC ranks when
#'     available. For one module, see `unknown_gsea.csv` and
#'     `unknown_gsea_ranks.csv`. With `gsea_module = "all"`, start with
#'     `unknown_gsea_summary.csv`. If `top_term` is `NA`, check
#'     `significant`. A count of 0 means no evaluable term had FDR < 0.05
#'     in that module. `NA` means the count is unavailable. Check `status`
#'     and `output_summary.txt` for details. Results near 0.05 may vary
#'     across R or fgsea versions.
#'   * `"stack"`, `"ledger"` and `"dumbbell"`: stacked bars, grouped bars
#'     and dumbbell plots. They show up to eight pathways ranked by the
#'     mean of the two group means, with equal weight per group.
#'     Each percentage uses the total Activity of all Known pathways.
#'     Use `"share"` to rank differences instead.
#'   * `"correlation"` and `"ecdf"`: Pearson correlations of Known pathway
#'     Activity across both groups. The heatmap shows up to eight eligible
#'     pathways with the largest absolute differences in mean Activity.
#'     The cumulative distribution uses all finite absolute correlations.
#'     Both CSV files include all pairs of retained pathways. Each filter
#'     table lists every Known pathway and the reason for any exclusion.
#'
#'   With paired samples, quadrants are available only in batch mode. They
#'   include only complete pairs and compare the two groups without adjusting
#'   for pairing. Condition cost
#'   compares group means across complete pairs.
#'   Correlations are descriptive. PNG files use 600 dpi. For batch plots with
#'   explicit selections or dialogs, `output_summary.txt` lists selections, output files
#'   and any skipped plots. A failed slide export does not discard other files.
#'
#'   A new analysis saves `ps_result.rds` and prints its path. To replot,
#'   open that file from the first dialog or use
#'   `ps_quick_bulk(fit_rds = "ps_result.rds", group.by = "group", group.1 = "d0", group.2 = "d0.5")`.
#'   This example reverses the comparison in the mouse example below. It
#'   assumes the previous sample table is next to the fit.
#'
#'   New fits save Activity, Known Share, the aligned sample table,
#'   preprocessing records, `gene_sets_used.rds` and `run_record.R`.
#'   Batch plotting from a fit keeps preprocessing and the fit fixed.
#'   It writes to a new `PS_plots_*` directory without copying
#'   the fit. Its replay script uses the original RDS and the new directory's
#'   `aligned_metadata.csv` snapshot. Keep both files for replay.
#'   The script saves the selected interface language. The language controls
#'   prompts and messages. Saved data and plot labels keep their usual format.
#'   The native file chooser uses system controls. In environments without
#'   graphical dialogs or Tcl/Tk, interactive choices can use console prompts.
#' @seealso [ps_fit_bulk()], [ps_pathway_plot()], [ps_gene_plot()]
#' @examples
#' # Download the eight-sample mouse LPS excerpt and run it without dialogs.
#' # The excerpt contains raw counts and a small Hallmark dictionary.
#' if (interactive() && requireNamespace("edgeR", quietly = TRUE)) {
#'   archive <- tempfile(fileext = ".zip")
#'   inputs <- tempfile("pathwayspectra-lps-")
#'   utils::download.file(
#'     "https://jh-42.github.io/PathwaySpectra/data/lps-help.zip",
#'     archive, mode = "wb"
#'   )
#'   utils::unzip(archive, exdir = inputs)
#'   result <- ps_quick_bulk(
#'     expression = file.path(inputs, "expression.csv"),
#'     metadata = file.path(inputs, "metadata.csv"),
#'     sample_column = "sample_id",
#'     group.by = "group",
#'     group.2 = "d0",
#'     group.1 = "d0.5",
#'     paired_by = NULL,
#'     input_type = "counts",
#'     species = "mouse",
#'     gene_id_type = "symbol",
#'     gene_sets = readRDS(file.path(inputs, "gene_sets.rds")),
#'     output_dir = tempfile("pathwayspectra-lps-", tmpdir = tempdir()),
#'     allow_fractional_counts = FALSE,
#'     language = "en"
#'   )
#'   list(pathway = result$pathway, files = list.files(result$output_dir))
#' }
#' @export
ps_quick_bulk <- function(expression = NULL, metadata = NULL, sample_column = NULL,
                          group.by = NULL, group.2 = NULL, group.1 = NULL,
                          paired_by = NULL, input_type = NULL, species = NULL,
                          gene_id_type = NULL, gene_sets = NULL, output_dir = NULL,
                          allow_fractional_counts = FALSE, language = "auto",
                          plots = NULL, pathway = NULL, pptx = NULL, fit_rds = NULL,
                          fit_samples = NULL, sample_test = NULL, sample_fdr = FALSE,
                          cc_rank_top_n = 8L, cc_rank_prefilter = NULL,
                          gene = NULL, phenotype = NULL,
                          split_method = "tertiles", cutoff = NULL, score_method = NULL,
                          cc_rank_scope = c("known", "known_unknown"),
                          gsea_module = NULL, gsea_gene_sets = "fitted") {
  language <- .ps_qb_language(language)
  tr <- .ps_qb_text(language)
  gene <- .ps_gb_genes(gene)
  score_method <- .ps_gb_score_method(gene, score_method)
  derived <- !is.null(gene) || !is.null(phenotype)
  if (derived && (!is.null(group.by) || !is.null(group.1) || !is.null(group.2) ||
                  !is.null(paired_by) || (!is.null(gene) && !is.null(phenotype)))) {
    stop("Use gene or phenotype alone for an independent High vs Low comparison.",
         call. = FALSE)
  }
  if (!derived && (!missing(split_method) || !is.null(cutoff))) {
    stop("Supply gene or phenotype when specifying a split.", call. = FALSE)
  }
  scopes <- c("known", "known_unknown")
  if (missing(cc_rank_scope)) cc_rank_scope <- scopes[1L]
  .ps_qb_check_choice(cc_rank_scope, scopes, "cc_rank_scope", tr)
  .ps_qb_check_choice(gsea_gene_sets, c("fitted", "go:bp"), "gsea_gene_sets", tr)
  if (any(plots %in% c("cc_rank", "all"))) {
    .ps_qb_check_cc_limits(cc_rank_top_n, cc_rank_prefilter)
  }
  ask_test <- is.null(sample_test)
  if (ask_test) sample_test <- "none"
  .ps_qb_check_choice(sample_test, c("none", "wilcoxon", "welch_t", "limma"), "sample_test", tr)
  if (!is.logical(sample_fdr) || length(sample_fdr) != 1L || is.na(sample_fdr)) {
    stop(tr("choice_invalid", "sample_fdr", "TRUE, FALSE"), call. = FALSE)
  }
  open_fit <- FALSE
  if (interactive() && is.null(expression) && is.null(fit_rds)) {
    mode <- .ps_qb_select_value(tr, "mode_title", c("new_fit", "open_fit"), "new_fit")
    open_fit <- mode == "open_fit"
  }
  reuse <- open_fit || !is.null(fit_rds)
  fit_only <- !reuse && identical(plots, character())
  .ps_qb_check_pptx(pptx, tr)
  if (!is.null(plots) && !fit_only) {
    .ps_qb_validate_plots(plots, names(.ps_qb_choices(language)), tr)
  }
  if (reuse) {
    fit_inputs <- list(expression = expression, input_type = input_type, species = species,
                       gene_id_type = gene_id_type, gene_sets = gene_sets,
                       fit_samples = fit_samples)
    conflicts <- names(fit_inputs)[!vapply(fit_inputs, is.null, logical(1L))]
    if (!identical(allow_fractional_counts, FALSE)) {
      conflicts <- c(conflicts, "allow_fractional_counts")
    }
    if (length(conflicts)) {
      stop(tr("fit_conflict", paste(conflicts, collapse = ", ")), call. = FALSE)
    }
    saved <- .ps_qb_input_file(fit_rds, "fit_title", tr, open_fit, function(path) {
      .ps_qb_load_fit(path, tr)
    })
    psobj <- saved$data
    fit_rds <- saved$path
    sample_ids <- rownames(psobj$analysis_activity)
    .ps_qb_progress(tr("fit_samples", length(sample_ids)))
    metadata <- .ps_qb_saved_metadata(
      fit_rds, metadata, tr,
      ask = interactive() && !derived && (is.null(group.by) || is.null(group.1) || is.null(group.2))
    )
    mandatory <- list(metadata = metadata, group.by = group.by, group.2 = group.2,
                      group.1 = group.1)
  } else {
    mandatory <- list(expression = expression, metadata = metadata,
                      sample_column = sample_column, group.by = group.by,
                      group.2 = group.2, group.1 = group.1,
                      input_type = input_type, species = species,
                      gene_id_type = gene_id_type, gene_sets = gene_sets)
  }
  if (fit_only) mandatory[c("group.1", "group.2")] <- NULL
  if (derived) mandatory[c("group.by", "group.1", "group.2")] <- NULL
  pending <- names(mandatory)[vapply(mandatory, is.null, logical(1L))]
  use_dialogs <- length(pending) > 0L
  if (use_dialogs && !interactive()) {
    stop(tr("missing_args", paste(pending, collapse = ", ")), call. = FALSE)
  }

  split_args <- NULL
  if (derived) {
    split_args <- list(gene = gene, phenotype = phenotype, split_method = split_method,
                       cutoff = cutoff)
    if (!is.null(score_method)) split_args$score_method <- score_method
  }
  ask_samples <- use_dialogs && !reuse && is.null(fit_samples)
  excluded <- character()
  ask_fractional <- use_dialogs && missing(allow_fractional_counts)
  ask_units <- is.null(input_type)
  prepared <- NULL
  contrast <- NULL
  repeat {
    if (!reuse) {
      matrix_file <- .ps_qb_input_file(expression, "expression_title", tr, use_dialogs, function(path) {
        data <- .ps_qb_read_table(path, "expression", tr, language)
        if (ncol(data) < 2L) stop(tr("expression_columns"), call. = FALSE)
        .ps_qb_validate_ids(data[[1L]], "gene_ids", tr)
        .ps_qb_validate_ids(names(data)[-1L], "expression_headers", tr)
        data
      })
      expression <- matrix_file$path
      sample_ids <- names(matrix_file$data)[-1L]
    }
    samples <- .ps_qb_sample_table(metadata, sample_column, sample_ids, reuse,
                                   tr, language, use_dialogs)
    metadata <- samples$path
    sample_column <- samples$column
    if (isTRUE(samples$replace_expression)) {
      expression <- NULL
      next
    }
    metadata_table <- samples$data

    # Resolve the grouping source before selecting samples for the fit.
    if (!derived && is.null(group.by) && !fit_only) {
      request <- .ps_qb_group_request(metadata_table, sample_column, tr)
      group.by <- request$group.by
      derived <- is.null(group.by)
      if (derived) split_args <- request[setdiff(names(request), "group.by")]
    }
    if (derived && (!is.null(group.1) || !is.null(group.2) || !is.null(paired_by))) {
      stop("Use independent samples for automatic High vs Low comparisons.", call. = FALSE)
    }
    if (!reuse && !derived) {
      group_columns <- setdiff(names(metadata_table), sample_column)
      if (is.null(group.by)) group.by <- .ps_qb_select(tr, "group_title", group_columns)
      group.by <- tryCatch({
        .ps_qb_check_choice(group.by, group_columns, "group.by", tr)
        group.by
      }, ps_choice_error = function(e) {
        .ps_qb_retry(e, tr, "retry_group", use_dialogs && length(group_columns) > 0L)
        .ps_qb_select(tr, "group_title", group_columns)
      })
    }

    if (ask_samples) {
      fit_samples <- .ps_qb_fit_samples(metadata_table, group.by, tr, excluded)
      excluded <- setdiff(union(excluded, sample_ids), fit_samples)
    }
    scope <- .ps_qb_sample_scope(
      metadata_table, sample_ids, fit_samples, group.by, reuse, use_dialogs, tr
    )
    sample_ids <- scope$ids
    metadata_table <- scope$metadata

    # Fully specified scripts can validate the comparison before fitting.
    if (!use_dialogs && !fit_only && !derived) {
      contrast <- .ps_qb_contrast(metadata_table, sample_column, group.by, tr,
                                  group.2, group.1, paired_by, ask_pair = FALSE,
                                  fitted_ids = sample_ids)
    }
    if (!is.null(split_args$phenotype)) {
      traits <- metadata_table[rownames(metadata_table) %in% sample_ids, , drop = FALSE]
      split_args$phenotype <- .ps_qb_trait_column(
        traits, sample_column, split_args$phenotype, tr, use_dialogs
      )
    }
    if (reuse) break
    expression_data <- tryCatch(
      .ps_qb_expression_matrix(matrix_file$data, matrix_file$data[[1L]], sample_ids, tr),
      error = identity
    )
    matrix_file <- NULL
    if (inherits(expression_data, "error")) {
      .ps_qb_retry(expression_data, tr, "retry_input", use_dialogs)
      expression <- NULL
      next
    }
    units <- .ps_qb_units(
      expression_data, if (ask_units) NULL else input_type,
      if (ask_fractional) FALSE else allow_fractional_counts, tr, use_dialogs, ask_fractional
    )
    input_type <- units$input_type
    allow_fractional_counts <- units$allow

    species_options <- c("human", "mouse")
    if (is.null(species)) species <- .ps_qb_select_value(tr, "species_title", species_options)
    .ps_qb_check_choice(species, species_options, "species", tr)
    id_options <- c("symbol", "ensembl")
    if (is.null(gene_id_type)) gene_id_type <- .ps_qb_select_value(tr, "id_title", id_options)
    .ps_qb_check_choice(gene_id_type, id_options, "gene_id_type", tr)
    presets <- c("hallmark", "kegg")
    if (is.null(gene_sets)) {
      gene_sets <- .ps_qb_select_value(tr, "sets_title", presets, "hallmark")
    }
    if (!is.list(gene_sets)) {
      .ps_qb_check_choice(gene_sets, presets, "gene_sets", tr)
    }

    fit_dir <- .ps_qb_output_path(expression, output_dir, tr)
    design <- .ps_qb_prepare_design(
      expression_data, input_type, metadata_table, sample_column, group.by, split_args, tr, use_dialogs
    )
    prepared <- design$prepared
    group.by <- design$group.by
    split_args <- design$split_args
    derived <- !is.null(split_args)
    fit_options <- list(
      expression = expression, metadata = metadata, sample_column = sample_column,
      group.by = group.by, fit_samples = sample_ids, input_type = input_type,
      species = species, gene_id_type = gene_id_type,
      allow_fractional_counts = allow_fractional_counts, language = language
    )
    check_pathway <- NULL
    if (!fit_only && !is.null(pathway)) {
      check_pathway <- function(ids) .ps_qb_check_choice(pathway, ids, "pathway", tr)
    }
    fitted <- .ps_qb_fit_with_ids(
      prepared$expression, gene_sets, fit_options, check_pathway, tr, use_dialogs
    )
    psobj <- fitted$fit
    fit_options <- fitted$options
    if (!inherits(psobj, "error")) {
      output_dir <- fit_dir
      fit_rds <- file.path(output_dir, "ps_result.rds")
      break
    }
    reason <- conditionMessage(psobj)
    if (language == "zh" && !inherits(psobj, "ps_choice_error")) {
      psobj$message <- tr("fit_failed", reason)
    }
    if (!startsWith(reason, "No genes remain for Background_noncore ")) stop(psobj)
    .ps_qb_retry(psobj, tr, "retry_fit", use_dialogs, paste(tr("background_needed"), reason, sep = "\n"))
    species <- fit_options$species
    gene_id_type <- fit_options$gene_id_type
    expression <- NULL
  }
  if (!reuse && input_type == "counts") {
    # NA means one filtering group. Older fits have no record of this choice.
    psobj$provenance$count_filter_group <- if (is.null(group.by)) NA_character_ else group.by
  }
  if (!reuse && !is.null(psobj$gene_sets_source$nmf_exclusion_note)) {
    note <- if (language == "zh") {
      "\u9ed8\u8ba4\u7684 MT-\u3001RPL \u548c RPS \u524d\u7f00\u8fc7\u6ee4\u4e0d\u9002\u7528\u4e8e Ensembl \u57fa\u56e0 ID\u3002"
    } else psobj$gene_sets_source$nmf_exclusion_note
    message(note)
  }

  original_meta <- metadata_table
  split_error <- NULL
  if (derived && !fit_only) {
    # Validate the split before recording it. Confirmation still follows the save.
    split <- tryCatch(
      .ps_qb_resolve_split(psobj, original_meta, sample_column, split_args, tr, use_dialogs, reuse),
      error = identity
    )
    if (inherits(split, "error")) {
      split_error <- split
    } else {
      group.by <- split$group.by
      split_args <- split$args
      derived <- is.null(group.by)
    }
  }
  if (derived && !reuse) fit_options <- c(fit_options, split_args)
  if (derived && fit_only) {
    metadata_table <- .ps_qb_split_fit(psobj, original_meta, split_args, tr, FALSE)
  }

  # Save all fitted samples before a dialog can be cancelled or a plot fails.
  if (!reuse && (use_dialogs || fit_only)) {
    fit_options$plots <- character()
    fit_note <- tr("fit_saved", fit_rds)
    .ps_qb_write_output(output_dir, psobj, metadata_table, prepared, list(), fit_options,
                        tr, message, character, FALSE, fit_note, split_error)
    .ps_qb_progress(fit_note)
    .ps_qb_progress(tr("genes_summary", sum(prepared$filter$kept), nrow(psobj$analysis_expression)))
    metadata <- file.path(output_dir, "aligned_metadata.csv")
    output_dir <- NULL
    prepared <- NULL
  }

  if (derived && !fit_only) {
    if (!is.null(split_error)) stop(split_error)
    metadata_table <- split$metadata
    .ps_qb_show_split(metadata_table, tr, use_dialogs)
    group.by <- "ps_group"
    group.1 <- "High"
    group.2 <- "Low"
    if (!reuse && use_dialogs) {
      utils::write.csv(.ps_qb_split_table(metadata_table),
                       file.path(dirname(fit_rds), "grouping.csv"),
                       row.names = FALSE, fileEncoding = "UTF-8")
    }
  }
  mode <- if (fit_only) "finish" else "batch"
  ask_plots <- use_dialogs && is.null(plots)
  if (ask_plots) {
    mode <- .ps_qb_select_value(tr, "plot_mode", c("single", "batch", "finish"), "single")
  }
  if (mode == "single") {
    .ps_qb_single(
      psobj, metadata_table, sample_column, group.by, fit_rds, tr, language,
      sample_test, sample_fdr, group.2 = group.2, group.1 = group.1,
      paired_by = paired_by, ask_pair = !derived && missing(paired_by), pathway = pathway,
      original_meta = original_meta, pptx = pptx
    )
  }
  if (mode != "batch") {
    return(invisible(list(output_dir = dirname(fit_rds), psobj = psobj, metadata = metadata_table,
                          pathway = NULL, plots = list(), fit_rds = fit_rds)))
  }

  ask_pair <- !derived && missing(paired_by)
  while (is.null(contrast)) {
    choice <- tryCatch(
      .ps_qb_contrast(metadata_table, sample_column, group.by, tr,
                      group.2, group.1, paired_by, ask_pair),
      error = identity
    )
    if (!inherits(choice, "error")) {
      contrast <- choice
      break
    }
    .ps_qb_retry(choice, tr, "retry_compare", use_dialogs)
    metadata_table <- original_meta
    group.by <- group.2 <- group.1 <- paired_by <- NULL
    derived <- FALSE
    ask_pair <- TRUE
  }
  group.by <- contrast$group.by
  group.1 <- contrast$group.1
  group.2 <- contrast$group.2
  paired_by <- contrast$paired_by
  contrast_metadata <- contrast$metadata
  if (is.null(prepared)) {
    contrast_metadata <- .ps_qb_reuse_metadata(contrast_metadata, sample_column, sample_ids, tr)
    output_dir <- .ps_qb_output_path(fit_rds, output_dir, tr, prefix = "PS_plots_")
    fit_options <- list(fit_rds = fit_rds, metadata = file.path(output_dir, "aligned_metadata.csv"),
                        sample_column = sample_column, group.by = group.by, language = language)
  }
  plot_fit <- .ps_qb_subset_fit(psobj, rownames(contrast_metadata), tr)
  rerun_options <- c(fit_options, list(group.2 = group.2, group.1 = group.1,
                                        paired_by = paired_by, output_dir = NULL))
  rerun_options$group.by <- group.by
  summary_file <- reuse || use_dialogs || !is.null(plots) || !is.null(pathway) || !is.null(pptx)
  known <- colnames(ps_known_coefficient_share(plot_fit))
  selection <- .ps_qb_plot_options(
    plots, pathway, pptx, use_dialogs, !is.null(paired_by), language, tr,
    n_samples = nrow(contrast_metadata), n_known = length(known)
  )
  if ("cc_rank" %in% selection$plots) {
    if (ask_plots) {
      .ps_qb_check_cc_limits(cc_rank_top_n, cc_rank_prefilter)
      cc_rank_scope <- .ps_qb_select_value(tr, "cc_scope_title", scopes, cc_rank_scope)
      limits <- .ps_qb_cc_options(cc_rank_top_n, cc_rank_prefilter, language, tr)
      cc_rank_top_n <- limits$top_n
      cc_rank_prefilter <- limits$prefilter
    }
    rerun_options$cc_rank_scope <- unname(cc_rank_scope)
    rerun_options$cc_rank_top_n <- cc_rank_top_n
    rerun_options["cc_rank_prefilter"] <- list(cc_rank_prefilter)
  }
  gsea_ids <- NULL
  if ("gsea" %in% selection$plots) {
    gsea_ids <- .ps_qb_gsea_ids(plot_fit, gsea_module, tr)
    if (ask_plots && missing(gsea_gene_sets)) gsea_gene_sets <- NULL
    if (!ask_plots) gsea_ids <- utils::head(gsea_ids, 1L)
  }
  notes <- character()
  report <- function(text) {
    text <- setdiff(text, notes)
    if (!length(text)) return(invisible(NULL))
    notes <<- c(notes, text)
    message(paste(text, collapse = "\n"))
  }
  skipped <- character()
  report_skip <- function(text) {
    skipped <<- union(skipped, text)
    report(text)
  }
  report(.ps_qb_filter_note(psobj, group.by, derived, tr))
  if (any(selection$plots %in% c("basic", "share"))) {
    stats <- .ps_qb_sample_test(tr, !is.null(paired_by), plot_fit, contrast_metadata,
                                sample_test, sample_fdr, ask = use_dialogs && ask_test,
                                report = report, contrast = contrast)
    rerun_options$sample_test <- stats$test
    rerun_options$sample_fdr <- stats$fdr
  }
  if (!is.null(paired_by) &&
      any(selection$plots %in% c("quadrants", "observed", "cc", "cc_rank"))) {
    report(tr("pair_plots"))
  }
  if (isTRUE(selection$pptx) && !requireNamespace("export", quietly = TRUE)) {
    report_skip(tr("no_export"))
    selection$pptx <- FALSE
  } else if (is.null(pptx) && !selection$pptx && !use_dialogs) {
    message(tr("export_optional"))
  }

  .ps_qb_progress(tr("rendering"))
  effects <- .ps_qb_attempt("pathway_effects", tr, report_skip, ps_pathway_plot(
    plot_fit, contrast_metadata, group.by = group.by,
    group.2 = group.2, group.1 = group.1, paired_by = paired_by,
    diff_stat = "mean", test = "none", top_n = 8
  ))
  displayed <- attr(effects, "ps_plot_data", exact = TRUE)
  auto_pathway <- is.null(pathway)
  if (auto_pathway) {
    pathway <- as.character(displayed$pathway[1L])
    if (!length(pathway) || !pathway %in% known) pathway <- known[1L]
  }
  if (auto_pathway && selection$pick) {
    choice <- .ps_qb_select(tr, "pathway_title", sort(known), pathway, allow_cancel = TRUE)
    if (length(choice)) pathway <- choice else report(tr("pathway_default", pathway))
  }
  .ps_qb_check_choice(pathway, known, "pathway", tr)
  rerun_options$plots <- selection$plots
  rerun_options$pathway <- pathway
  rerun_options$pptx <- selection$pptx

  full_fit <- if (derived) psobj else plot_fit
  full_meta <- if (derived) metadata_table else contrast_metadata
  output <- .ps_qb_render_plots(
    plot_fit, contrast_metadata, effects, rerun_options, tr, report,
    full_fit = full_fit, full_meta = full_meta, gsea_ids = gsea_ids,
    gsea_gene_sets = gsea_gene_sets, report_skip = report_skip
  )
  rerun_options$gsea_module <- output$gsea_module
  rerun_options$gsea_gene_sets <- output$gsea_gene_sets
  if (length(gsea_ids) && is.null(output$gsea_module)) {
    rerun_options$plots <- setdiff(rerun_options$plots, "gsea")
  }
  if (derived) {
    # Replay the split on the full cohort, including middle and missing samples.
    rerun_options[c("group.by", "group.1", "group.2")] <- NULL
    rerun_options[names(split_args)] <- split_args
  }
  if (is.null(prepared)) {
    fit_note <- tr("fit_used", fit_rds, metadata)
    saved_fit <- full_fit
    saved_metadata <- full_meta
  } else {
    fit_note <- tr("fit_saved", fit_rds)
    saved_fit <- psobj
    saved_metadata <- metadata_table
  }
  .ps_qb_write_output(output_dir, saved_fit, saved_metadata, prepared, output, rerun_options,
                      tr, report_skip, function() notes, summary_file, fit_note)
  if (ask_plots && length(skipped)) {
    summary <- c(utils::head(skipped, 3L), tr("results", output_dir), "output_summary.txt")
    .ps_qb_prompt(tr, paste(summary, collapse = "\n"))
  }
  .ps_qb_progress(fit_note)
  .ps_qb_progress(tr("results", output_dir))
  n_ref <- sum(contrast_metadata[[group.by]] == group.2)
  n_cmp <- sum(contrast_metadata[[group.by]] == group.1)
  .ps_qb_progress(tr("comparison_summary", group.1, group.2, group.2, n_ref, group.1, n_cmp),
                  if (!is.null(paired_by)) tr("pair_summary", n_ref))
  if (!is.null(prepared)) {
    .ps_qb_progress(tr("genes_summary", sum(prepared$filter$kept), nrow(psobj$analysis_expression)))
  }
  .ps_qb_progress(tr("rerun"))
  if (reuse && !derived) {
    psobj <- plot_fit
    metadata_table <- contrast_metadata
  }
  invisible(list(output_dir = output_dir, psobj = psobj, metadata = metadata_table,
                 pathway = pathway, plots = output$plots, fit_rds = fit_rds))
}

.ps_qb_progress <- function(...) {
  message(...)
  if (interactive()) utils::flush.console()
}

###########################################################
############## Correcting dialog selections ###############
###########################################################

.ps_qb_group_error <- function(e, tr, echo = FALSE, prefix = NULL) {
  if (!is.null(e$split_key)) e$message <- do.call(tr, c(list(e$split_key), e$values))
  if (!is.null(e$missing_ids)) {
    e <- .ps_qb_id_error(.ps_qb_id_text(tr, e$missing_key, e$missing_ids))
  }
  if (!is.null(e$dialog)) {
    .ps_qb_progress(.ps_qb_console_text(paste(c(prefix, e$console), collapse = "\n")))
    return(paste(c(prefix, e$dialog, tr("ids_console")), collapse = "\n"))
  }
  reason <- paste(c(prefix, conditionMessage(e)), collapse = "\n")
  if (echo) .ps_qb_progress(reason)
  reason
}

.ps_qb_retry <- function(e, tr, key, ask, reason = .ps_qb_group_error(e, tr)) {
  if (!ask || conditionMessage(e) %in% c(tr("cancelled"), tr("file_cancelled"))) stop(e)
  force(reason)
  if (!.ps_qb_prompt(tr, paste(reason, tr(key), sep = "\n\n"), retry = TRUE)) stop(e)
}

.ps_qb_input_file <- function(path, title, tr, ask, read) {
  repeat {
    if (is.null(path)) path <- .ps_qb_choose_file(tr, title)
    data <- tryCatch(read(path), error = identity)
    if (!inherits(data, "error")) {
      return(list(path = normalizePath(path, winslash = "/", mustWork = TRUE), data = data))
    }
    .ps_qb_retry(data, tr, "retry_input", ask)
    path <- NULL
  }
}

.ps_qb_sample_table <- function(path, column, ids, reuse, tr, language, ask) {
  read <- function(file) {
    meta <- .ps_qb_read_table(file, "metadata", tr, language)
    .ps_qb_validate_ids(names(meta), "metadata_headers", tr)
    meta
  }
  file <- .ps_qb_input_file(path, "metadata_title", tr, ask, read)
  repeat {
    meta <- file$data
    if (is.null(column)) column <- .ps_qb_sample_column(meta, ids, reuse, tr)
    aligned <- tryCatch({
      .ps_qb_check_choice(column, names(meta), "sample_column", tr)
      table <- .ps_qb_metadata_na(meta, file$path, column, tr)
      table <- .ps_qb_align_metadata(table, column, ids, tr, reuse)
      if (ask && reuse && !any(ids %in% rownames(table))) {
        .ps_qb_stop_ids(.ps_qb_id_text(tr, "fit_unknown_ids", rownames(table)))
      }
      table
    }, error = identity)
    if (!inherits(aligned, "error")) {
      return(list(path = file$path, column = column, data = aligned))
    }
    if (!ask) stop(aligned)
    # Keep the file when another column can identify the samples.
    matches <- function(x) {
      valid <- !anyNA(x) && !anyDuplicated(x) && all(nzchar(trimws(x)))
      valid && if (reuse) any(ids %in% x) else setequal(ids, x)
    }
    alternatives <- setdiff(names(meta), column)
    if (any(vapply(meta[alternatives], matches, logical(1)))) {
      .ps_qb_retry(aligned, tr, "retry_column", ask)
      column <- .ps_qb_select(tr, "sample_title", names(meta))
    } else {
      .ps_qb_retry(aligned, tr, "retry_input", ask)
      if (!reuse && startsWith(conditionMessage(aligned), tr("missing_sample"))) {
        choices <- c("metadata_title", "expression_title")
        if (.ps_qb_select_value(tr, "missing_sample", choices) == "expression_title") {
          return(list(path = file$path, column = column, replace_expression = TRUE))
        }
      }
      file <- .ps_qb_input_file(NULL, "metadata_title", tr, ask, read)
      column <- NULL
    }
  }
}

###########################################################
############## Sample selection and grouping ##############
###########################################################

.ps_qb_sample_scope <- function(meta, ids, fit_samples, group.by, reuse, use_dialogs, tr) {
  if (!reuse) {
    ids <- .ps_qb_fit_ids(ids, fit_samples, tr, use_dialogs)
    return(list(ids = ids, metadata = meta[ids, , drop = FALSE]))
  }

  # Limit the group picker to available samples, but keep all fitted IDs for validation.
  if (use_dialogs) {
    unfitted <- setdiff(rownames(meta), ids)
    if (length(unfitted)) message(tr("unfitted", paste(unfitted, collapse = ", ")))
    available <- intersect(ids, rownames(meta))
    meta <- meta[available, , drop = FALSE]
  }
  list(ids = ids, metadata = meta)
}

.ps_qb_trait_column <- function(meta, sample_column, phenotype, tr, ask) {
  error <- tryCatch({
    if (identical(phenotype, sample_column)) .ps_gb_stop("split_id_column")
    .ps_gb_phenotype(meta, phenotype)
    return(phenotype)
  }, error = identity)
  if (!ask) stop(error)
  columns <- .ps_qb_numeric_columns(meta, setdiff(names(meta), sample_column))
  if (!length(columns)) stop(.ps_qb_group_error(error, tr), call. = FALSE)
  .ps_qb_retry(error, tr, "split_retry_column", ask)
  .ps_qb_select(tr, "split_column", columns)
}

.ps_qb_label_error <- function(meta, column, tr, counts = FALSE) {
  raw <- .ps_iu_as_id(meta[[column]])
  labels <- .ps_iu_trim_id(raw)
  missing <- is.na(labels) | !nzchar(labels)
  if (counts && any(missing)) {
    ids <- rownames(meta)[missing]
    error <- .ps_qb_id_error(.ps_qb_id_text(tr, "fit_groups_missing", ids, column))
    error$retry_text <- .ps_qb_id_text(tr, "missing_group_dialog", ids, column)
    return(error)
  }
  # Compare distinct spellings without changing any labels.
  spellings <- labels[!missing & !duplicated(raw)]
  ambiguous <- spellings[duplicated(spellings)]
  if (!length(ambiguous)) return(NULL)
  ids <- rownames(meta)[labels %in% ambiguous & raw != labels]
  .ps_qb_id_error(.ps_qb_id_text(tr, "group_spaces", ids, column))
}

.ps_qb_fit_group <- function(meta, sample_column, group.by, tr, ask, counts) {
  error <- .ps_qb_label_error(meta, group.by, tr, counts)
  if (is.null(error)) return(group.by)
  if (!ask) stop(error)
  columns <- setdiff(names(meta), c(sample_column, group.by))
  valid <- \(column) is.null(.ps_qb_label_error(meta, column, tr, counts))
  choices <- columns[vapply(columns, valid, logical(1))]
  if (!length(choices)) {
    .ps_qb_group_error(error, tr)
    stop(error)
  }
  shown <- if (is.null(error$retry_text)) error else .ps_qb_id_error(error$retry_text)
  .ps_qb_retry(error, tr, "retry_group_column", ask, .ps_qb_group_error(shown, tr))
  .ps_qb_select(tr, "group_title", choices)
}

.ps_qb_filter_note <- function(fit, column, derived, tr) {
  original <- fit$provenance$count_filter_group
  if (is.null(original) || (is.na(original) && derived)) return(NULL)
  if (is.na(original)) return(tr("filter_all", column))
  if (derived) return(tr("filter_split", original))
  if (original != column) tr("filter_changed", original, column)
}

.ps_qb_prepare_design <- function(expression, input_type, meta, sample_column, group.by,
                                  split_args, tr, ask) {
  prepared <- NULL
  repeat {
    # Only observed labels guide count filtering. A corrected gene uses the same matrix.
    if (is.null(prepared) || !is.null(group.by)) {
      if (!is.null(group.by)) {
        group.by <- .ps_qb_fit_group(meta, sample_column, group.by, tr, ask, input_type == "counts")
      }
      groups <- if (is.null(group.by)) rep("all", nrow(meta)) else meta[[group.by]]
      .ps_qb_progress(tr("processing"))
      prepared <- .ps_qb_prepare_expression(expression, input_type, factor(groups), tr)
    }
    absent <- setdiff(split_args$gene, rownames(prepared$expression))
    if (!length(absent)) {
      return(list(prepared = prepared, group.by = group.by, split_args = split_args))
    }
    .ps_qb_retry(.ps_gb_missing_error(absent, "missing_genes"), tr, "retry_group", ask)
    request <- .ps_qb_group_request(meta, sample_column, tr)
    group.by <- request$group.by
    split_args <- if (is.null(group.by)) request[setdiff(names(request), "group.by")]
  }
}

.ps_qb_resolve_split <- function(fit, meta, sample_column, args, tr, ask, reuse) {
  repeat {
    grouped <- tryCatch(do.call(ps_group_bulk, c(list(fit = fit, metadata = meta), args)),
                        error = identity)
    if (!inherits(grouped, "error")) return(list(metadata = grouped, args = args))
    .ps_qb_retry(grouped, tr, "retry_group", ask)
    # A new counts fit used one filtering group. Replay must retain this design.
    request <- .ps_qb_group_request(meta, sample_column, tr, derived_only = !reuse)
    if (!is.null(request$group.by)) return(list(group.by = request$group.by))
    args <- request[setdiff(names(request), "group.by")]
  }
}

.ps_qb_split_fit <- function(fit, metadata, args, tr, ask) {
  grouped <- do.call(ps_group_bulk, c(list(fit = fit, metadata = metadata), args))
  .ps_qb_show_split(grouped, tr, ask)
  grouped
}

.ps_qb_show_split <- function(grouped, tr, ask) {
  spec <- attr(grouped, "ps_grouping")
  n <- table(factor(grouped$ps_group, levels = c("High", "Low")), useNA = "always")
  high <- if (spec$method == "quartiles") ">=" else ">"
  variable <- paste(spec$variable, collapse = ", ")
  if (!is.null(spec$score_method)) variable <- paste(variable, tr(spec$score_method), sep = "\n")
  label <- sprintf("%s\n%s\nLow <= %s   High %s %s\nHigh (n = %d) - Low (n = %d)\n%s",
                   variable, tr(spec$method),
                   format(spec$lower, digits = 7), high, format(spec$upper, digits = 7),
                   n[1L], n[2L], tr("other_samples", n[3L]))
  if (ask) .ps_qb_confirm_split(tr, label) else message(label)
}

.ps_qb_split_table <- function(meta) {
  spec <- attr(meta, "ps_grouping")
  result <- data.frame(
    sample_id = rownames(meta), value = meta$ps_value, group = meta$ps_group,
    source = spec$source, variable = paste(spec$variable, collapse = ", "),
    method = spec$method, lower = spec$lower, upper = spec$upper, row.names = NULL
  )
  result$score_method <- spec$score_method
  result
}

.ps_qb_fit_ids <- function(samples, fit_samples, tr, ask = FALSE) {
  if (is.null(fit_samples)) return(samples)
  if (!is.character(fit_samples) || !length(fit_samples) || anyNA(fit_samples) ||
      any(!nzchar(trimws(fit_samples))) || anyDuplicated(fit_samples)) {
    stop(tr("fit_samples_invalid"), call. = FALSE)
  }
  unknown <- setdiff(fit_samples, samples)
  if (length(unknown)) {
    error <- .ps_qb_id_error(.ps_qb_id_text(tr, "fit_samples_unknown", unknown))
    if (ask && !is.null(error$dialog)) {
      reason <- .ps_qb_group_error(error, tr)
      .ps_qb_prompt(tr, reason)
    }
    stop(error)
  }
  samples[samples %in% fit_samples]
}

.ps_qb_contrast <- function(meta, sample_column, group.by, tr, group.2 = NULL,
                            group.1 = NULL, paired_by = NULL, ask_pair = TRUE,
                            fitted_ids = rownames(meta)) {
  group_columns <- setdiff(names(meta), sample_column)
  if (is.null(group.by)) group.by <- .ps_qb_select(tr, "group_title", group_columns)
  .ps_qb_check_choice(group.by, group_columns, "group.by", tr)
  fitted <- meta[rownames(meta) %in% fitted_ids, , drop = FALSE]
  problem <- .ps_qb_label_error(fitted, group.by, tr)
  if (!is.null(problem)) stop(problem)
  available_groups <- unique(.ps_iu_as_id(meta[[group.by]]))
  available_groups <- available_groups[!is.na(available_groups) & nzchar(trimws(available_groups))]
  if (length(available_groups) < 2L) stop(tr("groups_small"), call. = FALSE)
  if (is.null(group.2)) {
    if (!is.null(group.1)) .ps_qb_check_choice(group.1, available_groups, "group.1", tr)
    group.2 <- .ps_qb_select(tr, "reference_title", setdiff(available_groups, group.1))
  }
  .ps_qb_check_choice(group.2, available_groups, "group.2", tr)
  comparisons <- setdiff(available_groups, group.2)
  if (is.null(group.1)) group.1 <- .ps_qb_select(tr, "comparison_title", comparisons)
  .ps_qb_check_choice(group.1, comparisons, "group.1", tr)

  pair_columns <- setdiff(names(meta), c(sample_column, group.by))
  if (ask_pair && is.null(paired_by)) {
    if (!length(pair_columns)) {
      message(tr("no_pair_columns"))
    } else if (.ps_qb_select_value(tr, "paired_title", c("no", "yes"), "no") == "yes") {
      paired_by <- .ps_qb_select(tr, "pair_title", pair_columns)
    }
  }
  if (!is.null(paired_by)) .ps_qb_check_choice(paired_by, pair_columns, "paired_by", tr)
  contrast_metadata <- .ps_qb_comparison(
    meta, group.by, group.2, group.1, paired_by, tr
  )
  list(metadata = contrast_metadata, group.by = group.by, group.2 = group.2,
       group.1 = group.1, paired_by = paired_by)
}

########################################
############## Saved fits ##############
########################################

.ps_qb_load_fit <- function(fit_rds, tr) {
  label <- tr("fit_file")
  if (!is.character(fit_rds) || length(fit_rds) != 1L || is.na(fit_rds) ||
      !nzchar(trimws(fit_rds))) {
    stop(tr("path_required", label), call. = FALSE)
  }
  if (!file.exists(fit_rds) || dir.exists(fit_rds)) {
    stop(tr("file_missing", label, fit_rds), call. = FALSE)
  }
  obj <- tryCatch(readRDS(fit_rds), error = function(e) {
    stop(tr("file_unreadable", label, conditionMessage(e)), " ", tr("fit_invalid"),
         call. = FALSE)
  })
  if (!inherits(obj, "psobj") || !is.list(obj) ||
      !identical(obj$schema, "PathwaySpectra_psobj_v1") ||
      !identical(obj$origin_api, "ps_fit_bulk") || !identical(obj$fit_type, "bulk") ||
      !is.list(obj$fit) || !is.character(obj$component_roles) ||
      !is.data.frame(obj$fit$component_roles) || !is.list(obj$gene_sets) ||
      !length(obj$gene_sets) || !is.matrix(obj$analysis_activity) ||
      !is.numeric(obj$analysis_activity)) {
    stop(tr("fit_invalid"), call. = FALSE)
  }
  ids <- rownames(obj$analysis_activity)
  genes <- rownames(obj$analysis_expression)
  components <- colnames(obj$analysis_activity)
  valid <- function(x) length(x) && !anyNA(x) && all(nzchar(trimws(x))) && !anyDuplicated(x)
  if (!valid(ids) || !valid(genes) || !valid(components) ||
      !identical(genes, rownames(obj$fit$dictionary_matrix)) ||
      !identical(genes, rownames(obj$fit$training_expression)) ||
      !identical(components, colnames(obj$fit$dictionary_matrix)) ||
      !identical(components, colnames(obj$fit$raw_activity_matrix)) ||
      !identical(components, colnames(obj$activity)) ||
      !identical(names(obj$component_roles), colnames(obj$analysis_share)) ||
      !identical(colnames(obj$analysis_share), colnames(obj$share)) ||
      !identical(colnames(obj$analysis_share), colnames(obj$fit$closed_allocation_proportion_matrix))) {
    stop(tr("fit_axes"), call. = FALSE)
  }
  # With all IDs in order this checks each required sample axis without copying.
  .ps_qb_subset_fit(obj, ids, tr)
}

.ps_qb_reuse_metadata <- function(metadata_table, sample_column, sample_ids, tr) {
  ids <- as.character(metadata_table[[sample_column]])
  if (!length(ids)) stop(tr("id_blank", tr("metadata_ids")), call. = FALSE)
  .ps_qb_validate_ids(ids, "metadata_ids", tr)
  unknown <- setdiff(ids, sample_ids)
  if (length(unknown)) {
    .ps_qb_stop_ids(.ps_qb_id_text(tr, "fit_unknown_ids", unknown))
  }
  keep <- sample_ids[sample_ids %in% ids]
  aligned <- metadata_table[match(keep, ids), , drop = FALSE]
  rownames(aligned) <- keep
  aligned
}

.ps_qb_subset_fit <- function(psobj, retained_ids, tr) {
  ids <- rownames(psobj$analysis_activity)
  if (!length(retained_ids) || anyDuplicated(retained_ids) || !all(retained_ids %in% ids)) {
    stop(tr("fit_axes"), call. = FALSE)
  }
  full <- identical(ids, retained_ids)
  rows <- function(x) {
    if (!identical(rownames(x), ids)) stop(tr("fit_axes"), call. = FALSE)
    if (full) x else x[retained_ids, , drop = FALSE]
  }
  columns <- function(x) {
    if (!identical(colnames(x), ids)) stop(tr("fit_axes"), call. = FALSE)
    if (full) x else x[, retained_ids, drop = FALSE]
  }
  for (field in c("activity", "share", "analysis_activity", "analysis_share",
                  "metadata", "analysis_metadata")) {
    psobj[[field]] <- rows(psobj[[field]])
  }
  psobj$analysis_expression <- columns(psobj$analysis_expression)

  # Subset the sample-level views, leaving discovery, diagnostics of the
  # original fit and the NMF loading matrix as fitted on the parent cohort.
  fit <- psobj$fit
  for (field in c("raw_activity_matrix", "contribution_mass_matrix",
                  "closed_allocation_mass_matrix", "closed_allocation_proportion_matrix",
                  "closed_allocation_diagnostics", "coefficient_within_known",
                  "contribution_within_known", "unit_metadata", "metacell_metadata")) {
    fit[[field]] <- rows(fit[[field]])
  }
  fit$training_expression <- columns(fit$training_expression)
  if (!is.null(fit$training_counts)) fit$training_counts <- columns(fit$training_counts)
  coords <- fit$coordinates
  if (!is.list(coords)) stop(tr("fit_axes"), call. = FALSE)
  for (field in c("coefficient_within_known", "contribution_within_known",
                  "closed_input_known", "closed_input_ledger")) {
    coords[[field]] <- rows(coords[[field]])
  }
  for (field in c("nonalpha_coefficient_within_known", "nonalpha_contribution_within_known")) {
    view <- coords[[field]]
    if (!is.list(view)) stop(tr("fit_axes"), call. = FALSE)
    view$share_percent <- rows(view$share_percent)
    view$unit_status <- rows(view$unit_status)
    coords[[field]] <- view
  }
  fit$coordinates <- coords
  psobj$fit <- fit
  psobj
}

########################################################
############## Input files and sample IDs ##############
########################################################

.ps_qb_separator <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") return(",")
  if (ext == "tsv") return("\t")
  header <- readLines(path, n = 1L, warn = FALSE)
  if (length(header) && !grepl("\t", header, fixed = TRUE, useBytes = TRUE)) "," else "\t"
}

.ps_qb_read_table <- function(path, kind, tr, language) {
  label <- tr(kind)
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop(tr("path_required", label), call. = FALSE)
  }
  ext <- tolower(tools::file_ext(path))
  guide <- paste0("https://jh-42.github.io/PathwaySpectra/docs/", language,
                  "/19-excel-to-input.html")
  if (ext %in% c("xls", "xlsx", "xlsm", "xlsb", "ods")) {
    stop(tr("excel_csv", label, guide), call. = FALSE)
  }
  if (!ext %in% c("csv", "tsv", "txt")) {
    stop(tr("file_type", label), call. = FALSE)
  }
  if (!file.exists(path) || dir.exists(path)) {
    stop(tr("file_missing", label, path), call. = FALSE)
  }
  # A stray quote can turn the rest of the file into one field. Check only on a read warning.
  check_quotes <- function(w) {
    lines <- readLines(path, warn = FALSE)
    plain <- gsub('"', "", lines, fixed = TRUE, useBytes = TRUE)
    quotes <- sum(nchar(lines, "bytes") - nchar(plain, "bytes"))
    if (quotes %% 2L) stop(tr("unmatched_quote"), call. = FALSE)
  }
  # Mark bytes as UTF-8 without converting the connection. Conversion can
  # return just the rows before a bad byte, which can look like a valid subset.
  table <- tryCatch({
    sep <- .ps_qb_separator(path)
    withCallingHandlers(
      utils::read.table(path, header = TRUE, sep = sep, quote = "\"",
                        row.names = NULL, colClasses = "character", check.names = FALSE,
                        comment.char = "", na.strings = "", encoding = "UTF-8"),
      warning = check_quotes
    )
  }, error = function(e) stop(tr("file_unreadable", label, conditionMessage(e)), call. = FALSE))
  valid_text <- \(x) all(validUTF8(x))
  if (!valid_text(names(table)) || !all(vapply(table, valid_text, logical(1)))) {
    stop(tr("file_encoding", label, guide), call. = FALSE)
  }
  # Some non-UTF-8 locales retain the BOM on the first column name.
  names(table)[1L] <- sub("^\ufeff", "", names(table)[1L])
  if (!nrow(table)) stop(tr("file_empty", label, guide), call. = FALSE)
  table
}

.ps_qb_metadata_na <- function(meta, path, sample_column, tr) {
  # read.table drops quotes. Match just the NA fields in file order, skipping
  # quoted text even when it contains separators, doubled quotes or newlines.
  hits <- which(t(meta) == "NA", arr.ind = TRUE)
  if (!nrow(hits)) return(meta)
  sep <- .ps_qb_separator(path)
  text <- paste(c("", readLines(path, warn = FALSE, encoding = "UTF-8"), ""), collapse = "\n")
  pattern <- paste0('(?<=[', sep, '\n])(?:NA|"NA")(?=[', sep, '\n])|"[^"]*"(*SKIP)(*F)')
  fields <- gregexpr(pattern, text, perl = TRUE)[[1L]]
  header <- sum(names(meta) == "NA")
  if (fields[1L] < 0L || length(fields) != header + nrow(hits)) {
    stop(tr("ambiguous_na"), call. = FALSE)
  }
  bare <- attr(fields, "match.length")[header + seq_len(nrow(hits))] == 2L
  missing <- bare & hits[, 1L] != match(sample_column, names(meta))
  meta[hits[missing, 2:1, drop = FALSE]] <- NA_character_
  meta
}

######################################################
############## Long lists in dialogs #################
######################################################

.ps_qb_console_text <- function(text) {
  width <- getOption("width") - 2L
  lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
  wide <- nchar(lines, type = "width") > width
  # An individual ID can be wider than the console.
  for (i in which(wide)) {
    chars <- strsplit(lines[i], "", fixed = TRUE)[[1L]]
    columns <- cumsum(nchar(chars, type = "width"))
    rows <- (columns - 1L) %/% (width - 1L)
    starts <- c(FALSE, diff(rows) > 0L)
    chars[starts] <- paste0("\n", chars[starts])
    lines[i] <- paste(chars, collapse = "")
  }
  paste(lines, collapse = "\n")
}

.ps_qb_id_text <- function(tr, key, ids, ..., wrap = FALSE) {
  if (!length(ids) && key != "choice_invalid") return("")
  format_ids <- function(value) {
    if (key == "fit_groups_missing") return(tr(key, value, ...))
    tr(key, ..., value)
  }
  text <- paste(ids, collapse = ", ")
  dialog <- text
  if (length(ids) > 10L || nchar(text) > 220L) {
    shown <- utils::head(ids, 10L)
    long <- nchar(shown) > 20L
    shown[long] <- paste0(substr(shown[long], 1L, 17L), "...")
    dialog <- tr("id_examples", length(ids), paste(shown, collapse = ", "))
  } else if (!wrap) {
    return(format_ids(text))
  }

  # Break between IDs before joining them. An ID can contain commas and spaces.
  size <- max(nchar(ids, type = "width")) + 2L
  per_line <- max(1L, (getOption("width") - 2L) %/% size)
  starts <- (seq_along(ids) - 1L) %% per_line == 0L
  ids[starts] <- paste0("\n", ids[starts])
  console <- paste(ids, collapse = ", ")
  format_ids(c(text, dialog, console))
}

.ps_qb_id_error <- function(text, error = simpleError(text[[1L]])) {
  if (length(text) > 1L && text[[1L]] != text[[2L]]) {
    error$dialog <- text[[2L]]
    error$console <- text[[3L]]
  }
  error
}

.ps_qb_stop_ids <- function(text, error = simpleError(text[[1L]])) {
  stop(.ps_qb_id_error(text, error))
}

.ps_qb_validate_ids <- function(x, label, tr) {
  if (anyNA(x) || any(!nzchar(trimws(x)))) stop(tr("id_blank", tr(label)), call. = FALSE)
  duplicates <- unique(x[duplicated(x)])
  if (length(duplicates)) {
    .ps_qb_stop_ids(.ps_qb_id_text(tr, "id_duplicate", duplicates, tr(label)))
  }
}

##############################################################
############## Sample alignment and comparisons ##############
##############################################################

.ps_qb_saved_metadata <- function(fit_rds, metadata, tr, ask) {
  previous <- file.path(dirname(fit_rds), "aligned_metadata.csv")
  if (!is.null(metadata) || !file.exists(previous)) return(metadata)
  if (!ask) return(previous)

  choice <- .ps_qb_select_value(tr, "metadata_title", c("reuse_table", "new_table"),
                                "reuse_table")
  if (choice == "reuse_table") previous else NULL
}

.ps_qb_sample_column <- function(meta, samples, reuse, tr) {
  matches <- vapply(meta, function(x) sum(samples %in% x), integer(1L))
  best <- names(meta)[which.max(matches)]
  if (reuse && max(matches) > 0L && sum(matches == max(matches)) == 1L) return(best)
  if (!interactive()) stop(tr("id_required"), call. = FALSE)
  .ps_qb_select(tr, "sample_title", names(meta), best)
}

.ps_qb_align_metadata <- function(meta, sample_column, samples, tr, reuse = FALSE) {
  ids <- meta[[sample_column]]
  .ps_qb_validate_ids(ids, "metadata_ids", tr)
  # A saved fit may be compared against part of a larger sample table.
  if (reuse) {
    rownames(meta) <- ids
    return(meta)
  }
  missing_metadata <- setdiff(samples, ids)
  missing_expression <- setdiff(ids, samples)
  if (length(missing_metadata) || length(missing_expression)) {
    .ps_qb_stop_ids(paste0(
      tr("missing_sample"),
      .ps_qb_id_text(tr, "missing_from_metadata", missing_metadata, wrap = TRUE),
      .ps_qb_id_text(tr, "missing_from_expression", missing_expression, wrap = TRUE)
    ))
  }
  meta <- meta[match(samples, ids), , drop = FALSE]
  rownames(meta) <- samples
  meta
}

.ps_qb_comparison <- function(meta, group_column, reference, comparison, paired_by, tr) {
  contrast_levels <- c(reference, comparison)
  selected <- .ps_iu_as_id(meta[[group_column]]) %in% contrast_levels
  if (any(!selected) && is.null(attr(meta, "ps_grouping"))) {
    message(tr("other_samples", sum(!selected)))
  }
  meta <- meta[selected, , drop = FALSE]
  if (is.null(paired_by)) {
    groups <- factor(meta[[group_column]], levels = contrast_levels)
    if (any(table(groups) < 2L)) {
      stop(tr("independent_small"), call. = FALSE)
    }
    if (!"patient_id" %in% names(meta)) {
      return(meta)
    }
    patients <- meta$patient_id
    patients <- patients[.ps_u_has_pair_id(patients)]
    if (anyDuplicated(.ps_iu_trim_id(patients))) {
      stop(tr("patient_repeated"), call. = FALSE)
    }
    return(meta)
  }

  pairs <- .ps_iu_complete_pairs(meta, group_column, reference, comparison, paired_by, tr)
  if (length(pairs$units) < 4L) stop(tr("pairs_small"), call. = FALSE)
  if (nrow(pairs$excluded)) {
    message(tr("incomplete_samples", paste(pairs$excluded$unit_id, collapse = ", ")))
  }
  meta[pairs$units, , drop = FALSE]
}

.ps_qb_output_path <- function(expression, output_dir, tr, prefix = "PS_results_") {
  if (is.null(output_dir)) {
    stem <- file.path(
      dirname(expression), paste0(prefix, format(Sys.time(), "%Y%m%d_%H%M%S"))
    )
    output_dir <- stem
    n <- 1L
    while (file.exists(output_dir)) {
      n <- n + 1L
      output_dir <- paste0(stem, "_", n)
    }
  }
  if (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(output_dir)) {
    stop(tr("output_required"), call. = FALSE)
  }
  output_dir <- sub("[/\\\\]+$", "", path.expand(output_dir))
  if (file.exists(output_dir)) stop(tr("output_exists", output_dir), call. = FALSE)
  parent <- dirname(output_dir)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(parent)) stop(tr("output_parent_failed", parent), call. = FALSE)
  file.path(normalizePath(parent, winslash = "/", mustWork = TRUE), basename(output_dir))
}

################################################################
############## Expression and count normalization ##############
################################################################

.ps_qb_expression_matrix <- function(table, genes, retained_ids, tr) {
  # The gene ID header can also be a sample name.
  columns <- match(retained_ids, names(table)[-1L]) + 1L
  expression <- as.matrix(table[, columns, drop = FALSE])
  suppressWarnings(storage.mode(expression) <- "double")
  invalid <- which(!is.finite(expression) | expression < 0, arr.ind = TRUE)
  if (nrow(invalid)) {
    first <- invalid[1L, ]
    stop(tr("expression_invalid", genes[first[1L]], retained_ids[first[2L]]), call. = FALSE)
  }
  rownames(expression) <- genes
  expression
}

.ps_qb_units <- function(expression, input_type, allow, tr, ask, ask_fractional) {
  if (!is.logical(allow) || length(allow) != 1L || is.na(allow)) {
    stop(tr("fractional_argument"), call. = FALSE)
  }
  types <- c("counts", "cpm_tpm", "log2")
  repeat {
    if (is.null(input_type)) input_type <- .ps_qb_select_value(tr, "units_title", types)
    .ps_qb_check_choice(input_type, types, "input_type", tr)
    issue <- switch(input_type,
      counts = if (!allow && any(abs(expression - round(expression)) > sqrt(.Machine$double.eps))) {
        "fractional_title"
      },
      log2 = if (max(expression) > 20) "large_log2",
      cpm_tpm = if (all(expression == trunc(expression))) "integer_cpm"
    )
    if (is.null(issue)) break
    if (issue == "fractional_title") {
      if (!ask_fractional) stop(tr("fractional_declined"), call. = FALSE)
      message(tr("fractional_detected"))
      allow <- .ps_qb_select_value(tr, issue, c("no", "yes"), "no") == "yes"
      if (allow) break
    } else if (!ask) {
      warning(tr(issue), call. = FALSE)
      break
    } else if (.ps_qb_select_value(tr, issue, c("keep_units", "change_units")) == "keep_units") {
      break
    }
    input_type <- NULL
  }
  list(input_type = input_type, allow = allow)
}

.ps_qb_fit_with_ids <- function(expression, gene_sets, options, check_pathway, tr, ask) {
  repeat {
    .ps_qb_progress(tr("fitting"))
    fit <- tryCatch(
      suppressMessages(.ps_fap_fit_bulk(
        expression, gene_sets, options$species, log = options$input_type != "log2",
        gene_id_type = options$gene_id_type, dots = list(seed = 1, num_cores = 1),
        check_pathway = check_pathway
      )),
      error = identity
    )
    if (!ask || !inherits(fit, "ps_gene_match_error")) break
    message(conditionMessage(fit))
    field <- .ps_qb_select_value(tr, "retry_dictionary", c("species_title", "id_title"))
    if (field == "species_title") {
      options$species <- .ps_qb_select_value(tr, field, c("human", "mouse"))
    } else {
      options$gene_id_type <- .ps_qb_select_value(tr, field, c("symbol", "ensembl"))
    }
  }
  list(fit = fit, options = options)
}

.ps_tmm <- function(dge) {
  if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
    return(edgeR::normLibSizes(dge, method = "TMM"))
  }
  edgeR::calcNormFactors(dge, method = "TMM")
}

.ps_qb_prepare_expression <- function(expression, input_type, groups, tr) {
  if (input_type != "counts") {
    filter <- data.frame(gene_id = rownames(expression), kept = rep(TRUE, nrow(expression)))
    return(list(expression = expression, filter = filter, tmm = NULL))
  }
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop(tr("edgeR_required"), call. = FALSE)
  }
  if (any(colSums(expression) <= 0)) stop(tr("empty_library"), call. = FALSE)
  dge <- edgeR::DGEList(counts = expression)
  keep <- edgeR::filterByExpr(dge, group = groups)
  if (!any(keep)) stop(tr("all_genes_filtered"), call. = FALSE)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  if (any(dge$samples$lib.size <= 0)) {
    stop(tr("empty_after_filter"), call. = FALSE)
  }
  dge <- .ps_tmm(dge)
  tmm <- data.frame(sample_id = rownames(dge$samples), dge$samples, row.names = NULL)
  filter <- data.frame(gene_id = rownames(expression), kept = keep)
  linear_cpm <- edgeR::cpm(dge, log = FALSE, normalized.lib.sizes = TRUE)
  list(expression = linear_cpm, filter = filter, tmm = tmm)
}

#############################################################
############## Pathway plots and source tables ##############
#############################################################

# Use the displayed rows, since a small dictionary can yield fewer than top_n.
# All devices take inches. Keep the defaults in cm alongside the resize prompt.
.ps_qb_plot_size <- function(kind, plot) {
  if (is.null(plot)) return(NULL)
  n <- if (kind == "gene_box") length(unique(plot$data$gene)) else nrow(plot$data)
  ids <- switch(kind,
    activity_difference = , share_difference = , gsea = plot$data$pathway,
    phenotype = plot$data$module,
    correlation = plot$data$pathway1,
    stack = , ledger = , dumbbell = plot$data$Category
  )
  labels <- attr(plot, "ps_row_labels", exact = TRUE) %||%
    .ps_ph_pathway_labels(unique(as.character(ids)))
  rows <- strsplit(as.character(labels), "\n", fixed = TRUE)
  lines <- lengths(rows)
  # Discrete axes space rows evenly, so each row must fit the tallest label.
  panel <- .32 * length(lines) * max(1L, lines)
  extra_width <- max(0, nchar(unlist(rows), type = "width") - 25L) * .18
  cm <- switch(kind,
    activity_difference = , share_difference = c(10.5 + extra_width, 3.8 + max(2.3, .65 * n, panel)),
    activity_samples = , share_samples = c(8.5, 6),
    gene_lollipop = c(10.5, max(5.6, 3.3 + .55 * n)),
    gene_box = c(if (n <= 3L) 10.5 else 13,
                 2.1 + 3.2 * ceiling(n / 4) + (attr(plot, "ps_group_label_cm") %||% 0)),
    observed = , alpha = c(12.5, 9.5),
    cc = c(12, 2.5 + max(2.5, .6 * n, panel)),
    gsea = c(14, max(9, 2.5 + panel)),
    stack = c(12.5, max(9, 1 + .36 * sum(lines))),
    ledger = c(15, max(9, 2.5 + panel)),
    dumbbell = c(12.5, max(9, 2.5 + panel)),
    phenotype = c(12, max(10, 2.5 + panel)),
    correlation = c(max(14, 4.5 + panel), max(12, 6 + panel)),
    ecdf = c(11, 7.5)
  )
  cm / 2.54
}

.ps_qb_render_plots <- function(psobj, metadata, effects, options, tr, report,
                                full_fit = psobj, full_meta = metadata, gsea_ids = NULL,
                                gsea_gene_sets = "fitted", report_skip = report) {
  group.by <- options$group.by
  group.1 <- options$group.1
  group.2 <- options$group.2
  paired_by <- options$paired_by
  pathway <- options$pathway
  language <- options$language
  test <- options$sample_test %||% "none"
  fdr <- options$sample_fdr %||% FALSE
  output <- list(plots = list(), sizes = list(), tables = list(), objects = list())
  markers <- NULL
  if ("basic" %in% options$plots) {
    samples <- .ps_qb_attempt("pathway_samples", tr, report_skip, ps_pathway_plot(
      psobj, metadata, group.by = group.by,
      group.2 = group.2, group.1 = group.1, paired_by = paired_by, pathways = pathway,
      type = "delta", plot_type = "boxplot", test = test, use_fdr = fdr
    ))
    member_genes <- .ps_qb_attempt("pathway_genes", tr, report_skip, {
      markers <- .ps_qb_markers(psobj, metadata, group.by, group.1, group.2,
                                paired_by, pathway, test)
      ps_gene_plot(markers, pathway = pathway, type = "boxplot",
                   label = .ps_qb_gene_label(test, fdr), use_fdr = fdr, top_n = 6)
    })
    output$plots <- Filter(Negate(is.null), list(
      pathway_effects = effects, pathway_samples = samples, pathway_genes = member_genes
    ))
    output$sizes <- list(
      pathway_effects = .ps_qb_plot_size("activity_difference", effects),
      pathway_samples = .ps_qb_plot_size("activity_samples", samples),
      pathway_genes = .ps_qb_plot_size("gene_box", member_genes)
    )
    output$tables <- Filter(Negate(is.null), list(
      pathway_effects = attr(effects, "ps_data", exact = TRUE),
      pathway_samples = attr(samples, "ps_plot_data", exact = TRUE),
      pathway_genes = member_genes$data
    ))
  }
  contrasts <- attr(effects, "ps_data", exact = TRUE)
  pair_keys <- intersect(options$plots, c("correlation", "ecdf"))
  if (length(pair_keys)) {
    correlations <- .ps_qb_attempt(paste(pair_keys, collapse = ", "), tr, report_skip, {
      activity <- psobj$analysis_activity[, ps_pathways(psobj, "known"), drop = FALSE]
      input <- .ps_pcor_correlation_input(activity, NULL, NULL, "pearson", "pairwise.complete.obs", 3L)
      values <- .ps_pcor_pathway_correlations(input, 3L)
      values$filter <- input$filter
      values
    })
  }
  for (key in setdiff(options$plots, "basic")) {
    if (key %in% pair_keys && is.null(correlations)) next
    if (key == "gsea" && length(gsea_ids)) {
      allow_cancel <- length(options$plots) > 1L
      id <- .ps_qb_pick_gsea(gsea_ids, output$tables$cc_rank, tr, allow_cancel)
      if (length(id) && is.null(gsea_gene_sets)) {
        gsea_gene_sets <- .ps_qb_pick_gsea_sets(tr, allow_cancel)
      }
      if (!length(id) || !length(gsea_gene_sets)) {
        report(tr("skipped", key, tr("cancelled")))
        next
      }
      output$gsea_module <- id
      output$gsea_gene_sets <- gsea_gene_sets
    }
    .ps_qb_progress(tr("exporting", key))
    item <- .ps_qb_attempt(key, tr, report_skip, {
      if (key %in% pair_keys) {
        .ps_qb_correlation(correlations, contrasts, key, language == "zh")
      } else if (key %in% c("cc", "cc_rank")) {
        .ps_qb_cost(key, full_fit, full_meta, group.by, group.1, group.2,
                    paired_by, pathway, contrasts,
                    language, options$cc_rank_top_n, options$cc_rank_prefilter,
                    options$cc_rank_scope %||% "known")
      } else {
        .ps_qb_extra(key, psobj, metadata, group.by, group.1, group.2,
                     paired_by, pathway, language,
                     markers = if (test == "none") markers, sample_test = test,
                     sample_fdr = fdr, gsea_module = output$gsea_module,
                     gsea_gene_sets = gsea_gene_sets, report = report)
      }
    })
    if (is.null(item)) next
    if (length(item$plots)) {
      report(item$notes)
    } else if (length(item$notes)) {
      report_skip(item$notes)
    } else {
      report_skip(tr("skipped", key, tr("no_plot")))
    }
    for (field in names(output)) {
      if (!length(item[[field]])) next
      output[[field]] <- c(output[[field]], item[[field]])
    }
  }
  if (test != "none") {
    sample_plots <- c("pathway_samples", "pathway_genes", "known_share_samples")
    for (name in intersect(names(output$plots), sample_plots)) {
      output$tables[[paste0(name, "_statistics")]] <- attr(output$plots[[name]], "ps_data", exact = TRUE)
    }
  }
  output
}

##########################################################
############## Plot output and market plots ##############
##########################################################

.ps_qb_view <- function(name, plot, table, size, notes = character(), object = NULL) {
  # Keep the continuous colour key editable in PowerPoint.
  if (!is.null(plot) && name %in% c("correlation", "phenotype")) {
    plot <- plot + ggplot2::guides(fill = ggplot2::guide_colourbar(
      display = "rectangles", barwidth = ggplot2::unit(30, "mm")
    ))
  }
  named <- function(value) {
    if (!is.null(value)) stats::setNames(list(value), name)
  }
  list(plots = named(plot), tables = named(table),
       sizes = if (!is.null(plot)) named(size), objects = named(object), notes = notes)
}

.ps_qb_market_note <- function(tab, alpha, tr) {
  known <- tab[tab$role == "known", , drop = FALSE]
  if (any(is.finite(known$dShare) & is.finite(known$plot_y))) return(character())
  if (!alpha) return(tr("no_coordinates"))

  status <- known$alpha_status
  reason <- if (length(status) && all(status %in% "too_sparse")) {
    tr("sparse_alpha", ceiling(known$sparse_threshold[1L]))
  } else if ("too_few_reference_points" %in% status) {
    tr("few_references")
  } else {
    tr("no_coordinates")
  }
  paste(reason, tr("try_delta"))
}

.ps_qb_market <- function(psobj, metadata, group.by, group.1, group.2,
                          paired, pathway, alpha, zh) {
  name <- if (alpha) "market_alpha" else "market_observed"
  title <- .ps_qb_choices("en")[[if (alpha) "quadrants" else "observed"]]
  if (paired) title <- paste0(title, "\nComplete pairs only, compared as groups without pair adjustment")
  view <- ps_market_plot(
    psobj, metadata, group.by = group.by, group.1 = group.1, group.2 = group.2,
    alpha = alpha, output = "both", title = title,
    label_pathways = pathway, top_per_quadrant = 1L, label_unknown_top_n = 1L
  )
  tr <- .ps_qb_text(if (zh) "zh" else "en")
  notes <- .ps_qb_market_note(view$table, alpha, tr)
  p <- view$plot + ggplot2::theme(plot.margin = ggplot2::margin(5, 14, 5, 5))
  if (length(notes)) {
    p <- NULL
    notes <- paste(notes, tr("market_table", name))
  }
  # Redraw uses the complete coordinate table and ps_market_spec. Keeping the
  # ggplot would also serialize its enclosing environment, including the fit.
  view$plot <- NULL
  size <- .ps_qb_plot_size(if (alpha) "alpha" else "observed", p)
  .ps_qb_view(name, p, view$table, size, notes, view)
}

#######################################################
############## Unknown module annotation ##############
#######################################################

.ps_qb_gsea_ids <- function(psobj, id, tr) {
  ids <- intersect(names(psobj$fit$unknown_core), ps_pathways(psobj, "unknown"))
  if (!length(ids)) {
    if (is.null(id) || identical(unname(id), "all")) return(character())
    stop(tr("gsea_none"), call. = FALSE)
  }
  if (!is.null(id)) {
    .ps_qb_check_choice(id, c(ids, "all"), "gsea_module", tr)
    return(id[[1L]])
  }
  averages <- colMeans(psobj$analysis_activity[, ids, drop = FALSE])
  averages[!is.finite(averages)] <- NA_real_
  names(averages)[order(-averages, method = "radix")]
}

.ps_qb_gsea_sets <- function(psobj, gene_sets, tr) {
  if (!requireNamespace("fgsea", quietly = TRUE)) stop(tr("gsea_install"), call. = FALSE)
  if (gene_sets == "fitted") {
    if (!length(psobj$gene_sets)) stop(tr("gsea_sets"), call. = FALSE)
    return(psobj$gene_sets)
  }

  # Resolve GO once, using the same identifier convention as ps_gsea().
  source <- psobj$gene_sets_source
  if (!isTRUE(source$species %in% c("human", "mouse"))) {
    stop(tr("gsea_species"), call. = FALSE)
  }
  verified <- isTRUE(source$id_type_basis %in% c("msigdbr_column", "user_declared"))
  type <- if (verified && identical(source$gene_id_type, "ensembl")) "ensembl" else "symbol"
  tryCatch(
    .ps_fap_resolve_gene_sets("go:bp", source$species, type, gsea = TRUE)$value,
    error = function(e) stop(tr("gsea_go_error"), " ", conditionMessage(e), call. = FALSE)
  )
}

.ps_qb_unknown_gsea <- function(psobj, language, id, gene_sets = "fitted") {
  tr <- .ps_qb_text(language)
  batch <- identical(id, "all")
  ids <- if (batch) .ps_qb_gsea_ids(psobj, NULL, tr) else id
  if (!length(ids)) return(list(notes = tr("gsea_none")))

  summary <- data.frame(
    unknown_module = ids, gene_sets = gene_sets, status = "unavailable",
    tested = 0L, significant = NA_integer_, top_term = NA_character_,
    NES = NA_real_, FDR = NA_real_
  )
  out <- list(plots = list(), tables = list(), sizes = list(), notes = character())
  if (batch) out$notes <- tr("gsea_batch")
  sets <- tryCatch(.ps_qb_gsea_sets(psobj, gene_sets, tr), error = identity)
  if (inherits(sets, "error")) {
    if (batch) out$tables$unknown_gsea_summary <- summary
    out$notes <- c(out$notes, conditionMessage(sets))
    return(out)
  }

  for (i in seq_along(ids)) {
    module <- ids[[i]]
    if (batch) .ps_qb_progress(tr("gsea_progress", module, i, length(ids)))
    if (!grepl("^[A-Za-z0-9_]+$", module)) {
      summary$status[i] <- "invalid_module_id"
      out$notes <- c(out$notes, tr("skipped", module, tr("gsea_invalid_id")))
      next
    }
    result <- tryCatch(ps_gsea(psobj, pathway = module, gene_sets = sets), error = identity)
    if (inherits(result, "error")) {
      summary$status[i] <- "error"
      out$notes <- c(out$notes, tr("skipped", module, conditionMessage(result)))
      next
    }

    key <- if (batch) paste0("unknown_gsea_", module) else "unknown_gsea"
    tab <- result$table
    tab$leadingEdge <- vapply(tab$leadingEdge, paste, character(1L), collapse = ";")
    tab$unknown_module <- rep(module, nrow(tab))
    out$tables[[key]] <- tab
    out$tables[[paste0(key, "_ranks")]] <- data.frame(
      unknown_module = rep(module, length(result$ranks)), gene = names(result$ranks),
      loading = unname(result$ranks)
    )
    if (!batch) out$notes <- tr("gsea_loading", module)
    if (result$status == "ok") {
      out$plots[[key]] <- result$plot
      out$sizes[[key]] <- .ps_qb_plot_size("gsea", result$plot)
    }

    summary$status[i] <- result$status
    summary$tested[i] <- nrow(tab)
    evaluable <- is.finite(tab$NES) & is.finite(tab$padj)
    has_estimate <- any(evaluable)
    if (nrow(tab) && !has_estimate) summary$status[i] <- "no_evaluable_fdr"
    if (summary$status[i] != "ok") {
      reason <- switch(
        summary$status[i],
        no_evaluable_fdr = tr("gsea_no_fdr"),
        not_evaluable_no_pathways_after_overlap = tr("gsea_overlap"),
        ok_table_plot_failed = tr("gsea_plot_failed", result$parameters$plot_error_message %||% ""),
        result$parameters$error_message %||% result$status
      )
      out$notes <- c(out$notes, paste(module, reason))
    }
    if (!has_estimate) next

    # ps_gsea orders each module by adjusted P value, then absolute NES.
    hits <- which(evaluable & tab$padj < 0.05)
    summary$significant[i] <- length(hits)
    if (!length(hits)) next
    best <- hits[[1L]]
    summary$top_term[i] <- tab$pathway[best]
    summary$NES[i] <- tab$NES[best]
    summary$FDR[i] <- tab$padj[best]
  }
  if (batch) out$tables$unknown_gsea_summary <- summary
  out
}

###############################################################
############## Correlations and other plot types ##############
###############################################################

# Keep the largest finite contrast per pathway. Break ties in dictionary order.
.ps_qb_activity_order <- function(contrasts, known) {
  if (!length(contrasts$plot_delta)) return(numeric())
  delta <- contrasts$plot_delta
  delta[!is.finite(delta)] <- NA_real_
  index <- match(contrasts$pathway, known)
  ord <- order(-abs(delta), index, na.last = NA, method = "radix")
  ord <- ord[!duplicated(index[ord])]
  stats::setNames(delta[ord], known[index[ord]])
}

.ps_qb_correlation <- function(values, contrasts, key, zh) {
  mat <- values$matrix
  pairs <- values$pairs
  ecdf <- key == "ecdf"
  notes <- character()
  p <- NULL
  if (!any(is.finite(pairs$r))) {
    notes <- if (zh) "\u6ca1\u6709\u53ef\u4f30\u8ba1\u7684\u76f8\u5173\u7cfb\u6570\u3002\u6bcf\u5bf9\u901a\u8def\u81f3\u5c11\u9700\u8981\u4e09\u4e2a\u6709\u6548\u6837\u672c\u4e14\u53d6\u503c\u6709\u53d8\u5316\u3002" else
      "No finite correlations. Each pair needs at least three usable samples and variation in both pathways."
  } else if (ecdf) {
    p <- .ps_pcor_draw_pathway_corr(mat, pairs, "ecdf", NULL, theme_yting()) +
      ggplot2::labs(title = "Absolute Activity correlations",
                    subtitle = "Pearson correlations across both groups, all eligible Known pairs")
  } else {
    ranked <- .ps_qb_activity_order(contrasts, colnames(mat))
    ids <- utils::head(names(ranked), 8L)
    if (length(ids) < 2L) {
      notes <- if (zh) "\u76f8\u5173\u56fe\u81f3\u5c11\u9700\u8981\u4e24\u6761\u5df2\u6392\u5e8f\u7684 Known \u901a\u8def\u3002" else
        "Correlation heatmaps need at least two ranked Known pathways."
    } else {
      shown <- mat[ids, ids, drop = FALSE]
      p <- .ps_pcor_draw_pathway_corr(shown, pairs, "matrix", NULL, theme_yting()) +
        ggplot2::labs(title = "Activity correlations", subtitle = sprintf(
          "Pearson correlations across both groups\nTop %d of %d eligible Known pathways by absolute mean Activity difference",
          length(ids), ncol(mat))) +
        ggplot2::theme(plot.title.position = "plot", legend.location = "plot",
                       legend.key.width = ggplot2::unit(0.3, "in"))
    }
  }
  out <- .ps_qb_view(key, p, pairs, .ps_qb_plot_size(key, p), notes)
  out$tables[[paste0(key, "_filter")]] <- values$filter
  out
}

.ps_qb_gene_label <- function(test, fdr) {
  if (test == "none") return("none")
  if (fdr) "fdr" else "p"
}

.ps_qb_markers <- function(psobj, metadata, group.by, group.1, group.2, paired_by, pathway,
                           method = "none") {
  # limma borrows information across all genes, even when BH is pathway-specific.
  expression <- psobj$analysis_expression
  if (method != "limma") {
    members <- .ps_fm_select_marker_genes(
      .ps_fm_marker_gene_sets(psobj), expression, pathway, NULL
    )
    psobj$analysis_expression <- expression[rownames(expression) %in% members, , drop = FALSE]
  }
  markers <- ps_find_markers(
    psobj, metadata, group.by = group.by, group.1 = group.1, group.2 = group.2,
    paired_by = paired_by, pathway = pathway, method = method,
    interval_features = character(), adjustment_scope = "selected"
  )
  markers$table$n_ps_expression_genes <- nrow(expression)
  markers
}

.ps_qb_extra <- function(key, psobj, metadata, group.by, group.1, group.2,
                         paired_by, pathway, language, markers = NULL,
                         sample_test = "none", sample_fdr = FALSE, gsea_module = NULL,
                         gsea_gene_sets = "fitted", report = message) {
  zh <- identical(language, "zh")
  paired <- !is.null(paired_by)
  if (key %in% c("quadrants", "observed")) {
    return(.ps_qb_market(psobj, metadata, group.by, group.1, group.2, paired,
                         pathway, key == "quadrants", zh))
  }
  if (key == "gsea") {
    return(.ps_qb_unknown_gsea(psobj, language, gsea_module, gsea_gene_sets))
  }
  if (key == "share") {
    tr <- .ps_qb_text(language)
    effects <- .ps_qb_attempt("known_share_difference", tr, report, ps_pathway_plot(
      psobj, metadata, group.by = group.by, group.1 = group.1, group.2 = group.2,
      paired_by = paired_by, measure = "known_share",
      diff_stat = "mean", test = "none", top_n = 8L
    ))
    samples <- .ps_qb_attempt("known_share_samples", tr, report, ps_pathway_plot(
      psobj, metadata, group.by = group.by, group.1 = group.1, group.2 = group.2,
      paired_by = paired_by, measure = "known_share", pathways = pathway,
      type = "delta", plot_type = "boxplot", test = sample_test, use_fdr = sample_fdr
    ))
    return(list(
      plots = Filter(Negate(is.null), list(
        known_share_difference = effects, known_share_samples = samples
      )),
      tables = Filter(Negate(is.null), list(
        known_share_difference = attr(effects, "ps_data", exact = TRUE),
        known_share_samples = attr(samples, "ps_plot_data", exact = TRUE)
      )),
      sizes = list(known_share_difference = .ps_qb_plot_size("share_difference", effects),
                   known_share_samples = .ps_qb_plot_size("share_samples", samples))
    ))
  }
  if (key == "genes") {
    if (is.null(markers)) {
      markers <- .ps_qb_markers(psobj, metadata, group.by, group.1, group.2, paired_by, pathway)
    }
    view <- ps_gene_plot(markers, pathway = pathway, type = "lollipop",
                         output = "both", top_n = 10L, label = "effect")
    size <- .ps_qb_plot_size("gene_lollipop", view$plot)
    return(.ps_qb_view("gene_difference", view$plot, view$table, size))
  }

  groups <- factor(metadata[[group.by]], levels = c(group.2, group.1))
  if (key %in% c("stack", "ledger", "dumbbell")) {
    meta <- data.frame(Sample = rownames(metadata), condition = groups)
    view <- ps_share_stack_plot(
      psobj$fit, meta = meta, group.by = "condition", group.1 = group.1,
      group.2 = group.2, display = key, n_top = 8L, denominator = "known",
      label_categories = FALSE
    )
    p <- if (key == "stack") view$allpath else view$known_only
    tab <- as.data.frame(p$data)
    if (key == "dumbbell") {
      p <- p + ggplot2::labs(title = "Leading pathways by mean Known Share") +
        ggplot2::theme(plot.title.position = "plot", legend.location = "plot",
                       plot.margin = ggplot2::margin(5, 14, 5, 5))
    }
    return(.ps_qb_view(paste0("share_", key), p, tab, .ps_qb_plot_size(key, p)))
  }
  if (key == "phenotype") {
    # The native phenotype heatmap does not fit paired effects. Supplying
    # repeated identities activates its descriptive-only inference guard.
    if (paired) metadata$patient_id <- metadata[[paired_by]]
    metadata$condition <- groups
    view <- ps_phenotype_plot(
      psobj, metadata, group.by = "condition", phenotype_type = "categorical",
      top_n = 12L, use_fdr = TRUE, output = "both"
    )
    notes <- character()
    if (paired) {
      view$plot <- view$plot + ggplot2::labs(subtitle = "Descriptive Pearson correlation across samples")
    } else {
      reasons <- view$table$inference_reason
      ids <- grep("^(missing|repeated)_", reasons, value = TRUE)
      if (length(ids)) notes <- .ps_qb_identity_note(.ps_qb_text(language), ids[1L])
    }
    return(.ps_qb_view(key, view$plot, view$table, .ps_qb_plot_size(key, view$plot), notes))
  }
  if (key %in% c("composition", "unknown")) {
    if (key == "unknown" && !length(ps_pathways(psobj, "unknown"))) {
      return(list(notes = if (zh) "\u672c\u6b21\u62df\u5408\u672a\u4fdd\u7559 Unknown \u6a21\u5757\u3002" else
        "The fit retained no Unknown modules."))
    }
    metadata[[group.by]] <- groups
    view <- if (key == "composition") {
      ps_overview_plot(psobj, metadata, group.by = group.by, type = key,
                       top_n = 8L, output = "both")
    } else {
      ps_overview_plot(psobj, metadata, group.by = group.by, type = key, output = "both")
    }
    size <- c(attr(view$plot, "ps_recommended_width_in"),
              attr(view$plot, "ps_recommended_height_in"))
    return(.ps_qb_view(key, view$plot, view$table, size))
  }
  stop("Unsupported quick bulk plot: ", key, call. = FALSE)
}

#####################################################################
############## Condition cost and signed contributions ##############
#####################################################################

# Keep the original sample axis for both the single target and ranked comparisons.
.ps_qb_cost <- function(key, psobj, metadata, group.by, group.1, group.2,
                        paired_by, pathway, ranked, language,
                        top_n = 8L, prefilter = NULL, scope = "known") {
  key <- match.arg(key, c("cc", "cc_rank"))
  text <- function(en, zh) if (identical(language, "zh")) zh else en
  solve <- function(target) {
    ps_condition_cost(psobj, target, b = 0, metadata = metadata,
                      group.by = group.by, group.1 = group.1, group.2 = group.2)
  }
  roles <- psobj$fit$component_roles
  known <- roles$component[roles$role == "known"]

  if (key == "cc_rank" && scope == "known_unknown") {
    role <- .ps_fap_read_component_roles(psobj$fit, colnames(psobj$analysis_activity))
    role <- role[role %in% c("known", "unknown")]
    ids <- names(role)
    # Use the same aligned group means and complete pairs as the pathway plot.
    activity <- psobj$analysis_activity[rownames(metadata), ids, drop = FALSE]
    tab <- .ps_pcon_gene_contrast_table(
      activity, metadata, group.by, group.2, group.1, paired_by, test = "none"
    )$table
    ranked <- data.frame(pathway = tab$gene, plot_delta = tab$delta)
    return(.ps_qb_cc_rank(ranked, ids, solve, text, top_n, prefilter, unname(role)))
  }
  if (key == "cc_rank") {
    return(.ps_qb_cc_rank(ranked, known, solve, text, top_n, prefilter))
  }
  if (length(pathway) != 1L || !pathway %in% known) {
    stop(text("Select one fitted Known pathway for condition cost.",
              "\u8bf7\u9009\u62e9\u4e00\u6761\u5df2\u62df\u5408\u7684 Known \u901a\u8def\u8ba1\u7b97 condition cost\u3002"),
         call. = FALSE)
  }

  result <- solve(pathway)
  summary <- .ps_qb_cc_summary(result, pathway)
  summary$comparison_group <- group.1
  summary$reference_group <- group.2
  summary$paired_by <- if (is.null(paired_by)) NA_character_ else paired_by
  tables <- list(cc_summary = summary)
  objects <- list(cc_result = result)
  if (!identical(result$status, "ok")) {
    note <- sprintf(text(
      "Condition cost for %s could not be certified (%s). See cc_summary.csv.",
      "%s \u7684 condition cost \u672a\u80fd\u83b7\u5f97\u6570\u503c\u8ba4\u8bc1\uff08%s\uff09\u3002\u8bf7\u67e5\u770b cc_summary.csv\u3002"
    ), pathway, result$status)
    return(list(plots = NULL, tables = tables, sizes = NULL, objects = objects,
                notes = note))
  }

  genes <- ps_condition_gene(result, detail = "gene")
  samples <- ps_condition_gene(result, detail = "sample")
  components <- ps_condition_pathway(result, view = "absolute", exclude_target = FALSE)
  sample_ids <- names(samples$delta_sample)
  sample_table <- data.frame(
    sample_id = sample_ids,
    group = .ps_iu_as_id(metadata[sample_ids, group.by]),
    kappa_sample = unname(samples$delta_sample),
    contrast_weight = unname(result$contrast_weights[sample_ids]),
    stringsAsFactors = FALSE
  )
  if (!is.null(paired_by)) {
    sample_table$pair_id <- as.character(metadata[sample_ids, paired_by])
  }
  summary$gene_status <- genes$status
  summary$sample_status <- samples$status
  summary$gene_ratio_status <- genes$ratio_status
  summary$gene_sum_error <- genes$gene_sum_error
  summary$sample_sum_error <- samples$sample_sum_error
  summary$contribution_sum_tolerance <- genes$sum_tolerance
  target <- components[components$is_target, , drop = FALSE]
  summary$baseline_activity_contrast <- target$baseline_contrast
  summary$constrained_activity_contrast <- target$constrained_contrast
  tables <- list(cc_summary = summary, cc_genes = genes$signed_rank,
                 cc_samples = sample_table, cc_components = components)

  subtitle <- paste(.ps_ph_short_component_names(pathway), "|",
                    sprintf("CC = %s", format(result$delta_point, digits = 5L, trim = TRUE)))
  plots <- list()
  if (identical(genes$status, "ok")) {
    plots$cc_genes <- .ps_qb_cc_signed_plot(
      genes$signed_rank$gene, genes$signed_rank$kappa_g, "Gene contributions",
      "Change in residual sum of squares", subtitle, italic = TRUE
    )
  }
  if (identical(samples$status, "ok")) {
    plots$cc_samples <- .ps_qb_cc_signed_plot(
      sample_table$sample_id, sample_table$kappa_sample, "Sample contributions",
      "Change in residual sum of squares", subtitle
    )
  }
  other <- components[!components$is_target, , drop = FALSE]
  if (nrow(other)) {
    plots$cc_components <- .ps_qb_cc_signed_plot(
      other$component, other$effect, "Changes in other fitted components",
      "Change in Activity contrast", subtitle,
      labels = .ps_ph_short_component_names(other$component)
    )
  }

  notes <- sprintf(text("Condition cost for %s: %s.",
                        "%s \u7684 condition cost \u4e3a %s\u3002"),
                   pathway, format(result$delta_point, digits = 5L, trim = TRUE))
  if (!identical(genes$status, "ok") || !identical(samples$status, "ok")) {
    notes <- c(notes, text(
      "Some contributions did not pass the numerical sum check. See cc_summary.csv.",
      "\u90e8\u5206\u8d21\u732e\u672a\u901a\u8fc7\u6570\u503c\u52a0\u603b\u6838\u5bf9\u3002\u8bf7\u67e5\u770b cc_summary.csv\u3002"
    ))
  }
  if (!is.null(paired_by)) {
    notes <- c(notes, text(
      "Condition cost sets the mean of the within-pair Activity differences to zero.",
      "Condition cost \u5c06\u914d\u5bf9\u5185 Activity \u5dee\u503c\u7684\u5747\u503c\u8bbe\u4e3a\u96f6\u3002"
    ))
  }
  list(plots = plots, tables = tables, sizes = lapply(plots, .ps_qb_plot_size, kind = "cc"),
       objects = objects, notes = notes)
}

.ps_qb_cc_summary <- function(result, pathway) {
  if (inherits(result, "error")) {
    return(data.frame(pathway = pathway, condition_status = "error",
                      condition_reason = conditionMessage(result), condition_cost = NA_real_,
                      numerical_lower = NA_real_, numerical_upper = NA_real_))
  }
  data.frame(
    pathway = pathway, condition_status = result$status, condition_reason = result$reason,
    condition_cost = result$delta_point,
    numerical_lower = result$delta_interval[["lower"]],
    numerical_upper = result$delta_interval[["upper"]],
    stringsAsFactors = FALSE
  )
}

.ps_qb_check_cc_limits <- function(top_n, prefilter) {
  if (!.ps_u_is_positive_integer(top_n) || !is.null(dim(top_n))) {
    stop("cc_rank_top_n must be a positive integer.", call. = FALSE)
  }
  if (!is.null(prefilter) &&
      (!.ps_u_is_positive_integer(prefilter) || !is.null(dim(prefilter)))) {
    stop("cc_rank_prefilter must be NULL or a positive integer.", call. = FALSE)
  }
}

.ps_qb_cc_rank <- function(ranked, programs, solve, text, top_n = 8L, prefilter = NULL,
                           role = NULL) {
  programs <- unique(as.character(programs))
  activity <- .ps_qb_activity_order(ranked, programs)
  eligible <- names(activity)
  selected <- if (is.null(prefilter)) eligible else utils::head(eligible, prefilter)
  delta <- unname(activity[programs])
  ranks <- data.frame(
    pathway = programs, condition_status = ifelse(is.na(delta), "not_evaluable", "not_selected"),
    condition_reason = ifelse(is.na(delta), "No finite Activity contrast", "Outside Activity prefilter"),
    condition_cost = NA_real_, numerical_lower = NA_real_, numerical_upper = NA_real_,
    activity_mean_difference = delta, activity_selection_rank = match(programs, eligible)
  )
  if (!is.null(role)) ranks$role <- role

  # Keep only the summary of each solve. Write the results back in one pass.
  if (length(selected)) {
    summaries <- lapply(selected, function(target) {
      result <- tryCatch(solve(target), error = identity)
      .ps_qb_cc_summary(result, target)
    })
    costs <- do.call(rbind, summaries)
    ranks[match(selected, programs), names(costs)] <- costs
  }
  missing_cost <- ranks$condition_status == "ok" & !is.finite(ranks$condition_cost)
  ranks$condition_status[missing_cost] <- "not_evaluable"
  ranks$condition_reason[missing_cost] <- "No finite condition cost"
  certified <- ranks$condition_status == "ok"
  score <- ranks$condition_cost
  score[!certified] <- NA_real_
  ranks$cc_rank <- rank(-score, ties.method = "first", na.last = "keep")
  ranks <- ranks[order(ranks$cc_rank, ranks$activity_selection_rank), , drop = FALSE]
  n_certified <- sum(certified)
  plotted <- utils::head(ranks, min(top_n, n_certified))
  scope <- if (is.null(role)) sprintf("%d Known", nrow(ranks)) else
    sprintf("%d Known + %d Unknown", sum(role == "known"), sum(role == "unknown"))
  counts <- sprintf("%s | %d attempted | %d certified | %d shown",
                    scope, length(selected), n_certified, nrow(plotted))
  plots <- NULL
  if (n_certified) {
    labels <- .ps_ph_short_component_names(plotted$pathway)
    title <- "Known pathways ranked by condition cost"
    if (!is.null(role)) {
      title <- "Known pathways and Unknown modules ranked by condition cost"
      labels <- paste0(labels, " [", tools::toTitleCase(plotted$role), "]")
    }
    if (!is.null(prefilter)) title <- "Condition cost after screening by absolute mean Activity difference"
    plots <- list(cc_rank = .ps_qb_cc_plot(
      plotted$pathway, plotted$condition_cost, title,
      "Condition cost (change in residual sum of squares)", counts, labels = labels
    ))
  }
  note <- text(
    paste0("cc_rank.csv: ", counts),
    sprintf("cc_rank.csv: %s | \u5c1d\u8bd5\u8ba1\u7b97 %d | \u8ba4\u8bc1\u901a\u8fc7 %d | \u5c55\u793a %d",
            scope, length(selected), n_certified, nrow(plotted))
  )
  if (!is.null(prefilter)) {
    note <- c(note, sprintf(text(
      "Activity prefilter: up to %d programs by absolute mean difference.",
      "\u6309 Activity \u5747\u503c\u5dee\u7684\u7edd\u5bf9\u503c\u9884\u7b5b\u524d %d \u9879\u3002"
    ), prefilter))
  }
  list(plots = plots, tables = list(cc_rank = ranks),
       sizes = if (is.null(plots)) NULL else lapply(plots, .ps_qb_plot_size, kind = "cc"),
       objects = NULL, notes = note)
}

.ps_qb_cc_signed_plot <- function(id, value, title, axis, subtitle, labels = id,
                                  italic = FALSE) {
  positive <- which(value > 0)
  negative <- which(value < 0)
  selected <- c(
    utils::head(positive[order(-value[positive], id[positive], method = "radix")], 8L),
    utils::head(negative[order(value[negative], id[negative], method = "radix")], 8L)
  )
  if (!length(selected)) selected <- utils::head(which(value == 0), 8L)
  selected <- selected[order(-value[selected], id[selected], method = "radix")]
  .ps_qb_cc_plot(id[selected], value[selected], title, axis, subtitle,
                 labels = labels[selected], italic = italic)
}

.ps_qb_cc_plot <- function(id, value, title, axis, subtitle, labels = id,
                           italic = FALSE) {
  labels <- stats::setNames(.ps_ph_wrap_labels(labels, 30L), id)
  data <- data.frame(
    id = factor(id, levels = rev(id)),
    value = value,
    sign = ifelse(value < 0, "decrease", "increase")
  )
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$value, y = .data$id)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35, colour = "#777777") +
    ggplot2::geom_col(ggplot2::aes(fill = .data$sign), width = 0.7) +
    ggplot2::scale_fill_manual(values = c(increase = "#345F9C", decrease = "#C0553C"),
                               guide = "none") +
    ggplot2::scale_x_continuous(labels = function(x) {
      sub("^-", "\u2212", scales::label_number()(x))
    }) +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::labs(x = axis, y = NULL, title = .ps_ph_wrap_labels(title, 60L),
                  subtitle = .ps_ph_wrap_labels(subtitle, 65L)) +
    .ps_ph_plot_theme(base_size = 9) +
    ggplot2::theme(plot.title.position = "plot",
                   plot.margin = ggplot2::margin(3, 14, 3, 3),
                   axis.text.y = ggplot2::element_text(face = if (italic) "italic" else "plain"))
  if (any(value == 0)) {
    plot <- plot + ggplot2::geom_point(data = data[value == 0, , drop = FALSE],
                                      shape = 15, size = 1, colour = "#4D4D4D")
  }
  attr(plot, "ps_row_labels") <- labels
  plot
}

############################################################
############## Output files and replay script ##############
############################################################

# Keep optional plots and exports independent of the fit and of each other.
.ps_qb_attempt <- function(key, tr, report, expr, file = NULL) {
  tryCatch({
    value <- force(expr)
    if (!is.null(file) && !isTRUE(file.size(file) > 0)) {
      stop(tr("output_save_failed", basename(file)), call. = FALSE)
    }
    value
  }, error = function(e) {
    if (!is.null(file) && file.exists(file)) unlink(file)
    report(tr("skipped", key, conditionMessage(e)))
    NULL
  })
}

.ps_qb_quartz <- function() {
  Sys.info()[["sysname"]] == "Darwin" && isTRUE(capabilities("aqua"))
}

.ps_qb_quartz_pdf <- function(filename, ...) {
  grDevices::quartz(type = "pdf", file = filename, ...)
}

.ps_qb_pdf_device <- function(plot) {
  if (.ps_qb_quartz()) return(.ps_qb_quartz_pdf)
  if (!capabilities("cairo")) {
    warning("Cairo is unavailable. Some symbols may display incorrectly in PDF output.",
            call. = FALSE)
    return(grDevices::pdf)
  }
  if (.Platform$OS.type != "windows") return(grDevices::cairo_pdf)

  # Windows Cairo can embed empty glyphs for Chinese labels in the default font.
  fields <- Filter(function(x) is.character(x) || is.factor(x), c(plot$labels, plot$data))
  labels <- unlist(lapply(fields, as.character), use.names = FALSE)
  if (!any(grepl("\\p{Han}", labels, perl = TRUE))) return(grDevices::cairo_pdf)
  function(filename, ...) grDevices::cairo_pdf(filename, family = "Microsoft YaHei", ...)
}

.ps_qb_save_plot <- function(plot, file, size, device, tr) {
  # Graphics devices interpret % in a path as a page number format.
  path <- file
  if (grepl("%", file, fixed = TRUE)) {
    path <- tempfile(fileext = paste0(".", tools::file_ext(file)))
    on.exit(unlink(path))
  }
  ggplot2::ggsave(path, plot = plot, device = device, width = size[1L],
                  height = size[2L], dpi = 600, bg = "white")
  if (path != file && !file.copy(path, file)) {
    stop(tr("output_save_failed", file), call. = FALSE)
  }
}

.ps_qb_write_pptx <- function(plot, file, size) {
  previous_devices <- grDevices::dev.list()
  previous_active <- grDevices::dev.cur()
  on.exit({
    for (device in setdiff(grDevices::dev.list(), previous_devices)) {
      grDevices::dev.off(device)
    }
    if (previous_active %in% grDevices::dev.list()) {
      grDevices::dev.set(previous_active)
    }
  }, add = TRUE, after = FALSE)
  # Some exporters draw on the active device while measuring the plot.
  grDevices::pdf(file = NULL)
  suppressMessages(utils::capture.output(export::graph2ppt(
    x = plot, file = file, width = size[1L], height = size[2L],
    margins = 0, vector.graphic = TRUE, upscale = FALSE, append = FALSE
  )))
}

.ps_qb_write_output <- function(output_dir, psobj, aligned, prepared, output, options,
                                tr, report, get_notes, summary_file, fit_note, split_error = NULL) {
  stage <- tempfile(".PS_results_", tmpdir = dirname(output_dir))
  if (!dir.create(stage, showWarnings = FALSE)) {
    stop(tr("output_stage_failed", output_dir), call. = FALSE)
  }
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  csv <- function(x, name) utils::write.csv(x, file.path(stage, paste0(name, ".csv")),
                                           row.names = FALSE, fileEncoding = "UTF-8")
  # Keep fitted component names intact and use the same ID header in both files.
  components <- colnames(psobj$analysis_activity)
  id_header <- make.unique(c(components, "sample_id"))[length(components) + 1L]
  sample_table <- function(x) {
    tab <- data.frame(sample_id = rownames(x), x, row.names = NULL, check.names = FALSE)
    names(tab)[1L] <- id_header
    tab
  }
  if (!is.null(prepared)) {
    saveRDS(psobj, file.path(stage, "ps_result.rds"))
    saveRDS(psobj$gene_sets, file.path(stage, "gene_sets_used.rds"))
    csv(prepared$filter, "gene_filter")
    if (!is.null(prepared$tmm)) csv(prepared$tmm, "TMM_factors")
  }
  csv(sample_table(psobj$analysis_activity), "Activity")
  csv(sample_table(ps_known_coefficient_share(psobj)), "known_share_percent")
  if (!is.null(attr(aligned, "ps_grouping"))) {
    csv(.ps_qb_split_table(aligned), "grouping")
    aligned[c("ps_value", "ps_group")] <- NULL
  }
  utils::write.csv(aligned, file.path(stage, "aligned_metadata.csv"),
                   row.names = FALSE, fileEncoding = "UTF-8", na = "")
  for (name in names(output$tables)) {
    file <- file.path(stage, paste0(name, ".csv"))
    .ps_qb_attempt(basename(file), tr, report, csv(output$tables[[name]], name), file)
  }
  for (name in names(output$objects)) {
    file <- file.path(stage, paste0(name, ".rds"))
    .ps_qb_attempt(basename(file), tr, report, saveRDS(output$objects[[name]], file), file)
  }
  plots <- output$plots
  dimensions <- output$sizes
  for (name in names(plots)) {
    size <- dimensions[[name]]
    for (ext in c("png", "pdf")) {
      file <- file.path(stage, paste0(name, ".", ext))
      device <- if (ext == "pdf") .ps_qb_pdf_device(plots[[name]]) else ext
      .ps_qb_attempt(basename(file), tr, report,
                     .ps_qb_save_plot(plots[[name]], file, size, device, tr), file)
    }
    if (options$pptx) {
      file <- file.path(stage, paste0(name, ".pptx"))
      .ps_qb_attempt(basename(file), tr, report, .ps_qb_write_pptx(plots[[name]], file, size), file)
    }
  }
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(stage, "sessionInfo.txt"))
  # source() must be able to read the comments in the current locale.
  record_text <- tr
  if (is.na(iconv(tr("record_title"), to = ""))) record_text <- .ps_qb_text("en")
  record <- if (is.null(prepared)) {
    record_text("record_reuse")
  } else {
    c(record_text("record_title"), record_text("record_output"), record_text("record_seed"),
      record_text("record_sets", psobj$gene_sets_source$source))
  }
  # Scale subnormal cutoffs before writing them to avoid rounding to zero.
  cutoff <- options[["cutoff"]]
  use_hex <- !is.null(cutoff) && cutoff != 0
  if (use_hex && abs(cutoff) < .Machine$double.xmin) {
    options$cutoff <- call("*", cutoff / .Machine$double.xmin, quote(.Machine$double.xmin))
  }
  control <- c("keepNA", "keepInteger", "niceNames", "showAttributes",
               if (use_hex) "hexNumeric" else "digits17")
  record <- c(record, "choices <-", utils::capture.output(dput(options, control = control)))
  if (!is.null(prepared)) {
    sets_path <- file.path(output_dir, "gene_sets_used.rds")
    record <- c(record, paste0("choices$gene_sets <- readRDS(", deparse1(sets_path), ")"))
  }
  if (is.null(split_error)) {
    record <- c(record, "do.call(PathwaySpectra::ps_quick_bulk, choices)")
    writeLines(enc2utf8(record), file.path(stage, "run_record.R"), useBytes = TRUE)
  }
  if (!is.null(split_error)) {
    # Keep the fit and a plain-text record, without an executable invalid split.
    summary <- c(fit_note, conditionMessage(split_error), "", deparse(options))
    writeLines(enc2utf8(summary), file.path(stage, "output_summary.txt"), useBytes = TRUE)
  } else if (summary_file || length(get_notes())) {
    summary <- c(fit_note, tr("results", output_dir),
                 tr("requested", paste(options$plots, collapse = ", ")),
                 tr("target", options$pathway), get_notes(),
                 tr("saved", paste(list.files(stage), collapse = ", ")))
    writeLines(enc2utf8(summary), file.path(stage, "output_summary.txt"), useBytes = TRUE)
  }
  if (file.exists(output_dir) || !file.rename(stage, output_dir)) {
    stop(tr("output_save_failed", output_dir), call. = FALSE)
  }
}
