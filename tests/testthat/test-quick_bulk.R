test_that("the paired contrast preserves row order and reports excluded samples in sequence", {
  metadata <- data.frame(
    Group = c("Post", "Unrelated", "Pre", "Post", "Pre", "Pre", "Post"),
    Subject = c("B", "U", "A", NA, "C", "B", "A"),
    row.names = paste0("s", seq_len(7L))
  )
  messages <- character()
  retained <- withCallingHandlers(
    .ps_qb_comparison(metadata, "Group", "Pre", "Post", "Subject", .ps_qb_text("en")),
    message = function(condition) {
      messages <<- c(messages, trimws(conditionMessage(condition)))
      invokeRestart("muffleMessage")
    }
  )

  expect_identical(retained, metadata[c(1L, 3L, 6L, 7L), , drop = FALSE])
  expect_identical(messages, c(
    "Samples outside this comparison: 1.",
    "Samples without a complete pair in this comparison: s4, s5."
  ))
})

test_that("an unmatched quote cannot silently swallow the remaining rows", {
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path), add = TRUE)
  read_input <- function(lang) .ps_qb_read_table(path, "metadata", .ps_qb_text(lang), lang)
  for (i in c(1L, 12L)) {
    writeLines(c("sample,group", paste0("s", seq_len(i), ",A"), 'x,"B', "y,C"), path)
    expect_error(read_input("en"), "unmatched double quote")
    expect_error(read_input("zh"), "\u53cc\u5f15\u53f7")
  }
  writeLines(c("sample,group", 's1,"A,""B"""', 's2,"NA"'), path)
  expect_identical(read_input("en")$group, c('A,"B"', "NA"))
})

test_that("missing pair IDs cannot create artificial pairs or change group labels", {
  translate <- .ps_qb_text("en")
  meta <- data.frame(Group = rep(c("NA", "Drug"), each = 12L), donor = rep(paste0("P", 1:12), 2L))
  keep <- meta[!meta$donor %in% c("P3", "P8"), ]
  for (missing_id in c("NA", " NA ", "", " ", "\u3000", "\u00a0NA\u00a0", NA_character_)) {
    meta$donor[c(3, 20)] <- missing_id
    retained <- suppressMessages(.ps_qb_comparison(meta, "Group", "NA", "Drug", "donor", translate))
    expect_identical(retained, keep)
  }
})

test_that("independent contrasts tolerate blank patient IDs and reject repeated nonblank IDs", {
  metadata <- data.frame(Group = c("Post", "Pre", "Post", "Pre"))
  translate <- .ps_qb_text("en")
  expect_identical(
    .ps_qb_comparison(metadata, "Group", "Pre", "Post", NULL, translate), metadata
  )
  metadata$patient_id <- c(NA_character_, "", "P1", "P2")
  expect_identical(
    .ps_qb_comparison(metadata, "Group", "Pre", "Post", NULL, translate), metadata
  )
  metadata$patient_id[1:2] <- c("NA", " NA ")
  expect_identical(
    .ps_qb_comparison(metadata, "Group", "Pre", "Post", NULL, translate), metadata
  )
  metadata$patient_id[4L] <- "P1"
  error <- tryCatch(
    .ps_qb_comparison(metadata, "Group", "Pre", "Post", NULL, translate),
    error = identity
  )
  expect_s3_class(error, "simpleError")
  expect_identical(
    conditionMessage(error), "Repeated patient_id values require pairing or one sample per patient."
  )
  expect_null(conditionCall(error))

  for (id in c(" P1", "\u3000P1", "P1\u00a0")) {
    metadata$patient_id[4L] <- id
    expect_error(
      .ps_qb_comparison(metadata, "Group", "Pre", "Post", NULL, translate),
      "Repeated patient_id"
    )
  }
})

test_that("matching pair IDs retain their original spacing on both sides", {
  meta <- data.frame(group = rep(c("a", "b"), each = 4),
                     pair = rep(c("P1", "P\u00a01", "P3", "P4"), 2))
  compare <- function(data) {
    .ps_qb_comparison(data, "group", "a", "b", "pair", .ps_qb_text("en"))
  }
  for (id in c("P1\u3000", "\u00a0P1")) {
    meta$pair[5] <- id
    expect_error(compare(meta), "leading or trailing whitespace")
    meta$pair[1] <- id
    expect_identical(compare(meta), meta)
    meta$pair[1] <- "P1"
  }
})

test_that("missing patient IDs keep basic and Share plots descriptive", {
  fit <- fit_small_bulk()
  ids <- rownames(fit$analysis_activity)
  meta <- data.frame(arm = rep(c("ref", "cmp"), each = 3L),
                     patient_id = c(NA, " ", "NA", ids[4:6]), row.names = ids)
  tr <- .ps_qb_text("en")
  expect_message(
    stats <- .ps_qb_sample_test(tr, FALSE, fit, meta, "wilcoxon", TRUE, ask = FALSE),
    "without P values.*patient_id"
  )
  expect_identical(stats, list(test = "none", fdr = FALSE))
  options <- list(group.by = "arm", group.1 = "cmp", group.2 = "ref", plots = c("basic", "share"),
                  pathway = "A", sample_test = stats$test, sample_fdr = stats$fdr, language = "en")
  effects <- ps_pathway_plot(fit, meta, group.by = "arm", group.1 = "cmp", group.2 = "ref",
                             test = "none")
  out <- suppressMessages(.ps_qb_render_plots(fit, meta, effects, options, tr, message))
  expect_setequal(names(out$plots), c("pathway_effects", "pathway_samples", "pathway_genes",
                                      "known_share_difference", "known_share_samples"))
  expect_false(any(endsWith(names(out$tables), "_statistics")))
  expect_message(
    share <- .ps_qb_extra("share", fit, meta, "arm", "cmp", "ref", NULL, "A", "en",
                          sample_test = "wilcoxon"),
    "known_share_samples"
  )
  expect_named(share$plots, "known_share_difference")
  expect_identical(share$tables$known_share_difference, out$tables$known_share_difference)
})

test_that("conflicting identities keep paired sample plots descriptive in both languages", {
  fit <- tempfile(fileext = ".rds")
  saveRDS(fit_small_bulk(), fit)
  samples <- data.frame(id = paste0("s", 1:6), group = rep(c("pre", "post"), each = 3),
                        pair = rep(1:3, 2))
  cases <- list(en = transform(samples, donor = rep(c("A", "A", "B"), 2)),
                zh = transform(samples, mouse = "C57BL/6"))
  for (lang in names(cases)) {
    metadata <- tempfile(fileext = ".csv")
    utils::write.csv(cases[[lang]], metadata, row.names = FALSE)
    messages <- testthat::capture_messages(result <- ps_quick_bulk(
      fit_rds = fit, metadata = metadata, sample_column = "id", group.by = "group",
      group.1 = "post", group.2 = "pre", paired_by = "pair", pathway = "A",
      plots = c("basic", "share"), sample_test = "wilcoxon", sample_fdr = TRUE,
      language = lang, pptx = FALSE, output_dir = tempfile("paired-")
    ))
    note <- if (lang == "en") "donor.*multiple pairs" else "mouse.*\u591a\u4e2a\u914d\u5bf9"
    expect_length(grep(note, messages), 1L)
    expect_setequal(names(result$plots), c("pathway_effects", "pathway_samples", "pathway_genes",
                                            "known_share_difference", "known_share_samples"))
    expect_length(list.files(result$output_dir, "_statistics\\.csv$"), 0L)
    p <- unlist(lapply(result$plots, \(plot) attr(plot, "ps_data")$p_value))
    expect_equal(sum(is.finite(p)), 0)
  }
})

test_that("phenotype exports report missing IDs once, even with sample plots", {
  run <- quick_bulk_test_inputs("log2")
  fit <- tempfile(fileext = ".rds")
  saveRDS(fit_small_bulk(), fit)
  meta <- utils::read.delim(run$args$metadata, check.names = FALSE)
  meta$Subject <- c(NA, letters[2:6])
  utils::write.table(meta, run$args$metadata, sep = "\t", row.names = FALSE)
  note <- .ps_qb_text("en")("check_identity", "Subject")

  for (plots in list("phenotype", c("basic", "phenotype"))) {
    messages <- testthat::capture_messages(result <- ps_quick_bulk(
      fit_rds = fit, metadata = run$args$metadata, sample_column = "Study ID",
      group.by = "Group", group.1 = "Post", group.2 = "Pre", paired_by = NULL,
      plots = plots, sample_test = "wilcoxon", language = "en", pptx = FALSE,
      output_dir = tempfile("phenotype-")
    ))
    summary <- readLines(file.path(result$output_dir, "output_summary.txt"), encoding = "UTF-8")
    expect_equal(sum(trimws(messages) == note), 1)
    expect_equal(sum(summary == note), 1)
    tab <- utils::read.csv(file.path(result$output_dir, "phenotype.csv"))
    expect_equal(sum(is.finite(tab$p_value)), 0)
  }
})

test_that("an invalid pathway is reported without a misleading fit failure", {
  run <- quick_bulk_test_inputs("log2")
  run$args$language <- "zh"
  run$args$pathway <- "not_in_dictionary"
  err <- tryCatch(suppressMessages(do.call(ps_quick_bulk, run$args)), error = identity)
  tr <- .ps_qb_text("zh")
  expect_identical(conditionMessage(err), tr("choice_invalid", "pathway", "A, B, C"))
})

test_that("normalized expression is returned as supplied without evaluating the groups", {
  expression <- matrix(
    1:4, nrow = 2L, dimnames = list(c("G1", "G2"), c("s1", "s2"))
  )
  for (input_type in c("cpm_tpm", "log2")) {
    prepared <- .ps_qb_prepare_expression(
      expression, input_type, groups = stop("groups should not be needed"),
      tr = .ps_qb_text("en")
    )
    expect_identical(prepared, list(
      expression = expression,
      filter = data.frame(gene_id = c("G1", "G2"), kept = c(TRUE, TRUE)),
      tmm = NULL
    ))
  }
})

test_that("TMM preserves the original edgeR factors without the rename notice", {
  skip_if_not_installed("edgeR")
  dge <- edgeR::DGEList(counts = small_bulk_input()$expression)
  original <- suppressMessages(edgeR::calcNormFactors(dge, method = "TMM"))
  expect_silent(observed <- .ps_tmm(dge))
  expect_identical(observed, original)
})

test_that("quick bulk counts reproduce the edgeR preprocessing and emit the complete bundle", {
  skip_if_not_installed("edgeR")
  run <- quick_bulk_test_inputs("counts")
  obtained <- suppressMessages(do.call(ps_quick_bulk, run$args))
  groups <- factor(rep(c("Pre", "Post"), each = 3L), levels = c("Pre", "Post"))
  y <- edgeR::DGEList(counts = run$input)
  keep <- edgeR::filterByExpr(y, group = groups)
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  cpm <- edgeR::cpm(y, log = FALSE, normalized.lib.sizes = TRUE)
  direct <- suppressMessages(ps_fit_bulk(cpm, run$args$gene_sets, species = "human",
                                         log = TRUE, seed = 1, num_cores = 1))
  expect_identical(rownames(obtained$metadata), colnames(run$input))
  expect_equal(obtained$psobj$analysis_activity, direct$analysis_activity)
  expect_identical(readRDS(file.path(obtained$output_dir, "ps_result.rds")), obtained$psobj)
  extensions <- c("csv", "png", "pdf")
  if (requireNamespace("export", quietly = TRUE)) extensions <- c(extensions, "pptx")
  expected <- c("ps_result.rds", "Activity.csv", "known_share_percent.csv",
                "aligned_metadata.csv", "gene_filter.csv", "TMM_factors.csv",
                "gene_sets_used.rds", "sessionInfo.txt", "run_record.R",
                as.vector(outer(c("pathway_effects", "pathway_samples", "pathway_genes"),
                                extensions, paste, sep = ".")))
  expect_setequal(list.files(obtained$output_dir), expected)
  effects <- attr(obtained$plots$pathway_effects, "ps_plot_data", exact = TRUE)
  expect_identical(obtained$pathway, as.character(effects$pathway[1L]))
  expect_equal(max(abs(effects$plot_delta)), abs(effects$plot_delta[1L]))
})

test_that("the two normalized branches apply the log2 transformation only once", {
  cpm <- quick_bulk_test_inputs("cpm_tpm")
  prelogged <- quick_bulk_test_inputs("log2")
  linear <- suppressMessages(do.call(ps_quick_bulk, cpm$args))
  logged <- suppressMessages(do.call(ps_quick_bulk, prelogged$args))
  expect_true(linear$psobj$provenance$log_applied)
  expect_false(logged$psobj$provenance$log_applied)
  expect_equal(linear$psobj$analysis_expression, logged$psobj$analysis_expression,
               tolerance = 1e-12)
  expect_false(file.exists(file.path(linear$output_dir, "TMM_factors.csv")))
  expect_false(file.exists(file.path(logged$output_dir, "TMM_factors.csv")))
})

test_that("two complete pairs suffice for a descriptive contrast and the record reruns", {
  run <- quick_bulk_test_inputs("cpm_tpm", independent_per_group = 2L)
  run$args$paired_by <- "Subject"
  paired <- suppressMessages(do.call(ps_quick_bulk, run$args))
  points <- attr(paired$plots$pathway_samples, "ps_plot_data", exact = TRUE)
  expect_setequal(as.character(points$pair), c("1", "2"))
  record_env <- new.env(parent = baseenv())
  rerun <- suppressMessages(source(file.path(paired$output_dir, "run_record.R"),
                                   local = record_env, encoding = "UTF-8")$value)
  grouping <- c("group.by", "group.2", "group.1")
  expect_identical(record_env$choices[grouping], run$args[grouping])
  expect_equal(rerun$psobj$activity, paired$psobj$activity)
  expect_equal(rerun$pathway, paired$pathway)
  expect_false(identical(rerun$output_dir, paired$output_dir))
  expect_true(file.exists(file.path(rerun$output_dir, "ps_result.rds")))
})

test_that("a preset run record reuses saved gene sets without the provider", {
  run <- quick_bulk_test_inputs("cpm_tpm")
  sets <- run$args$gene_sets
  run$args$gene_sets <- "hallmark"
  calls <- 0L
  testthat::local_mocked_bindings(
    .ps_gs_load_gene_sets = function(...) {
      calls <<- calls + 1L
      if (calls > 1L) stop("The preset provider is unavailable.")
      sets
    },
    .package = "PathwaySpectra"
  )
  original <- suppressMessages(do.call(ps_quick_bulk, run$args))
  record <- file.path(original$output_dir, "run_record.R")
  saved_sets <- readRDS(file.path(original$output_dir, "gene_sets_used.rds"))
  expect_identical(original$psobj$gene_sets_source$source, "hallmark")
  expect_match(paste(readLines(record), collapse = "\n"),
               "Original gene-set source: hallmark", fixed = TRUE)
  expect_identical(saved_sets, original$psobj$gene_sets)
  replay <- suppressMessages(source(record, local = new.env(parent = baseenv()),
                                    encoding = "UTF-8")$value)
  expect_identical(calls, 1L)
  # The local-list route records additional provenance. Check the definitions.
  expect_identical(lapply(replay$psobj$gene_sets, identity), lapply(saved_sets, identity))
  expect_identical(replay$psobj$gene_sets_source$sha256, original$psobj$gene_sets_source$sha256)
  expect_identical(replay$psobj$analysis_activity, original$psobj$analysis_activity)
  expect_identical(ps_known_coefficient_share(replay$psobj),
                   ps_known_coefficient_share(original$psobj))
  expect_identical(replay$pathway, original$pathway)
})

test_that("quick bulk reports the input problems before fitting", {
  mismatch <- quick_bulk_test_inputs("counts", missing_sample = TRUE)
  expect_error(do.call(ps_quick_bulk, mismatch$args),
               "Missing from metadata: s1. Missing from expression: sample-without-expression")
  excel <- quick_bulk_test_inputs("counts")
  excel$args$metadata <- "metadata.xlsx"
  expect_error(do.call(ps_quick_bulk, excel$args), "Save the metadata sheet as CSV.*chapter 19")
  small <- quick_bulk_test_inputs("counts", discordant_metadata = TRUE)
  expect_error(do.call(ps_quick_bulk, small$args), "at least two independent samples")
  small$args$paired_by <- "Subject"
  expect_error(do.call(ps_quick_bulk, small$args), "Repeated pairs: 2, 3")
  incomplete <- quick_bulk_test_inputs("counts", independent_per_group = 1L)
  incomplete$args$paired_by <- "Subject"
  expect_error(do.call(ps_quick_bulk, incomplete$args), "at least two complete pairs")
  fractional <- quick_bulk_test_inputs("counts", fractional = TRUE)
  expect_error(do.call(ps_quick_bulk, fractional$args), "Fractional counts found")
  if (!interactive()) expect_error(ps_quick_bulk(language = "en"), "without dialogs: expression, metadata")
})

test_that("quick bulk resolves the language and returns the selected console label", {
  expect_identical(.ps_qb_language("en", "zh_CN.UTF-8"), "en")
  expect_identical(.ps_qb_language("zh", "English_United States.utf8"), "zh")
  expect_identical(.ps_qb_language("auto", "Chinese (Simplified)_China.utf8"), "zh")
  expect_identical(.ps_qb_language("auto", c("", "zh_TW:en")), "zh")
  expect_identical(.ps_qb_language("auto", c("", "en_US:zh_CN")), "en")
  expect_identical(.ps_qb_language("auto", "fr_FR.utf8"), "en")
  expect_error(ps_quick_bulk(language = "fr"), "language must be")
  zh <- .ps_qb_text("zh")
  en <- .ps_qb_text("en")
  expect_identical(zh("ok"), "\u786e\u5b9a")
  expect_identical(en("cancel"), "Cancel")
  english <- function(prompt) "2"
  chinese <- function(prompt) ""
  expect_output(selected <- .ps_qb_console_choice(en, c("No", "Yes"), NULL, read = english),
                "2. Yes", fixed = TRUE)
  expect_identical(selected, "Yes")
  labels <- c(zh("no"), zh("yes"))
  expect_output(selected <- .ps_qb_console_choice(zh, labels, labels[[1L]], read = chinese),
                paste("1.", labels[[1L]]), fixed = TRUE)
  expect_identical(selected, "\u5426")
})

test_that("RStudio keeps graphical prompts when its base menu setting is disabled", {
  expect_true(.ps_qb_graphics_enabled(FALSE, "RStudio"))
  expect_false(.ps_qb_graphics_enabled(FALSE, "RTerm"))
  expect_true(.ps_qb_graphics_enabled(TRUE, "Rgui"))
})

test_that("Chinese and English runs share the same tables and retain their record language", {
  run <- quick_bulk_test_inputs("cpm_tpm")
  english <- suppressMessages(do.call(ps_quick_bulk, run$args))
  run$args$language <- "zh"
  run$args$output_dir <- file.path(dirname(run$args$output_dir), "chinese")
  expect_message(
    chinese <- do.call(ps_quick_bulk, run$args),
    enc2native("\u6b63\u5728\u62df\u5408\u901a\u8def"), fixed = TRUE
  )
  expect_identical(english$psobj$analysis_activity, chinese$psobj$analysis_activity)
  expect_identical(ps_known_coefficient_share(english$psobj), ps_known_coefficient_share(chinese$psobj))
  files <- list.files(english$output_dir, pattern = "\\.csv$")
  expect_true(all(file.exists(file.path(chinese$output_dir, files))))
  expect_true(all(unname(tools::md5sum(file.path(english$output_dir, files))) ==
                    unname(tools::md5sum(file.path(chinese$output_dir, files)))))
  record <- file.path(chinese$output_dir, "run_record.R")
  expect_match(paste(readLines(record, encoding = "UTF-8"), collapse = " "), 'language = "zh"')
  replay <- suppressMessages(source(record, local = new.env(parent = baseenv()),
                                    encoding = "UTF-8")$value)
  expect_identical(replay$psobj$analysis_activity, chinese$psobj$analysis_activity)
  expect_false(identical(replay$output_dir, chinese$output_dir))
})

test_that("common Chinese input errors retain sample IDs and point to the Chinese guide", {
  # The C locale renders Chinese condition text as literal <U+XXXX> sequences.
  native_pattern <- function(pattern) {
    gsub("<U+", "<U[+]", enc2native(pattern), fixed = TRUE)
  }
  mismatch <- quick_bulk_test_inputs(missing_sample = TRUE)
  mismatch$args$language <- "zh"
  expect_error(
    do.call(ps_quick_bulk, mismatch$args),
    native_pattern("\u6837\u672c ID.*s1.*sample-without-expression")
  )
  mismatch$args$metadata <- "metadata.xlsx"
  expect_error(
    do.call(ps_quick_bulk, mismatch$args),
    native_pattern("\u53e6\u5b58\u4e3a CSV.*docs/zh/")
  )
  if (!interactive()) {
    expect_error(
      ps_quick_bulk(language = "zh"),
      native_pattern("\u975e\u4ea4\u4e92.*expression, metadata")
    )
  }
})

test_that("plot options fall back to the console and validate explicit choices", {
  tr <- .ps_qb_text("en")
  keys <- names(.ps_qb_choices("en"))
  console <- .ps_qb_console_plots
  replies <- c("invalid", "2,4", "2")
  reads <- 0L
  testthat::local_mocked_bindings(
    .ps_qb_graphics_enabled = function(...) TRUE,
    .ps_qb_tk_up = function(...) TRUE,
    .ps_qb_tk_plots = function(...) stop("Tcl/Tk unavailable"),
    .ps_qb_console_plots = function(...) console(..., read = function(prompt) {
      reads <<- reads + 1L
      replies[[reads]]
    }),
    .package = "PathwaySpectra"
  )
  invisible(utils::capture.output(selection <- suppressMessages(
    .ps_qb_plot_options(NULL, NULL, FALSE, TRUE, FALSE, "en", tr)
  )))
  expect_identical(selection, list(plots = c("quadrants", "cc"), pptx = FALSE, pick = TRUE))
  expect_identical(reads, length(replies))
  all_selected <- .ps_qb_plot_options("all", NULL, FALSE, FALSE, FALSE, "en", tr)
  expect_identical(all_selected$plots, keys)
  expect_error(.ps_qb_plot_options("absent", NULL, FALSE, FALSE, FALSE, "en", tr), "plots")
  expect_error(.ps_qb_plot_options("cc", NULL, NA, FALSE, FALSE, "en", tr), "pptx")
})

test_that("GSEA defaults to the retained module with the highest comparison mean", {
  tr <- .ps_qb_text("en")
  activity <- cbind(A = 9, Unknown_X = c(2, 2, 0, 9), Unknown_Y = c(3, 0, 3, 0))
  fit <- list(unknown_core = list(Unknown_X = "x", Unknown_Y = "y"))
  obj <- structure(list(fit = fit, activity = activity,
                        analysis_activity = activity[1:3, ]), class = "psobj")
  ids <- .ps_qb_gsea_ids(obj, NULL, tr)
  expect_identical(ids, c("Unknown_Y", "Unknown_X"))
  expect_identical(.ps_qb_gsea_ids(obj, "all", tr), "all")
  expect_identical(.ps_qb_gsea_ids(obj, "Unknown_X", tr), "Unknown_X")
  expect_error(.ps_qb_gsea_ids(obj, "A", tr), "gsea_module")
  expect_error(.ps_qb_gsea_ids(obj, ids, tr), "gsea_module")

  obj$fit$unknown_core <- list()
  expect_length(.ps_qb_gsea_ids(obj, NULL, tr), 0L)
  expect_length(.ps_qb_gsea_ids(obj, "all", tr), 0L)
  expect_error(.ps_qb_gsea_ids(obj, "Unknown_X", tr), "Unknown")
  expect_identical(.ps_qb_unknown_gsea(obj, "en", NULL)$notes, tr("gsea_none"))
})

test_that("batch GSEA keeps module IDs and separates missing tests from negative results", {
  skip_if_not_installed("fgsea")
  ids <- paste0("Unknown_", LETTERS[1:6])
  activity <- matrix(6:1, nrow = 1L, dimnames = list("S1", ids))
  fit <- list(unknown_core = as.list(activity[1, ]))
  obj <- structure(list(fit = fit, activity = activity, analysis_activity = activity,
                        gene_sets = list(set = "gene1")), class = "psobj")
  testthat::local_mocked_bindings(
    ps_gsea = function(gene_stats, pathway, gene_sets, ...) {
      if (pathway == ids[2L]) stop("unavailable module")
      tab <- data.frame(pathway = c("a", "b"), NES = c(1.3, 1.5), padj = c(0.05, 0.1))
      tab$leadingEdge <- list("gene1", "gene2")
      if (pathway == ids[3L]) tab <- tab[0, ]
      status <- if (nrow(tab)) "ok" else "not_evaluable_no_pathways_after_overlap"
      parameters <- list()
      if (pathway == ids[4L]) {
        tab$padj[] <- NA_real_
        status <- "not_evaluable_no_pathways_for_requested_direction"
      }
      if (pathway %in% ids[5:6]) tab$padj[1L] <- 0.01
      if (pathway == ids[6L]) {
        status <- "ok_table_plot_failed"
        parameters$plot_error_message <- "preview failed"
      }
      list(table = tab, ranks = c(gene1 = 1, gene2 = 0), status = status,
           parameters = parameters)
    },
    .package = "PathwaySpectra"
  )
  result <- suppressMessages(.ps_qb_unknown_gsea(obj, "en", "all"))
  tab <- result$tables$unknown_gsea_summary
  expect_identical(tab$unknown_module, ids)
  expect_identical(unique(tab$gene_sets), "fitted")
  expect_equal(tab$tested, c(2L, 0L, 0L, 2L, 2L, 2L))
  expect_equal(tab$significant, c(0L, NA, NA, NA, 1L, 1L))
  expect_identical(tab$top_term, c(NA, NA, NA, NA, "a", "a"))
  expect_equal(tab$FDR, c(NA, NA, NA, NA, 0.01, 0.01))
  expect_equal(tab$NES, c(NA, NA, NA, NA, 1.3, 1.3))
  expect_identical(tab$status, c(
    "ok", "error", "not_evaluable_no_pathways_after_overlap", "no_evaluable_fdr",
    "ok", "ok_table_plot_failed"
  ))
  notes <- paste(result$notes, collapse = " ")
  expect_match(notes, "unavailable module")
  expect_match(notes, "significant = 0.*NA means the count is unavailable")
  expect_match(notes, "Unknown_D No gene set has both a finite NES and a finite FDR")
  expect_match(notes, "Unknown_F The GSEA table is available.*preview failed")
  expect_false(grepl("Unknown_A|not_evaluable_no_pathways_for_requested_direction", notes))
  expect_equal(result$tables$unknown_gsea_Unknown_F$padj, c(0.01, 0.1))
  expect_null(result$plots$unknown_gsea_Unknown_F)
  expect_identical(unique(result$tables$unknown_gsea_Unknown_E_ranks$unknown_module), ids[5L])

  missing <- .ps_qb_unknown_gsea(obj, "en", "all", "go:bp")$tables$unknown_gsea_summary
  expect_identical(missing$unknown_module, ids)
  expect_identical(unique(missing$status), "unavailable")
})

test_that("quick bulk saves selected CC plots and reruns the saved choices", {
  run <- quick_bulk_test_inputs("cpm_tpm")
  run$args$paired_by <- "Subject"
  run$args$pathway <- "A"
  run$args$plots <- c("cc", "cc_rank", "gsea")
  run$args$cc_rank_top_n <- 1L
  run$args$cc_rank_prefilter <- 2L
  run$args$pptx <- FALSE
  fit_bulk <- .ps_fap_fit_bulk
  testthat::local_mocked_bindings(
    .ps_fap_fit_bulk = function(..., dots) fit_bulk(..., dots = c(dots, list(k = 2L))),
    .ps_qb_extra = function(...) stop("Enrichment unavailable in this test."),
    .package = "PathwaySpectra"
  )
  result <- suppressMessages(do.call(ps_quick_bulk, run$args))
  files <- list.files(result$output_dir)
  expect_named(result$plots, c("cc_genes", "cc_samples", "cc_components", "cc_rank"))
  ranks <- read.csv(file.path(result$output_dir, "cc_rank.csv"), check.names = FALSE)
  expect_setequal(ranks$pathway, names(run$args$gene_sets))
  expect_equal(sum(ranks$condition_status == "not_selected"), 1L)
  expect_identical(as.character(result$plots$cc_rank$data$id), ranks$pathway[1L])
  expect_setequal(sub("\\.png$", "", grep("\\.png$", files, value = TRUE)), names(result$plots))
  expect_setequal(sub("\\.pdf$", "", grep("\\.pdf$", files, value = TRUE)), names(result$plots))
  expect_length(grep("\\.pptx$", files), 0L)
  expect_false("pathway_effects.csv" %in% files)
  summary <- file.path(result$output_dir, "output_summary.txt")
  expect_match(paste(readLines(summary, encoding = "UTF-8"), collapse = "\n"),
               "Skipped gsea: Enrichment unavailable in this test.", fixed = TRUE)

  original <- ps_condition_cost(result$psobj, "A", metadata = result$metadata,
                                group.by = "Group", group.1 = "Post", group.2 = "Pre")
  cc <- readRDS(file.path(result$output_dir, "cc_result.rds"))
  expect_identical(cc$status, "ok")
  expect_identical(cc$contrast_weights, original$contrast_weights)
  expect_equal(cc$delta_point, original$delta_point)
  genes <- read.csv(file.path(result$output_dir, "cc_genes.csv"),
                    check.names = FALSE)
  samples <- read.csv(file.path(result$output_dir, "cc_samples.csv"),
                      check.names = FALSE)
  expect_equal(genes$kappa_g, ps_condition_gene(original, detail = "gene")$signed_rank$kappa_g)
  expect_equal(samples$kappa_sample, unname(ps_condition_gene(original, detail = "sample")$delta_sample))
  expect_setequal(samples$pair_id, 1:3)

  expression_before <- serialize(result$psobj$analysis_expression, NULL)
  full <- ps_find_markers(
    result$psobj, result$metadata, group.by = "Group", group.1 = "Post", group.2 = "Pre",
    paired_by = "Subject", pathway = result$pathway, method = "none",
    interval_features = character()
  )
  selected <- .ps_qb_markers(result$psobj, result$metadata, "Group", "Post", "Pre",
                             "Subject", result$pathway)
  columns <- c("gene", "status", names(full$table)[vapply(full$table, is.numeric, logical(1))])
  expected <- full$table[full$table$gene %in% full$settings$requested_genes, columns]
  rownames(expected) <- NULL
  expect_gt(nrow(full$table), nrow(expected))
  expect_equal(selected$table[, columns], expected)
  expect_identical(serialize(result$psobj$analysis_expression, NULL), expression_before)

  record_env <- new.env(parent = baseenv())
  record <- file.path(result$output_dir, "run_record.R")
  replay <- suppressMessages(source(record, local = record_env, encoding = "UTF-8")$value)
  expect_identical(record_env$choices$plots, run$args$plots)
  expect_equal(record_env$choices$cc_rank_top_n, 1L)
  expect_equal(record_env$choices$cc_rank_prefilter, 2L)
  expect_identical(record_env$choices$cc_rank_scope, "known")
  expect_false("role" %in% names(ranks))
  expect_false(record_env$choices$pptx)
  expect_identical(replay$pathway, result$pathway)
  expect_identical(names(replay$plots), names(result$plots))
  expect_equal(readRDS(file.path(replay$output_dir, "cc_result.rds"))$delta_point, cc$delta_point)
})

test_that("CC ranks all Known pathways before limiting the plot", {
  known <- LETTERS[1:14]
  ranked <- data.frame(
    pathway = factor(c("Unknown", LETTERS[1:12], "A", "M")),
    plot_delta = c(20, 12, -11, 10:1, 0.5, NA)
  )
  called <- character()
  solve <- function(pathway) {
    called <<- c(called, pathway)
    if (pathway == "C") stop("solver error")
    list(status = if (pathway == "B") "unresolved" else "ok",
         reason = "", delta_point = if (pathway == "D") NA_real_ else match(pathway, known),
         delta_interval = c(lower = 0, upper = 14))
  }
  text <- function(en, zh) en
  result <- .ps_qb_cc_rank(ranked, known, solve, text)
  costs <- result$tables$cc_rank
  expect_identical(called, LETTERS[1:12])
  expect_setequal(costs$pathway, known)
  expect_identical(costs$pathway[1:9], c(LETTERS[12:5], "A"))
  expect_identical(costs$activity_selection_rank[1:9], c(12:5, 1L))
  expect_identical(costs$cc_rank, c(1:9, rep(NA_integer_, 5)))
  expect_identical(costs$condition_status[match(c("B", "C", "M", "N"), costs$pathway)],
                   c("unresolved", "error", "not_evaluable", "not_evaluable"))
  expect_identical(as.character(result$plots$cc_rank$data$id), LETTERS[12:5])

  called <- character()
  filtered <- .ps_qb_cc_rank(ranked, known, solve, text, top_n = 2L, prefilter = 6L)
  costs <- filtered$tables$cc_rank
  expect_identical(called, LETTERS[1:6])
  expect_setequal(costs$pathway, known)
  expect_identical(costs$pathway[!is.na(costs$cc_rank)], c("F", "E", "A"))
  expect_setequal(costs$pathway[costs$condition_status == "not_selected"], LETTERS[7:12])
  expect_identical(as.character(filtered$plots$cc_rank$data$id), c("F", "E"))
})

test_that("joint CC screens by Activity across fitted roles and ranks by cost", {
  activity <- cbind(
    Unknown_label = c(1, 1, 2, 2), module = c(5, 5, 1, 1),
    B = c(0, 0, 2, 2), background = c(9, 9, 0, 0), extra = c(8, 8, 0, 0)
  )
  rownames(activity) <- paste0("s", 1:4)
  meta <- data.frame(group = c("L", "L", "H", "H"), row.names = rownames(activity))
  roles <- data.frame(component = colnames(activity),
                      role = c("known", "unknown", "known", "background", "unknown"))
  fit <- list(analysis_activity = activity, fit = list(
    component_roles = roles, unknown_core = list(module = "gene")
  ))
  called <- character()
  testthat::local_mocked_bindings(
    ps_condition_cost = function(fit, target, ...) {
      called <<- c(called, target)
      list(status = "ok", reason = "", delta_point = if (target == "B") 5 else 1,
           delta_interval = c(lower = 1, upper = 5))
    },
    .package = "PathwaySpectra"
  )
  result <- .ps_qb_cost(
    "cc_rank", fit, meta[4:1, , drop = FALSE], "group", "H", "L", NULL, NULL, NULL, "en",
    scope = "known_unknown", top_n = 1L, prefilter = 2L
  )
  tab <- result$tables$cc_rank
  expect_identical(called, c("module", "B"))
  expect_identical(tab$pathway, c("B", "module", "Unknown_label"))
  expect_identical(tab$role, c("known", "unknown", "known"))
  expect_equal(tab$activity_mean_difference, c(2, -4, 1))
  expect_identical(tab$condition_status, c("ok", "ok", "not_selected"))
  expect_identical(as.character(result$plots$cc_rank$data$id), "B")

  fit$fit$unknown_core <- list()
  empty <- .ps_qb_cost("cc_rank", fit, meta, "group", "H", "L", NULL, NULL,
                        NULL, "en", scope = "known_unknown")
  expect_setequal(empty$tables$cc_rank$pathway, c("Unknown_label", "B"))
})

test_that("joint CC replays from a saved fit and preserves the full table", {
  run <- quick_bulk_test_inputs("log2")
  fit <- fit_small_bulk()
  saved <- tempfile(fileext = ".rds")
  saveRDS(fit, saved)
  result <- suppressMessages(ps_quick_bulk(
    fit_rds = saved, metadata = run$args$metadata, sample_column = "Study ID",
    group.by = "Group", group.1 = "Post", group.2 = "Pre", paired_by = "Subject",
    plots = "cc_rank", cc_rank_scope = "known_unknown", cc_rank_top_n = 1L,
    output_dir = run$args$output_dir, pptx = FALSE
  ))
  csv <- read.csv(file.path(result$output_dir, "cc_rank.csv"))
  expect_setequal(csv$pathway, c(ps_pathways(fit, "known"), ps_pathways(fit, "unknown")))
  expect_true(any(csv$role == "unknown"))
  expect_equal(sum(csv$condition_status == "ok"), nrow(csv))
  expect_identical(as.character(result$plots$cc_rank$data$id), csv$pathway[1L])
  record <- file.path(result$output_dir, "run_record.R")
  replay <- suppressMessages(source(record, local = new.env(parent = baseenv()))$value)
  expect_identical(read.csv(file.path(replay$output_dir, "cc_rank.csv")), csv)
})

test_that("CC ranking requires positive whole numbers for display and prefiltering", {
  expect_error(ps_quick_bulk(plots = "cc_rank", cc_rank_scope = "unknown"), "cc_rank_scope")
  for (bad in list(0, -1, 1.5, Inf, NA_integer_, c(1, 2), "2")) {
    expect_error(ps_quick_bulk(plots = "cc_rank", cc_rank_top_n = bad), "cc_rank_top_n")
    expect_error(ps_quick_bulk(plots = "cc_rank", cc_rank_prefilter = bad), "cc_rank_prefilter")
  }
  expect_error(ps_quick_bulk(plots = "cc_rank", cc_rank_top_n = NULL), "cc_rank_top_n")
})

test_that("quick bulk exports all Known correlations and limits only the heatmap", {
  run <- quick_bulk_test_inputs("cpm_tpm")
  known <- LETTERS[1:10]
  run$args$gene_sets <- setNames(lapply(0:9, \(i) paste0("g", 4 * i + 1:8)), known)
  run$args$plots <- c("correlation", "ecdf")
  run$args$pptx <- FALSE
  result <- suppressMessages(do.call(ps_quick_bulk, run$args))

  read_table <- function(name) utils::read.csv(file.path(result$output_dir, name))
  pairs <- read_table("correlation.csv")
  filter <- read_table("correlation_filter.csv")
  expect_identical(pairs, read_table("ecdf.csv"))
  expect_identical(filter, read_table("ecdf_filter.csv"))
  expect_setequal(filter$pathway, known)
  expect_equal(nrow(pairs), choose(length(known), 2))

  x <- result$psobj$analysis_activity[, known]
  r <- stats::cor(x)
  expect_equal(sort(pairs$r), sort(r[upper.tri(r)]))
  expect_equal(sort(result$plots$ecdf$data$abs_r), sort(abs(pairs$r)))

  post <- result$metadata$Group == "Post"
  delta <- colMeans(x[post, ]) - colMeans(x[!post, ])
  top <- names(sort(abs(delta), decreasing = TRUE))[1:8]
  heatmap <- result$plots$correlation$data
  expect_identical(levels(heatmap$pathway1), top)
  expect_equal(heatmap$r, as.vector(r[top, top]))
})

test_that("quick bulk reuses a saved fit with new groups and a replayable sample snapshot", {
  input <- quick_bulk_test_inputs("cpm_tpm")
  input$args$plots <- "ecdf"
  input$args$pptx <- FALSE
  fit_bulk <- .ps_fap_fit_bulk
  testthat::local_mocked_bindings(
    .ps_fap_fit_bulk = function(..., dots) fit_bulk(..., dots = c(dots, list(k = 2L))),
    .package = "PathwaySpectra"
  )
  original <- suppressMessages(do.call(ps_quick_bulk, input$args))
  fit_rds <- file.path(original$output_dir, "ps_result.rds")
  before <- tools::md5sum(fit_rds)

  testthat::local_mocked_bindings(
    .ps_fap_fit_bulk = function(...) stop("Reusing a fit must not refit."),
    .ps_qb_prepare_expression = function(...) stop("Reusing a fit must not preprocess expression."),
    .package = "PathwaySpectra"
  )
  automatic <- suppressMessages(ps_quick_bulk(
    fit_rds = fit_rds, group.by = "Group", group.1 = "Post", group.2 = "Pre",
    plots = "ecdf", pptx = FALSE, language = "en", output_dir = file.path(dirname(fit_rds), "automatic")
  ))
  expect_identical(automatic$metadata, original$metadata)
  expect_equal(automatic$psobj$analysis_activity, original$psobj$analysis_activity)
  expect_named(automatic$plots, "ecdf")

  directory <- dirname(original$output_dir)
  replacement <- data.frame(
    label = c("Post", "Pre", "Post", "Pre", "Other"),
    new_sample_id = c("s5", "s2", "s4", "s1", "unfitted-control")
  )
  metadata <- file.path(directory, "replacement.csv")
  utils::write.csv(replacement, metadata, row.names = FALSE)
  opts <- list(fit_rds = fit_rds, metadata = metadata, sample_column = "new_sample_id",
               group.by = "label", group.1 = "Pre", group.2 = "Post",
               pathway = "A", plots = "share", pptx = FALSE, language = "en")
  result <- suppressMessages(do.call(ps_quick_bulk, opts))
  samples <- c("s1", "s2", "s4", "s5")
  expect_identical(rownames(result$metadata), samples)
  expect_identical(result$metadata$new_sample_id, samples)
  expect_identical(result$metadata$label, c("Pre", "Pre", "Post", "Post"))
  expect_equal(result$psobj$analysis_activity,
               original$psobj$analysis_activity[samples, , drop = FALSE])
  expect_identical(result$psobj$fit$nmf, original$psobj$fit$nmf)
  known_share <- ps_known_coefficient_share(original$psobj)
  expected <- colMeans(known_share[c("s1", "s2"), , drop = FALSE]) -
    colMeans(known_share[c("s4", "s5"), , drop = FALSE])
  expect_identical(attr(result$plots$known_share_difference, "ps_contrast"), "Pre - Post")
  effects <- read.csv(file.path(result$output_dir, "known_share_difference.csv"),
                      check.names = FALSE)
  expect_equal(effects$plot_delta, unname(expected[effects$pathway]))
  expect_match(basename(result$output_dir), "^PS_plots_")
  expect_identical(dirname(normalizePath(result$output_dir, winslash = "/")),
                   dirname(normalizePath(fit_rds, winslash = "/")))
  files <- list.files(result$output_dir)
  expect_true(all(c("Activity.csv", "known_share_percent.csv", "aligned_metadata.csv",
                    "output_summary.txt", "run_record.R", "known_share_difference.png") %in% files))
  expect_length(grep("\\.rds$|\\.pptx$|^gene_filter\\.csv$|^TMM_factors\\.csv$", files), 0L)
  summary <- readLines(file.path(result$output_dir, "output_summary.txt"), encoding = "UTF-8")
  expect_match(paste(summary, collapse = "\n"), normalizePath(metadata, winslash = "/"),
               fixed = TRUE)

  for (bad in list(c("not-in-fit", replacement$new_sample_id[-1L]),
                   c(replacement$new_sample_id[2L], replacement$new_sample_id[-1L]))) {
    invalid <- replacement
    invalid$new_sample_id <- bad
    path <- tempfile(tmpdir = directory, fileext = ".csv")
    utils::write.csv(invalid, path, row.names = FALSE)
    invalid_opts <- opts
    invalid_opts$metadata <- path
    pattern <- if (bad[1L] == "not-in-fit") "not-in-fit" else "[Dd]uplicat|[Uu]nique"
    expect_error(do.call(ps_quick_bulk, invalid_opts), pattern)
  }
  invalid_fit <- file.path(directory, "wrong-object.rds")
  saveRDS(list(analysis_activity = result$psobj$analysis_activity), invalid_fit)
  invalid_opts <- opts
  invalid_opts$fit_rds <- invalid_fit
  expect_error(do.call(ps_quick_bulk, invalid_opts), "ps_result\\.rds")
  expect_error(do.call(ps_quick_bulk, c(opts, list(expression = input$args$expression))),
               "Do not supply expression with fit_rds", fixed = TRUE)

  unlink(c(metadata, input$args$metadata, input$args$expression))
  record_env <- new.env(parent = baseenv())
  replay <- suppressMessages(source(file.path(result$output_dir, "run_record.R"),
                                   local = record_env, encoding = "UTF-8")$value)
  expect_identical(record_env$choices$fit_rds, normalizePath(fit_rds, winslash = "/"))
  expect_identical(record_env$choices$metadata,
                   file.path(result$output_dir, "aligned_metadata.csv"))
  expect_false(identical(replay$output_dir, result$output_dir))
  expect_identical(replay$metadata, result$metadata)
  expect_equal(replay$psobj$analysis_activity, result$psobj$analysis_activity)
  expect_identical(tools::md5sum(fit_rds), before)
})

test_that("a third group stays in the saved fit and can be plotted without refitting", {
  run <- quick_bulk_test_inputs("cpm_tpm")
  ids <- colnames(run$input)
  meta <- data.frame("Study ID" = ids, Group = rep(c("Pre", "Post", "Later"), each = 2L),
                     check.names = FALSE)
  utils::write.table(meta[6:1, ], run$args$metadata, sep = "\t", row.names = FALSE)
  run$args$pptx <- FALSE
  fit <- suppressMessages(do.call(ps_quick_bulk, run$args))
  path <- file.path(fit$output_dir, "ps_result.rds")
  expect_identical(rownames(fit$metadata), ids)
  expect_identical(rownames(readRDS(path)$analysis_activity), ids)
  for (name in c("Activity.csv", "known_share_percent.csv", "aligned_metadata.csv")) {
    expect_identical(read.csv(file.path(fit$output_dir, name))[[1L]], ids)
  }
  points <- attr(fit$plots$pathway_samples, "ps_plot_data")
  expect_setequal(points$unit_id, ids[1:4])

  testthat::local_mocked_bindings(
    .ps_fap_fit_bulk = function(...) stop("Unexpected refit"),
    .ps_qb_prepare_expression = function(...) stop("Unexpected preprocessing"),
    .package = "PathwaySpectra"
  )
  later <- suppressMessages(ps_quick_bulk(
    fit_rds = path, group.by = "Group", group.1 = "Later", group.2 = "Pre",
    plots = "basic", pptx = FALSE, language = "en"
  ))
  selected <- ids[c(1, 2, 5, 6)]
  expect_identical(later$psobj$analysis_activity, fit$psobj$analysis_activity[selected, ])
  expect_setequal(attr(later$plots$pathway_samples, "ps_plot_data")$unit_id, selected)
})

test_that("sample selection precedes count filtering and incomplete pairs only leave the plot", {
  skip_if_not_installed("edgeR")
  run <- quick_bulk_test_inputs("counts")
  ids <- colnames(run$input)[1:5]
  run$args$fit_samples <- rev(ids)
  run$args$paired_by <- "Subject"
  run$args$pptx <- FALSE
  fit <- suppressMessages(do.call(ps_quick_bulk, run$args))
  y <- edgeR::DGEList(run$input[, ids])
  keep <- edgeR::filterByExpr(y, group = c("Pre", "Pre", "Pre", "Post", "Post"))
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  expect_equal(as.matrix(fit$psobj$analysis_expression), log2(edgeR::cpm(y, log = FALSE) + 1))
  expect_identical(rownames(fit$metadata), ids)
  points <- attr(fit$plots$pathway_samples, "ps_plot_data")
  expect_setequal(as.character(points$pair), c("1", "2"))
  expect_equal(nrow(points), 4L)
})

test_that("fit-only records replay the selected samples without choosing a contrast", {
  run <- quick_bulk_test_inputs("cpm_tpm")
  run$args$group.1 <- run$args$group.2 <- NULL
  run$args$plots <- character()
  for (invalid in list(character(), c("s1", "s1"), c("s1", "absent"))) {
    run$args$fit_samples <- invalid
    expect_error(do.call(ps_quick_bulk, run$args), "fit_samples")
  }
  run$args$fit_samples <- c("s5", "s1", "s4", "s2")
  fit <- suppressMessages(do.call(ps_quick_bulk, run$args))
  expect_length(fit$plots, 0L)
  expect_identical(rownames(fit$psobj$analysis_activity), c("s1", "s2", "s4", "s5"))
  record <- file.path(fit$output_dir, "run_record.R")
  replay <- suppressMessages(source(record, local = new.env(parent = baseenv()),
                                    encoding = "UTF-8")$value)
  expect_identical(replay$psobj$analysis_activity, fit$psobj$analysis_activity)
  expect_length(replay$plots, 0L)
})
