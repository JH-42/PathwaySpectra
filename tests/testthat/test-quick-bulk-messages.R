########################################################
############## Long sample and gene lists ##############
########################################################

guided_messages <- ps_quick_bulk
environment(guided_messages) <- list2env(
  list(interactive = function() TRUE), parent = environment(guided_messages)
)

test_that("unknown fit_samples stop the fit and preserve every requested ID", {
  args <- quick_bulk_test_inputs("log2")$args
  ids <- sprintf("Donor  %04d, A", 1:800)
  args$fit_samples <- c("s2", ids, "s1")
  dialog <- NULL
  testthat::local_mocked_bindings(
    .ps_qb_prompt = function(tr, text, ...) {
      dialog <<- text
      FALSE
    },
    .package = "PathwaySpectra"
  )
  for (language in c("en", "zh")) {
    args$language <- language
    tr <- .ps_qb_text(language)
    expected <- tr("fit_samples_unknown", paste(ids, collapse = ", "))
    args$input_type <- "log2"
    direct <- capture_messages(error <- tryCatch(do.call(ps_quick_bulk, args), error = identity))
    expect_length(direct, 0L)
    expect_s3_class(error, "simpleError")
    expect_null(conditionCall(error))
    expect_identical(conditionMessage(error), expected)

    args$input_type <- NULL
    console <- capture_messages(
      cancelled <- tryCatch(do.call(guided_messages, args), error = conditionMessage)
    )
    expect_identical(cancelled, expected)
    expect_identical(gsub("\n", "", console), expected)
    expect_match(dialog, paste(ids[1:10], collapse = ", "), fixed = TRUE)
    expect_match(dialog, "800")
    expect_match(dialog, tr("ids_console"), fixed = TRUE)
    expect_false(grepl(ids[11L], dialog, fixed = TRUE))
    expect_false(dir.exists(args$output_dir))
  }
})

test_that("missing genes are listed once for new and saved fits, even without a dialog", {
  run <- quick_bulk_test_inputs("log2")
  ids <- sprintf("ENSG%011d", 1:600)
  args <- run$args
  args[c("group.by", "group.1", "group.2")] <- NULL
  args$gene <- c("g2", ids, "g1")
  args$fit_samples <- colnames(run$input)
  fit <- fit_small_bulk()
  path <- tempfile(fileext = ".rds")
  saveRDS(fit, path)
  reuse <- list(fit_rds = path, metadata = args$metadata, sample_column = "Study ID")
  dialog <- NULL
  testthat::local_mocked_bindings(
    .ps_qb_group_request = function(...) list(gene = args$gene),
    .ps_qb_select_value = function(...) "log2",
    .ps_qb_prompt = function(tr, text, ...) {
      if (show) dialog <<- text
      FALSE
    },
    .package = "PathwaySpectra"
  )
  expected <- paste0("Gene IDs absent from fitted expression: ", paste(ids, collapse = ", "), ".")
  for (call in list(args, c(reuse, list(gene = args$gene)))) {
    direct <- capture_messages(error <- tryCatch(do.call(ps_quick_bulk, call), error = identity))
    expect_s3_class(error, "simpleError")
    expect_null(conditionCall(error))
    expect_identical(conditionMessage(error), expected)
    expect_false(any(grepl("ENSG", direct)))
  }

  args$input_type <- NULL
  cases <- expand.grid(language = c("en", "zh"), show = c(TRUE, FALSE), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(cases))) {
    show <- cases$show[i]
    tr <- .ps_qb_text(cases$language[i])
    for (call in list(args, reuse)) {
      call$language <- cases$language[i]
      console <- capture_messages(
        cancelled <- tryCatch(do.call(guided_messages, call), error = conditionMessage)
      )
      expect_identical(cancelled, expected)
      listing <- console[grepl("ENSG", console)]
      expect_identical(gsub("\n", "", listing), tr("missing_genes", paste(ids, collapse = ", ")))
      if (!show) next
      expect_match(dialog, tr("ids_console"), fixed = TRUE)
      expect_match(dialog, paste(ids[1:10], collapse = ", "), fixed = TRUE)
      expect_match(dialog, "600")
      expect_false(grepl(ids[11L], dialog, fixed = TRUE))
    }
  }
})

test_that("mixed-length lists keep short IDs intact on either side of a mismatch", {
  previous <- options(width = 60L)
  on.exit(options(previous), add = TRUE)
  short <- c("TCGA-A2-A0SB-01A", "Donor  12, B")
  long <- sprintf("M%04d", 1:120)
  args <- quick_bulk_test_inputs("log2")$args
  args$input_type <- NULL
  testthat::local_mocked_bindings(.ps_qb_prompt = function(...) FALSE, .package = "PathwaySpectra")
  for (samples in list(short, long)) {
    meta <- if (identical(samples, short)) long else short
    x <- data.frame(gene = "g", t(stats::setNames(seq_along(samples), samples)), check.names = FALSE)
    utils::write.csv(x, args$expression, row.names = FALSE)
    utils::write.csv(data.frame("Study ID" = meta, check.names = FALSE), args$metadata, row.names = FALSE)
    console <- capture_messages(
      error <- tryCatch(do.call(guided_messages, args), error = conditionMessage)
    )
    expect_identical(gsub("\n", "", console), error)
    for (id in short) expect_match(console, id, fixed = TRUE)
    expect_lte(max(nchar(strsplit(console, "\n")[[1L]], type = "width")), getOption("width"))
  }
})

test_that("single plot group changes print the full list without echoing the preview", {
  fit <- fit_small_bulk()
  ids <- rownames(fit$analysis_activity)
  meta <- data.frame(id = ids, group = rep(c("Pre", "Post"), each = 3L), row.names = ids)
  genes <- sprintf("G%04d", 1:500)
  tr <- .ps_qb_text("en")
  dialog <- NULL
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, ...) {
      switch(key, single_title = choices[9L], preview_title = tr("new_groups"),
             next_title = tr("exit"), choices[1L])
    },
    .ps_qb_group_request = function(...) list(gene = genes),
    .ps_qb_single_plot = function(...) list(p = NULL),
    .ps_qb_prompt = function(tr, text, ...) {
      dialog <<- text
      FALSE
    },
    .package = "PathwaySpectra"
  )
  invisible(capture.output(console <- capture_messages(
    .ps_qb_single(fit, meta, "id", "group", NULL, tr, "en",
                  group.2 = "Pre", group.1 = "Post", ask_pair = FALSE)
  )))
  expect_match(dialog, tr("ids_console"), fixed = TRUE)
  expect_match(dialog, tr("change_failed"), fixed = TRUE)
  text <- paste(console, collapse = "")
  expect_identical(regmatches(text, gregexpr("G[0-9]{4}", text))[[1L]], genes)
  expect_false(grepl(tr("ids_console"), text, fixed = TRUE))
})

test_that("a missing subset of fitted samples stays in the error in fit order", {
  input <- small_bulk_input()
  ids <- sprintf("Donor %03d,  %s", 1:6, strrep("A", 52))
  colnames(input$expression) <- ids
  fit <- suppressMessages(ps_fit_bulk(input$expression, input$gene_sets, k = 2L))
  path <- tempfile(fileext = ".rds")
  saveRDS(fit, path)
  metadata <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(id = ids[3L], age = 30), metadata, row.names = FALSE)
  dialog <- NULL
  testthat::local_mocked_bindings(
    .ps_qb_group_request = function(...) list(phenotype = "age"),
    .ps_qb_prompt = function(tr, text, ...) {
      dialog <<- text
      FALSE
    },
    .package = "PathwaySpectra"
  )
  console <- capture_messages(
    error <- tryCatch(guided_messages(fit_rds = path, metadata = metadata,
                                      sample_column = "id", language = "en"),
                      error = conditionMessage)
  )
  expected <- paste0("Missing fitted sample IDs in metadata: ", paste(ids[-3L], collapse = ", "), ".")
  expect_identical(error, expected)
  listing <- console[grepl("Donor", console)]
  expect_identical(gsub("\n", "", listing), expected)
  expect_match(dialog, "5 in total")
  expect_false(grepl(ids[1L], dialog, fixed = TRUE))
})
