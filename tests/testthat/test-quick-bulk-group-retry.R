group_dialog <- ps_quick_bulk
environment(group_dialog) <- list2env(
  list(interactive = function() TRUE), parent = environment(group_dialog)
)

test_that("a corrected group column keeps the selected samples and comparison", {
  skip_if_not_installed("edgeR")
  run <- quick_bulk_test_inputs()
  args <- run$args
  meta <- utils::read.delim(args$metadata, check.names = FALSE)
  meta$Partial <- meta$Group
  meta$Partial[meta[["Study ID"]] %in% c("s2", "s6")] <- NA
  utils::write.table(meta, args$metadata, sep = "\t", row.names = FALSE)
  args$fit_samples <- c("s5", "s4", "s2", "s1")
  args$paired_by <- "Subject"
  args$plots <- "ledger"
  args$pptx <- FALSE
  args$group.by <- "Grop"
  args$species <- NULL

  prompts <- character()
  picks <- c("Partial", "Group")
  testthat::local_mocked_bindings(
    .ps_qb_prompt = function(tr, text, retry) {
      prompts <<- c(prompts, text)
      retry && length(prompts) <= 2L
    },
    .ps_qb_select = function(tr, key, choices, ...) {
      if (key == "species_title") return(tr("human"))
      if (key != "group_title") stop(key)
      expect_false("Study ID" %in% choices)
      if (length(prompts) == 2L) expect_false("Partial" %in% choices)
      choice <- picks[length(prompts)]
      expect_in(choice, choices)
      choice
    },
    .package = "PathwaySpectra"
  )
  console <- testthat::capture_messages(result <- do.call(group_dialog, args))
  expect_length(prompts, 2L)
  expect_match(prompts[1L], "group.by")
  expect_match(prompts[2L], "s2")
  expect_false(grepl("s6", prompts[2L]))
  ids <- c("s1", "s2", "s4", "s5")
  expect_identical(rownames(result$psobj$analysis_activity), ids)
  expect_identical(result$metadata[["Study ID"]], ids)
  expect_match(paste(console, collapse = ""), "Post minus Pre")
  replay <- readLines(file.path(result$output_dir, "run_record.R"), warn = FALSE)
  expect_match(paste(replay, collapse = ""), 'paired_by = "Subject"', fixed = TRUE)
})

test_that("scripts keep their errors and cancellation stops before fitting", {
  args <- quick_bulk_test_inputs()$args
  args$fit_samples <- c("s1", "s2", "s4", "s5")
  args$plots <- character()
  meta <- utils::read.delim(args$metadata, check.names = FALSE)
  meta$Partial <- NA_character_
  utils::write.table(meta, args$metadata, sep = "\t", row.names = FALSE)
  prompts <- character()
  testthat::local_mocked_bindings(
    .ps_qb_prompt = function(tr, text, retry) {
      prompts <<- c(prompts, text)
      FALSE
    },
    .ps_qb_select = function(tr, key, ...) {
      if (key == "species_title") return(tr("human"))
      stop(key)
    },
    .package = "PathwaySpectra"
  )
  for (column in c("Grop", "Study ID", "Partial")) {
    prompts <- character()
    args$group.by <- column
    direct <- tryCatch(do.call(group_dialog, args), error = identity)
    expect_length(prompts, 0L)
    expect_s3_class(direct, if (column == "Partial") "simpleError" else "ps_choice_error")
    guided <- args
    guided$species <- NULL
    cancelled <- tryCatch(do.call(group_dialog, guided), error = identity)
    expect_length(prompts, 1L)
    expect_identical(conditionMessage(cancelled), conditionMessage(direct))
    expect_false(dir.exists(args$output_dir))
  }
})
