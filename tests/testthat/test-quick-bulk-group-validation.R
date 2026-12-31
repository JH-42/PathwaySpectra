guided_group_check <- ps_quick_bulk
environment(guided_group_check) <- list2env(
  list(interactive = function() TRUE), parent = environment(guided_group_check)
)

test_that("ambiguous group labels stop before filtering only for affected samples", {
  skip_if_not_installed("edgeR")
  args <- quick_bulk_test_inputs()$args
  args$plots <- character()
  meta <- utils::read.delim(args$metadata, check.names = FALSE)
  meta$Original <- meta$Group
  meta$Group[meta[["Study ID"]] == "s1"] <- "Pre\u00a0"
  utils::write.table(meta, args$metadata, sep = "\t", row.names = FALSE, fileEncoding = "UTF-8")
  prompts <- character()
  testthat::local_mocked_bindings(
    .ps_qb_prompt = function(tr, text, ...) {
      prompts <<- c(prompts, text)
      length(prompts) == 1L
    },
    .ps_qb_select = function(tr, key, choices, ...) {
      if (key == "species_title") return(tr("human"))
      expect_identical(key, "group_title")
      expect_in("Original", choices)
      expect_false("Group" %in% choices)
      "Original"
    },
    .package = "PathwaySpectra"
  )
  silent_run <- function(fun, args) suppressMessages(do.call(fun, args))
  failure <- tryCatch(silent_run(ps_quick_bulk, args), error = conditionMessage)
  tr <- .ps_qb_text("en")
  expect_identical(failure, tr("group_spaces", "Group", "s1"))
  expect_false(dir.exists(args$output_dir))
  args$fit_samples <- paste0("s", 1:6)
  args$species <- NULL
  fit <- silent_run(guided_group_check, args)
  expect_length(prompts, 1L)
  expect_identical(fit$psobj$provenance$count_filter_group, "Original")
  expect_identical(rownames(fit$metadata), args$fit_samples)
  args$output_dir <- tempfile()
  args$species <- "human"
  args$fit_samples <- args$fit_samples[-1L]
  subset <- silent_run(ps_quick_bulk, args)
  expect_identical(rownames(subset$metadata), args$fit_samples)
})

test_that("group label errors list only samples with outer whitespace", {
  ids <- sprintf("P%02d", 1:40)
  meta <- data.frame(arm = rep(c("Control", "Treated"), each = 20), row.names = ids)
  tr <- .ps_qb_text("en")
  for (space in c(" ", "\u00a0", "\u3000")) {
    meta$arm[17L] <- paste0("Control", space)
    error <- .ps_qb_label_error(meta, "arm", tr, counts = TRUE)
    expect_identical(conditionMessage(error), tr("group_spaces", "arm", "P17"))
    expect_null(error$dialog)
  }
  meta$arm[1:20] <- " Control"
  meta$arm[17L] <- "Control "
  error <- .ps_qb_label_error(meta, "arm", tr)
  affected <- paste(ids[1:20], collapse = ", ")
  expect_identical(conditionMessage(error), tr("group_spaces", "arm", affected))
})

test_that("reused fits reject conflicting groups before the reference picker", {
  tr <- .ps_qb_text("en")
  meta <- data.frame(id = letters[1:6], arm = c("A", "A", " A", "B", "B", "B"),
                     row.names = letters[1:6])
  err <- tryCatch(.ps_qb_contrast(meta, "id", "arm", tr, "A", "B", ask_pair = FALSE),
                  error = conditionMessage)
  expect_identical(err, tr("group_spaces", "arm", "c"))
  meta$arm[3L] <- "A B"
  part <- suppressMessages(.ps_qb_contrast(meta, "id", "arm", tr, "A", "B", ask_pair = FALSE))
  expect_identical(rownames(part$metadata), letters[c(1, 2, 4:6)])
})

test_that("phenotype typos in the guided workflow can be corrected without changing the split", {
  args <- quick_bulk_test_inputs("log2")$args
  args[c("group.by", "group.1", "group.2", "species")] <- NULL
  args$fit_samples <- paste0("s", 1:6)
  args$phenotype <- "Subjct"
  args$language <- "zh"
  args$plots <- character()
  prompt <- character()
  testthat::local_mocked_bindings(
    .ps_qb_prompt = function(tr, text, ...) {
      prompt <<- c(prompt, text)
      length(prompt) == 1L
    },
    .ps_qb_select = function(tr, key, choices, ...) {
      if (key == "species_title") return(tr("human"))
      expect_identical(key, "split_column")
      expect_identical(choices, "Subject")
      "Subject"
    },
    .package = "PathwaySpectra"
  )
  fit <- suppressMessages(do.call(guided_group_check, args))
  expect_length(prompt, 1L)
  expect_match(prompt, "\u8868\u578b")
  expect_identical(fit$metadata$ps_group, rep(c("Low", NA, "High"), 2))
  expect_null(fit$psobj$provenance$count_filter_group)
  expect_match(paste(readLines(file.path(fit$output_dir, "run_record.R")), collapse = ""),
               'phenotype = "Subject"', fixed = TRUE)
})

test_that("Chinese grouping dialogs explain invalid splits and preserve English script errors", {
  fit <- fit_small_bulk()
  meta <- data.frame(x = rep(1, 6), y = c(1:3, NA, NA, NA), z = letters[1:6],
                     row.names = rownames(fit$analysis_activity))
  fit$analysis_expression["g1", ] <- 1
  fit$fit$training_expression <- fit$analysis_expression
  check <- function(pattern, zh, ...) {
    error <- tryCatch(ps_group_bulk(fit, meta, ...), error = identity)
    expect_match(conditionMessage(error), pattern)
    expect_match(.ps_qb_group_error(error, .ps_qb_text("zh")), zh)
    expect_identical(.ps_qb_group_error(error, .ps_qb_text("en")), conditionMessage(error))
  }
  check("four observed", "4", phenotype = "y")
  check("finite numbers", "\u6570\u503c", phenotype = "z")
  check("Tertile", "\u4e09\u5206", phenotype = "x")
  check("Quartile", "\u56db\u5206", phenotype = "x", split_method = "quartiles")
  check("High = 0", "\u81f3\u5c11", phenotype = "x", split_method = "median")
  check("zero or non-finite", "\u65b9\u5dee", gene = c("g1", "g2"))
})

test_that("regrouping explains counts filtering in the console and saved summary", {
  skip_if_not_installed("edgeR")
  args <- quick_bulk_test_inputs()$args
  args$plots <- character()
  meta <- utils::read.delim(args$metadata, check.names = FALSE)
  meta$Other <- rep(c("B", "A"), 3)
  utils::write.table(meta, args$metadata, sep = "\t", row.names = FALSE)
  fit <- suppressMessages(do.call(ps_quick_bulk, args))
  messages <- capture_messages(out <- ps_quick_bulk(
    fit_rds = fit$fit_rds, sample_column = "Study ID", group.by = "Other",
    group.2 = "A", group.1 = "B", plots = "share", pptx = FALSE, language = "en"
  ))
  note <- grep("filtering.*Group.*Other", messages, value = TRUE)
  expect_length(note, 1L)
  summary <- readLines(file.path(out$output_dir, "output_summary.txt"))
  expect_in(trimws(note), summary)
  expect_identical(out$psobj$analysis_activity, fit$psobj$analysis_activity)
})
