unit_dialog <- ps_quick_bulk
environment(unit_dialog) <- list2env(
  list(interactive = function() TRUE), parent = environment(unit_dialog)
)

test_that("suspect units warn once and keep the requested transformation", {
  for (unit in c("cpm_tpm", "log2")) {
    run <- quick_bulk_test_inputs("counts")
    run$args$input_type <- unit
    run$args$plots <- character()
    warnings <- capture_warnings(result <- suppressMessages(do.call(ps_quick_bulk, run$args)))
    expect_length(warnings, 1L)
    expect_match(warnings, if (unit == "log2") "20" else "CPM")
    expected <- if (unit == "log2") run$input else log2(run$input + 1)
    expect_equal(as.matrix(result$psobj$analysis_expression), expected, tolerance = 1e-12)
  }
})

test_that("units can be kept, changed or cancelled before fitting", {
  tr <- .ps_qb_text("en")
  x <- matrix(c(1, 20, 2.5), nrow = 1)
  picks <- c("keep_units", "change_units", "counts", "no", "cpm_tpm")
  keys <- character()
  local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, ...) {
      keys <<- c(keys, key)
      if (length(keys) > length(picks)) stop(tr("cancelled"))
      pick <- tr(picks[length(keys)])
      expect_in(pick, choices)
      pick
    },
    .package = "PathwaySpectra"
  )
  select <- function(values, unit) {
    suppressMessages(.ps_qb_units(values, unit, FALSE, tr, TRUE, TRUE))
  }
  expect_identical(select(x, "log2")$input_type, "log2")
  expect_identical(select(x, "cpm_tpm")$input_type, "cpm_tpm")
  expect_length(keys, 0L)
  expect_identical(select(round(x), "cpm_tpm")$input_type, "cpm_tpm")
  corrected <- select(x + 1, "log2")
  expect_identical(corrected$input_type, "cpm_tpm")
  expect_false(corrected$allow)
  expect_identical(keys, c("integer_cpm", "large_log2", "units_title",
                           "fractional_title", "units_title"))
  expect_error(select(x + 1, "log2"), tr("cancelled"), fixed = TRUE)
})

test_that("only MSigDB matching errors allow a targeted retry", {
  args <- quick_bulk_test_inputs("log2")$args
  sets <- args$gene_sets
  args$fit_samples <- c("s5", "s4", "s2", "s1")
  args$plots <- character()
  args$gene_sets <- "hallmark"
  args$species <- "mouse"
  args$gene_id_type <- "ensembl"
  picks <- c("hallmark", "id_title", "symbol", "species_title", "human")
  keys <- character()
  local_mocked_bindings(
    .ps_gs_load_gene_sets = function(organism, gene_id_type, ...) {
      if (gene_id_type == "ensembl") return(lapply(sets, paste0, "_ID"))
      if (organism == "mouse") return(lapply(sets, toupper))
      sets
    },
    .ps_qb_select = function(tr, key, choices, ...) {
      keys <<- c(keys, key)
      if (length(keys) > length(picks)) stop(tr("cancelled"))
      pick <- tr(picks[length(keys)])
      expect_in(pick, choices)
      pick
    },
    .package = "PathwaySpectra"
  )
  bad <- tryCatch(suppressMessages(do.call(unit_dialog, args)), error = identity)
  expect_s3_class(bad, "simpleError")
  expect_s3_class(bad, "ps_gene_match_error")
  expect_length(keys, 0L)
  args$gene_sets <- NULL
  fit <- suppressMessages(do.call(unit_dialog, args))
  expect_identical(keys, c("sets_title", "retry_dictionary", "id_title",
                           "retry_dictionary", "species_title"))
  expect_identical(rownames(fit$psobj$analysis_activity), c("s1", "s2", "s4", "s5"))
  record <- readLines(file.path(fit$output_dir, "run_record.R"))
  expect_match(paste(record, collapse = " "), 'species = "human"', fixed = TRUE)
  expect_match(paste(record, collapse = " "), 'gene_id_type = "symbol"', fixed = TRUE)
  args$output_dir <- tempfile()
  args$gene_sets <- lapply(sets, paste0, "_ID")
  args$species <- NULL
  picks <- c(picks, "human")
  expect_error(suppressMessages(do.call(unit_dialog, args)), "No Known pathway")
  expect_identical(length(keys), length(picks))
  expect_false(dir.exists(args$output_dir))
})
