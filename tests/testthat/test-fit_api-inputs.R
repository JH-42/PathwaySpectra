test_that("bulk input errors identify missing replicates and empty samples", {
  input <- small_bulk_input()
  x <- input$expression
  expect_error(ps_fit_bulk(x[, 1:2], input$gene_sets), "at least three samples")
  x[, 3] <- 0
  expect_error(ps_fit_bulk(x, input$gene_sets), "empty sample: s3")
})

test_that("case mismatch diagnostics apply only to presets", {
  input <- small_bulk_input()
  ids <- colnames(input$expression)
  run <- function(sets, preset) {
    options <- .ps_core_defaults
    options$exclude_nmf_regex <- "."
    do.call(.ps_fd_fit_dictionary, c(list(
      counts = input$expression, sample_id = ids, known_gene_sets = sets,
      input_scale = "log_expression", msigdb = preset
    ), options))
  }
  wrong <- lapply(input$gene_sets, toupper)
  expect_error(run(wrong, TRUE), "24 match when letter case is ignored")
  expect_error(run(wrong, FALSE), "No Known pathway")
  expect_error(run(list(A = "unmatched"), TRUE), "Check species and gene_id_type")
  panel <- list(A = c(paste0("g", 1:10), paste0("absent", 1:1000)))
  expect_error(run(panel, TRUE), "genes must remain for NMF discovery")
})
