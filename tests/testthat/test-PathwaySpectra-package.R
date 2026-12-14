test_that("deterministic outputs match their reference values", {
  expected <- readRDS(test_path("fixtures", "reference-values.rds"))
  observed <- public_measure_fixture()
  expect_true(identical(observed, expected, num.eq = FALSE, single.NA = FALSE,
                        attrib.as.set = FALSE))
})

test_that("fit and market outputs align and contain finite values", {
  input <- small_bulk_input()
  object <- fit_small_bulk()
  ids <- colnames(input$expression)
  metadata <- data.frame(group = rep(c("ref", "cmp"), each = 3L),
                         row.names = ids)
  known <- names(input$gene_sets)
  share <- ps_known_coefficient_share(object)
  expect_identical(rownames(share), ids)
  expect_setequal(colnames(share), known)
  expect_true(all(is.finite(object$analysis_activity)))
  market <- ps_market_plot(object, metadata, group.by = "group",
                           group.1 = "cmp", group.2 = "ref",
                           alpha = FALSE, output = "table")
  fields <- c("Pathway", "dShare", "dStrength", "market_expected", "alpha",
              "quadrant_code")
  expect_true(all(fields %in% names(market)))
  direct <- market[market$Pathway %in% known, , drop = FALSE]
  expect_setequal(direct$Pathway, known)
  expect_true(all(is.finite(direct$dShare)))
  expect_true(all(is.finite(direct$dStrength)))

  alpha <- small_alpha()$table
  expect_setequal(alpha$target, known)
  expect_true(all(is.finite(alpha$alpha) & is.finite(alpha$market_expected)))
})

