test_that("Known Share reports tiny, zero, invalid and overflowing denominators", {
  activity <- rbind(
    positive = c(1, 3), tiny = c(1e-17, 1e-17), zero = c(0, 0),
    missing = c(NA_real_, 1), negative = c(-1, 10),
    infinite = c(Inf, 1), overflow = c(1e308, 1e308)
  )
  colnames(activity) <- c("A", "B")
  share <- .ps_ks_compute_known_share(activity, c("B", "A"))
  expected <- matrix(
    c(75, 25, 50, 50, rep(NA_real_, 10L)), ncol = 2L, byrow = TRUE,
    dimnames = list(rownames(activity), c("B", "A"))
  )

  expect_identical(share$share_percent, expected)
  expect_identical(share$known_columns, c("B", "A"))
  expect_identical(share$unit_status$denominator, c(4, 2e-17, 0, NA_real_, 9, Inf, Inf))
  expect_identical(share$unit_status$estimable, c(TRUE, TRUE, rep(FALSE, 5L)))
  expect_identical(share$unit_status$status,
                   c("ESTIMABLE", "TINY_POSITIVE", rep("NOT_ESTIMABLE", 5L)))
  expect_identical(
    share$unit_status$reason,
    c("POSITIVE_KNOWN_TOTAL", "EXACT_POSITIVE_DENOMINATOR_NO_EPS_FLOOR",
      "ZERO_KNOWN_TOTAL", "NONFINITE_KNOWN_VALUE", "NEGATIVE_KNOWN_VALUE",
      "NONFINITE_KNOWN_VALUE", "NONFINITE_KNOWN_TOTAL")
  )
})

test_that("duplicate gene rows keep input order and resolve equal means consistently", {
  expression <- rbind(g2 = c(1, 7), g1 = c(3, 5), g2 = c(7, 1), g3 = c(2, 6))
  colnames(expression) <- c("s2", "s1")
  expected_sum <- expression[c(1, 2, 4), , drop = FALSE]
  expected_sum["g2", ] <- c(8, 8)
  expected_max_mean <- expression[c(1, 2, 4), , drop = FALSE]

  for (input in list(expression, Matrix::Matrix(expression, sparse = TRUE))) {
    summed <- PathwaySpectra:::.ps_fap_merge_duplicate_genes(input, "sum")
    selected <- PathwaySpectra:::.ps_fap_merge_duplicate_genes(input, "max_mean")
    expect_identical(as.matrix(summed$expression), expected_sum)
    expect_identical(as.matrix(selected$expression), expected_max_mean)
    expect_identical(class(summed$expression), class(input))
    expect_identical(class(selected$expression), class(input))
    expect_identical(summed$provenance, list(
      rule = "sum", n_input_rows = 4L, n_output_rows = 3L, n_names_collapsed = 1L,
      table = data.frame(gene = "g2", n_rows = 2L)
    ))
    expect_identical(selected$provenance$table, data.frame(
      gene = "g2", n_rows = 2L, kept_input_row = 1L
    ))
  }
})

test_that("distinct gene rows preserve values and have no max-mean changes", {
  expression <- matrix(c(1, 2), dimnames = list(c("g2", "g1"), "s1"))
  result <- PathwaySpectra:::.ps_fap_merge_duplicate_genes(expression, "max_mean")
  expect_identical(result$expression, expression)
  expect_identical(result$provenance$table, data.frame(
    gene = character(), n_rows = integer(), kept_input_row = integer()
  ))
})

test_that("the bulk duplicate sum mode checks logging before reading expression", {
  condition <- tryCatch(
    ps_fit_bulk(stop("Expression was evaluated"), log = FALSE, duplicate_genes = "sum"),
    error = identity
  )
  expect_identical(class(condition), c("simpleError", "error", "condition"))
  expect_null(conditionCall(condition))
  expect_identical(conditionMessage(condition),
    paste0("duplicate_genes='sum' requires unlogged CPM or TPM. ",
           "Supply unlogged values and set log=TRUE."))
})

test_that("bulk Activity and allocation matrices cover the fitted samples", {
  fit <- fit_small_bulk()
  expect_identical(dim(fit$activity), c(6L, 6L))
  expect_identical(dim(fit$share), c(6L, 7L))
})

test_that("pathway filters read unique role columns and preserve pathway order", {
  fit <- share_measure_fixture()
  ids <- colnames(fit$activity)
  expect_identical(ps_pathways(fit, "known"), c("A", "B"))
  roles <- data.frame(component = rev(ids), role = rev(unname(fit$component_roles)))
  roles$role[roles$component == "A"] <- "background"
  fit$fit$component_roles <- roles["role"]
  expect_identical(ps_pathways(fit, "known"), c("A", "B"))
  fit$fit$component_roles <- roles
  expect_identical(ps_pathways(fit, "background"), c("A", "Background_noncore"))
  expect_identical(ps_pathways(fit, "known"), "B")

  for (field in c("component", "role")) {
    bad <- roles
    bad$extra <- rev(bad[[field]])
    names(bad)[3L] <- field
    fit$fit$component_roles <- bad
    expect_identical(ps_pathways(fit, "all"), ids)
    message <- paste0("Duplicate component_roles column name: ", field, ".")
    expect_identical(tryCatch(ps_pathways(fit, "known"), error = conditionMessage), message)

    names(bad)[names(bad) != field] <- "legacy"
    fit$fit$component_roles <- bad
    expect_identical(tryCatch(ps_pathways(fit, "known"), error = conditionMessage), message)
  }
})

test_that("bulk projection checks role columns before solving", {
  x <- matrix(1, dimnames = list("g1", "s1"))
  dictionary <- matrix(1, dimnames = list("g1", "A"))
  roles <- data.frame(component = "A", role = "known", role = "unknown", check.names = FALSE)
  parent <- list(dictionary_matrix = dictionary, solver_genes = "g1", component_roles = roles)
  fit <- structure(list(fit_type = "bulk", fit = parent), class = "psobj")
  expect_error(ps_project_bulk(fit, x), "Duplicate component_roles column name: role")
})

test_that("Known-coefficient Share sums to 100 for each sample", {
  share <- ps_known_coefficient_share(fit_small_bulk())
  expect_equal(unname(rowSums(share)), rep(100, 6))
})

test_that("paper Share uses the full Known coefficient sum on the requested unit axis", {
  object <- share_measure_fixture()
  expected <- rbind(s1 = c(2 / 3, 1 / 3), s2 = c(1 / 4, 3 / 4),
                    s3 = c(3 / 5, 2 / 5), s4 = c(NA_real_, NA_real_)) * 100
  colnames(expected) <- c("A", "B")
  expect_equal(ps_known_coefficient_share(object), expected)
  expected_display <- expected[c("s2", "s1"), , drop = FALSE]
  rownames(expected_display) <- c("c1", "c2")
  expect_equal(ps_known_coefficient_share(object, unit = "display"), expected_display)
})

test_that("all_share uses Known and retained Unknown coefficients", {
  object <- share_measure_fixture()
  expected <- object$analysis_activity[, c("A", "B", "Unknown_Test")]
  expected <- sweep(expected, 1L, rowSums(expected), "/") * 100
  expect_equal(.ps_ks_plot_values(object, "all_share"), expected)
  expect_equal(unname(expected["s4", "Unknown_Test"]), 100)

  object$fit$unknown_core <- list()
  expect_identical(.ps_ks_plot_values(object, "all_share"),
                   ps_known_coefficient_share(object))
})

test_that("bulk fitting rejects negative logCPM with duplicate gene rows", {
  input <- matrix(c(-2, -4, -1, 0), 2L,
                  dimnames = list(c("a", "a"), c("s1", "s2")))
  expect_error(
    ps_fit_bulk(input, gene_sets = list(A = "a"), log = FALSE, duplicate_genes = "max_mean"),
    "negative edgeR or voom logCPM"
  )
})

test_that("bulk projection checks the worker count before reading expression", {
  fit <- structure(list(fit_type = "bulk", fit = list(dictionary_matrix = matrix(1))),
                   class = "psobj")
  for (workers in list(0L, 1.5, 3e9, NA_real_, "2")) {
    problem <- tryCatch(
      ps_project_bulk(fit, stop("Expression was evaluated"), num_cores = workers),
      error = identity
    )
    expect_identical(conditionMessage(problem), "num_cores must be a positive integer.")
    expect_null(conditionCall(problem))
  }
})

test_that("printed summaries leave the full unit table available for inspection", {
  unit_table <- data.frame(unit_id = "unit_abc")
  fit <- structure(
    list(origin_api = "ps_fit_bulk", fit_type = "bulk", training_scale = "stored_scale",
         analysis_activity = matrix(1), activity = matrix(1), analysis_metadata = unit_table),
    class = "psobj"
  )
  result <- summary(fit)
  expect_identical(result$analysis_unit_table, unit_table)
  expect_identical(result$training_scale, "stored_scale")
  expect_length(grep("stored_scale", capture.output(print(fit)), fixed = TRUE), 0L)
  expect_length(grep("unit_abc", capture.output(print(result)), fixed = TRUE), 0L)
})

test_that("a projection cannot exclude every gene in its target pathway", {
  dictionary <- Matrix::Matrix(matrix(1, 1L, 1L, dimnames = list("a", "A")), sparse = TRUE)
  parent <- list(
    dictionary_matrix = dictionary,
    known_gene_sets_active = list(A = "a"),
    unknown_core = list(),
    parameters = list(overlap_alpha = 0)
  )
  expect_identical(.ps_pbul_bulk_dictionary(parent, NULL)$derivation$method,
                   "parent_dictionary")
  expect_error(.ps_pbul_bulk_dictionary(parent, list(A = "a")),
               "leave at least one active gene in 'A'")
})
