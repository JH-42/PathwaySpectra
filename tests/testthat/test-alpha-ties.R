test_that("load adjustment preserves ties across sample orders", {
  ids <- paste0("s", 1:12)
  meta <- data.frame(group = rep(c("A", "B"), each = 6L), row.names = ids)
  market <- function(activity) {
    fit <- structure(list(
      analysis_activity = activity,
      component_roles = setNames(rep("known", 4), LETTERS[1:4])
    ), class = c("psobj", "list"))
    ps_market_plot(fit, meta, group.by = "group", group.1 = "B", group.2 = "A",
                   alpha = TRUE, output = "table")
  }

  rows <- rbind(c(2, 1, 5, 5), c(3, 3, 2, 1), c(2, 4, 1, 3),
                c(2, 4, 4, 4), c(3, 2, 2, 2))
  activity <- rows[c(1, 1, 1, 1, 2, 3, 1, 1, 1, 1, 4, 5), ]
  dimnames(activity) <- list(ids, LETTERS[1:4])
  first <- market(activity)
  second <- market(activity[c(7:12, 1:6), ])
  expect_identical(first$dStrength, second$dStrength)
  expect_equal(first$alpha, second$alpha)
  expect_identical(first$quadrant_code, second$quadrant_code)

  activity[7:12, ] <- activity[1:6, ]
  expect_equal(market(activity)$dStrength, rep(0, 4))
})

test_that("a sparse deletion retains coordinates but no alpha or quadrant", {
  dictionary <- kronecker(diag(4), matrix(1, nrow = 2))
  dimnames(dictionary) <- list(paste0(rep(LETTERS[1:4], each = 2), 1:2), LETTERS[1:4])
  expression <- outer(1:8, 1:12, function(i, j) 1 + (i * j + i^2 + j^2) %% 17)
  dimnames(expression) <- list(rownames(dictionary), paste0("s", 1:12))
  expression["A2", 1:11] <- 0
  activity <- t(crossprod(dictionary, expression) / 2)
  meta <- data.frame(group = rep(c("A", "B"), each = 6L), row.names = colnames(expression))
  fit <- structure(list(
    origin_api = "ps_fit_bulk", training_scale = "supplied log-expression",
    analysis_expression = expression, analysis_activity = activity,
    analysis_metadata = meta, component_roles = setNames(rep("known", 4), LETTERS[1:4]),
    fit = list(dictionary_matrix = dictionary, raw_activity_matrix = activity)
  ), class = c("psobj", "list"))
  result <- ps_alpha_gene_sensitivity(fit, meta, "A", group.by = "group",
                                      group.1 = "B", group.2 = "A", output = "both")
  tab <- result$table
  expect_identical(tab$gene, c("A2", "A1"))
  expect_identical(tab$n_nonzero_without_gene, c(12L, 1L))
  expect_identical(tab$sparse_pass_without_gene, c(TRUE, FALSE))
  expect_identical(tab$status[2], "too_sparse")
  expect_identical(is.finite(tab$dStrength_without_gene), c(TRUE, TRUE))
  expect_identical(is.finite(tab$dShare_without_gene), c(TRUE, TRUE))
  expect_identical(is.finite(tab$delta_alpha), c(TRUE, FALSE))
  expect_identical(tab$market_expected_without_gene[2], NA_real_)
  expect_identical(tab$alpha_without_gene[2], NA_real_)
  expect_identical(tab$alpha_quadrant_without_gene[2], NA_character_)
  expect_identical(as.character(result$plot$data$gene), "A2")
})
