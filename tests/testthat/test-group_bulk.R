group_bulk_fixture <- function(x = 0:8) {
  ids <- paste0("s", seq_along(x))
  expr <- rbind(A = x, B = x^2)
  colnames(expr) <- ids
  structure(
    list(fit_type = "bulk", analysis_expression = expr,
         analysis_activity = matrix(x, dimnames = list(ids, "P")),
         fit = list(training_expression = expr)),
    class = c("psobj", "list")
  )
}

test_that("default gene grouping follows the paper's RNA cut on training values", {
  fit <- fit_small_bulk()
  ids <- rownames(fit$analysis_activity)
  meta <- data.frame(status = LETTERS[1:6], row.names = rev(ids))
  x <- as.numeric(fit$fit$training_expression["g1", ids])
  expected <- cut(x, stats::quantile(x, c(0, 1/3, 2/3, 1), na.rm = TRUE),
                  labels = c("Low", "Mid", "High"), include.lowest = TRUE)
  expected <- as.character(expected)
  expected[expected == "Mid"] <- NA_character_
  out <- ps_group_bulk(fit, meta, gene = "g1")
  expect_identical(rownames(out), ids)
  expect_identical(out$status, rev(meta$status))
  expect_identical(out$ps_group, expected)
  expect_equal(out$ps_value, x)
  expect_equal(x, as.numeric(log2(small_bulk_input()$expression["g1", ids] + 1)))
})

test_that("tertiles keep ties on the right-closed side and reject repeated breaks", {
  fit <- group_bulk_fixture(c(0, 1, 2, 2, 4, 5, 5, 7, 8, 9))
  meta <- data.frame(row.names = rownames(fit$analysis_activity))
  out <- ps_group_bulk(fit, meta, gene = "A")
  expect_identical(out$ps_group, c(rep("Low", 4), rep(NA_character_, 3), rep("High", 3)))
  expect_equal(attr(out, "ps_grouping"),
               list(source = "gene", variable = "A", method = "tertiles",
                    lower = 2, upper = 5))
  for (x in list(c(0, 0, 0, 0, 1:6), c(1:6, 7, 7, 7, 7), c(1:3, 4, 4, 4, 4, 5:7))) {
    expect_error(ps_group_bulk(group_bulk_fixture(x), meta, gene = "A"),
                 "Tertile breaks coincide")
  }
})

test_that("multiple exact gene IDs use the fitted scale and sample order", {
  fit <- group_bulk_fixture()
  ids <- rownames(fit$analysis_activity)
  meta <- data.frame(id = rev(ids), group = "original")
  fit$analysis_expression <- Matrix::Matrix(fit$analysis_expression[, rev(ids)],
                                            sparse = TRUE)
  fit$fit$training_expression <- Matrix::Matrix(fit$fit$training_expression,
                                                sparse = TRUE)
  out <- ps_group_bulk(fit, meta, gene = c("B", "A"), sample_column = "id",
                       split_method = "quartiles", score_method = "mean_expression")
  expect_identical(out$id, ids)
  expect_identical(out$group, rep("original", 9))
  expect_identical(out$ps_value, (0:8 + (0:8)^2) / 2)
  expect_identical(out$ps_group, rep(c("Low", NA_character_, "High"), each = 3))
  expect_identical(attr(out, "ps_grouping")$variable, c("B", "A"))
  expect_identical(attr(out, "ps_grouping")$score_method, "mean_expression")
  expect_error(ps_group_bulk(fit, meta, gene = c("A", "a"), sample_column = "id"),
               "absent.*a")
  expect_error(ps_group_bulk(fit, meta, gene = c("A", "A"), sample_column = "id"),
               "unique")
  fit$fit$training_expression["B", "s1"] <- 1
  expect_error(ps_group_bulk(fit, meta, gene = "B", sample_column = "id"),
               "training expression")
  colnames(fit$analysis_expression)[1] <- "other"
  expect_error(ps_group_bulk(fit, meta, gene = "A", sample_column = "id"),
               "Expression sample IDs")
})

test_that("multiple genes default to mean z-scores across all fitted samples", {
  fit <- group_bulk_fixture()
  a <- 0:8
  b <- 10 * c(2, 0, 1, 3, 7, 5, 6, 8, 4)
  fit$analysis_expression["B", ] <- b
  fit$fit$training_expression <- fit$analysis_expression
  meta <- data.frame(id = c("extra", rev(rownames(fit$analysis_activity))))
  out <- ps_group_bulk(fit, meta, c("A", "B"), NULL, "tertiles", NULL, "id")
  explicit <- ps_group_bulk(fit, meta, gene = c("A", "B"), sample_column = "id",
                            score_method = "mean_z")
  z <- function(x) (x - mean(x)) / sqrt(sum((x - mean(x))^2) / (length(x) - 1))
  expected <- (z(a) + z(b)) / 2
  expect_identical(out, explicit)
  expect_equal(out$ps_value, expected)
  expect_identical(attr(out, "ps_grouping")$score_method, "mean_z")
  expect_equal(attr(out, "ps_grouping")$lower,
               stats::quantile(expected, 1/3, names = FALSE))
  expect_equal(attr(out, "ps_grouping")$upper,
               stats::quantile(expected, 2/3, names = FALSE))
})

test_that("gene entry accepts a vector or one delimited string without empty IDs", {
  fit <- group_bulk_fixture()
  meta <- data.frame(row.names = rownames(fit$analysis_activity))
  genes <- c("A", "B")
  expected <- ps_group_bulk(fit, meta, gene = genes)
  for (entry in list(" A ,\tB ", "A\uff0c B", "A \n B", c(" A", "B "))) {
    expect_identical(ps_group_bulk(fit, meta, gene = entry), expected)
  }
  expect_identical(.ps_gb_genes("a, B\uff0c c.1\tD-E\nF"), c("a", "B", "c.1", "D-E", "F"))
  expect_null(.ps_gb_genes(NULL))
  for (bad in c(",A", "A,", "A,,B", "A, \t\uff0cB", " A\uff0c ")) {
    expect_error(ps_group_bulk(fit, meta, gene = bad), "Empty gene ID")
  }
  for (bad in list("A,A", "A \tA", "", "  ", c("A", " A "))) {
    expect_error(ps_group_bulk(fit, meta, gene = bad), "unique, nonempty")
  }
  expect_error(ps_group_bulk(fit, meta, gene = c("A,B", "C")), "one ID")
  expect_error(ps_group_bulk(fit, meta, gene = c("A", NA)), "character vector")
  expect_error(ps_group_bulk(fit, meta, gene = "A B", split_method = "detected"),
               "single gene")
})

test_that("mean_z reports every constant gene and validates the method", {
  fit <- group_bulk_fixture()
  meta <- data.frame(score = 1:9, row.names = rownames(fit$analysis_activity))
  fit$analysis_expression <- rbind(fit$analysis_expression, C = 1, D = 0)
  fit$fit$training_expression <- fit$analysis_expression
  genes <- c("A", "C", "D")
  expect_error(ps_group_bulk(fit, meta, gene = genes), "zero.*C, D")
  out <- ps_group_bulk(fit, meta, gene = genes, score_method = "mean_expression")
  expect_equal(out$ps_value, (0:8 + 1) / 3)
  for (bad in list("mean", "z", NA_character_, c("mean_z", "mean_expression"))) {
    expect_error(ps_group_bulk(fit, meta, gene = genes, score_method = bad),
                 "score_method")
  }
  expect_error(ps_group_bulk(fit, meta, gene = "A", score_method = "mean_z"),
               "only with multiple genes")
  expect_error(ps_group_bulk(fit, meta, phenotype = "score",
                             score_method = "mean_expression"),
               "only with multiple genes")
})

test_that("only observed fitted phenotypes determine thresholds", {
  fit <- group_bulk_fixture()
  ids <- rownames(fit$analysis_activity)
  meta <- data.frame(id = c("extra", rev(ids)),
                     score = factor(c("unused", "NA", NA, " ", "6 ", "5", "4",
                                      "3", " 2", "-1e0")))
  out <- ps_group_bulk(fit, meta, phenotype = "score", split_method = "median",
                       sample_column = "id")
  expect_identical(out$ps_value, c(-1, 2:6, NA_real_, NA_real_, NA_real_))
  expect_identical(out$ps_group, rep(c("Low", "High", NA_character_), each = 3))
  expect_equal(attr(out, "ps_grouping"),
               list(source = "phenotype", variable = "score", method = "median",
                    lower = 3.5, upper = 3.5))
  expect_identical(out$score, meta$score[10:2])
  expect_identical(names(meta), c("id", "score"))
})

test_that("median, cutoff and detected keep the threshold itself in Low", {
  fit <- group_bulk_fixture(c(0, 0, 1, 2, 2, 2, 4, 5, 6))
  meta <- data.frame(score = c(0, 0, 1, 2, 2, 2, 4, 5, 6),
                     row.names = rownames(fit$analysis_activity))
  median <- ps_group_bulk(fit, meta, phenotype = "score", split_method = "median")
  fixed <- ps_group_bulk(fit, meta, gene = "A", split_method = "cutoff", cutoff = 2)
  detected <- ps_group_bulk(fit, meta, gene = "A", split_method = "detected")
  expect_identical(median$ps_group, rep(c("Low", "High"), c(6, 3)))
  expect_identical(fixed$ps_group, median$ps_group)
  expect_identical(detected$ps_group, rep(c("Low", "High"), c(2, 7)))
  expect_equal(attr(detected, "ps_grouping")$upper, 0)
})

test_that("ambiguous sources, invalid values and unusable groups fail clearly", {
  fit <- group_bulk_fixture()
  meta <- data.frame(score = 1:9, row.names = rownames(fit$analysis_activity))
  expect_error(ps_group_bulk(fit$fit, meta, gene = "A"), "bulk psobj")
  other <- fit
  other$fit_type <- "pseudobulk"
  expect_error(ps_group_bulk(other, meta, gene = "A"), "bulk psobj")
  expect_error(ps_group_bulk(fit, meta), "exactly one")
  expect_error(ps_group_bulk(fit, meta, gene = "A", phenotype = "score"), "exactly one")
  expect_error(ps_group_bulk(fit, meta, phenotype = "missing"), "one metadata")
  expect_error(ps_group_bulk(fit, meta, gene = "A", sample_column = "missing"),
               "sample_column")
  expect_error(ps_group_bulk(fit, meta[-2, , drop = FALSE], gene = "A"), "s2")
  expect_error(ps_group_bulk(fit, transform(meta, id = "s1"), gene = "A",
                             sample_column = "id"), "unique")
  for (field in c("ps_group", "ps_value")) {
    existing <- meta
    existing[[field]] <- "original"
    expect_error(ps_group_bulk(fit, existing, gene = "A"), "reserve")
  }
  for (bad in list(Inf, NaN, "NaN", "Inf", "case")) {
    invalid <- meta
    invalid$score[1] <- bad
    expect_error(ps_group_bulk(fit, invalid, phenotype = "score"), "finite numbers")
  }
  for (bad in list(NULL, "1", NA_real_, Inf, c(1, 2))) {
    expect_error(ps_group_bulk(fit, meta, gene = "A", split_method = "cutoff",
                               cutoff = bad), "finite numeric cutoff")
  }
  expect_error(ps_group_bulk(fit, meta, gene = "A", cutoff = 1), "only with")
  expect_error(ps_group_bulk(fit, meta, gene = c("A", "B"), split_method = "detected"),
               "single gene")
  expect_error(ps_group_bulk(fit, meta, phenotype = "score", split_method = "detected"),
               "single gene")
  expect_error(ps_group_bulk(fit, meta, gene = "A", split_method = "detected"),
               "Low = 1, High = 8")
  fit$analysis_expression["A", 1] <- -1
  expect_error(ps_group_bulk(fit, meta, gene = "A", split_method = "detected"),
               "non-negative")
  expect_error(ps_group_bulk(fit, transform(meta, score = NA_real_), phenotype = "score"),
               "four observed")
  expect_error(ps_group_bulk(fit, transform(meta, score = 1), phenotype = "score",
                             split_method = "quartiles"), "Quartile breaks coincide")
})
