test_that("both market tables preserve Known alpha and exclude Unknown programs", {
  i <- seq_len(20)
  group <- as.numeric(i > 10)
  activity <- cbind(A = 1 + group, B = 1 + i %% 3, C = 1 + i / 10,
                    D = 3 - group, U = i %% 4 + 2 * group + 1)
  rownames(activity) <- paste0("s", i)
  meta <- data.frame(group = ifelse(group, "b", "a"), row.names = rownames(activity))
  roles <- data.frame(component = colnames(activity), role = c(rep("known", 4), "unknown"))
  fit <- list(component_roles = roles, unknown_core = list(U = "gene"))
  obj <- structure(list(analysis_activity = activity, analysis_metadata = meta,
                        fit = fit), class = c("psobj", "list"))
  market <- function(alpha) {
    ps_market_plot(obj, meta, group.by = "group", group.1 = "b", group.2 = "a",
                   alpha = alpha, output = "table")
  }
  reference <- market(TRUE)
  query <- market(FALSE)
  capitalized <- query
  capitalized$role <- ifelse(query$role == "known", " Known ", "Unknown")
  names(reference)[names(reference) == "Pathway"] <- "target"
  known <- reference$role == "known"
  expect_equal(sum(is.finite(reference$alpha)), 4L)
  for (coords in list(query, reference, capitalized)) {
    tab <- ps_alpha_from_coordinates(coords)$table
    expect_identical(tab$alpha, reference$alpha)
    expect_identical(tab$n_market[known], reference$n_market[known])
    expect_identical(tab$status[!known], "unknown_program")
    expect_identical(tab$role, coords$role)
  }
  separate <- ps_alpha_from_coordinates(query, reference)$table
  expect_identical(separate$alpha, reference$alpha)

  query$projection_known_eligible[1] <- FALSE
  expect_error(ps_alpha_from_coordinates(query, reference), "Known projection coverage")
  expect_error(ps_alpha_from_coordinates(reference, query), "Known projection coverage")
})

test_that("alpha coverage errors preserve the count and advice for large dictionaries", {
  targets <- paste0("target_", 1:1000)
  error <- tryCatch(.ps_pm_require_coverage(targets), error = identity)
  expect_match(conditionMessage(error), "1000 pathways.*alpha = FALSE")
  expect_match(conditionMessage(error), "target_1")
  expect_false(grepl("target_6", conditionMessage(error)))
})

test_that("external coordinates keep their support rules and saved exclusions", {
  x <- data.frame(target = LETTERS[1:4], dShare = 1:4, dStrength = (1:4) / 5,
                  status = c("ok", "ok", "unknown_program", "partial_coverage"),
                  n_nonzero = 10, n_units = 12)
  tab <- ps_alpha_from_coordinates(x)$table
  expect_identical(tab$status, x$status)
  expect_identical(tab$n_market, rep(2L, 4L))
  expect_identical(is.finite(tab$alpha), c(TRUE, TRUE, FALSE, FALSE))

  x <- x[1:3, ]
  x$alpha_status <- x$status
  x$status <- "ok"
  x$alpha_estimand <- "not_requested"
  limited <- ps_alpha_from_coordinates(x)$table
  expect_identical(limited$status, c(rep("too_few_market_points", 2), "unknown_program"))
  expect_identical(limited$alpha, rep(NA_real_, 3))
})

test_that("Cliff's delta accommodates more than 2^31 pairs", {
  group <- rep(c("a", "b"), each = 50000L)
  expect_identical(.ps_pm_cliff_delta(as.numeric(group == "a"), group, "a", "b"), 1)
})
