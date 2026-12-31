test_that("condition cost matches the reference point estimate", {
  expect_equal(small_condition_cost()$delta_point, 2, tolerance = 1e-10)
})

test_that("condition cost requires unambiguous role columns before solving or reporting", {
  D <- diag(2)
  dimnames(D) <- list(c("g1", "g2"), c("A", "B"))
  X <- matrix(2:5, 2L, dimnames = list(rownames(D), c("s1", "s2")))
  input <- list(complete_component_domain = TRUE, dictionary_matrix = D,
                solver_expression = X, input_scale = "test")
  solve_cost <- function(roles) {
    input$component_roles <- roles
    ps_condition_cost(input, "A", c(s1 = -1, s2 = 1))
  }
  roles <- data.frame(component = c("B", "A"), role = c("unknown", "known"), fitted = TRUE)
  cost <- solve_cost(roles)
  get_known <- function(x) ps_condition_pathway(x, view = "absolute", exclude_target = FALSE, roles = "known")
  known <- get_known(cost)
  expect_identical(known$component, "A")
  expect_equal(known$effect, -2, tolerance = 1e-10)
  expect_equal(cost$delta_point, 2, tolerance = 1e-10)
  for (name in names(roles)) {
    bad <- roles
    bad$extra <- if (name == "fitted") !bad$fitted else rev(bad[[name]])
    names(bad)[4L] <- name
    message <- paste0("Duplicate component_roles column name: ", name, ".")
    expect_identical(tryCatch(solve_cost(bad), error = conditionMessage), message)
    expect_identical(tryCatch(solve_cost(as.list(bad)), error = conditionMessage), message)
    cost$provenance$component_roles <- bad
    expect_identical(tryCatch(ps_condition_pathway(cost), error = conditionMessage), message)
    single <- roles
    single[[name]] <- matrix(roles[[name]], ncol = 1L)
    expect_identical(get_known(solve_cost(single)), known)
    bad <- roles
    bad[[name]] <- cbind(roles[[name]], rev(roles[[name]]))
    expect_identical(tryCatch(solve_cost(bad), error = conditionMessage),
                     "Each component_roles field must have one value per row.")
  }
})

test_that("condition cost identifies malformed dictionaries and expression inputs", {
  D <- diag(2)
  dimnames(D) <- list(c("g1", "g2"), c("A", "B"))
  X <- matrix(2:5, 2L, dimnames = list(rownames(D), c("s1", "s2")))
  cost <- function(D, X) {
    input <- list(complete_component_domain = TRUE, dictionary_matrix = D,
                  solver_expression = X, input_scale = "test")
    tryCatch(ps_condition_cost(input, "A", c(s1 = -1, s2 = 1)), error = conditionMessage)
  }
  expect_identical(cost(-D, X),
    "The dictionary (D) must be a non-empty numeric matrix with finite, non-negative entries.")
  expect_identical(cost(D, -X),
    "The solver expression (X) must be a non-empty numeric matrix with finite, non-negative entries.")
  rownames(D) <- rownames(X) <- c("g1", "g1")
  expect_identical(cost(D, X), "Row names in the dictionary (D) must be unique and non-empty.")
  rownames(D) <- rownames(X) <- c("g1", "g2")
  colnames(D) <- c("A", "A")
  expect_identical(cost(D, X), "Column names in the dictionary (D) must be unique and non-empty.")
})

test_that("a clean R session reads saved sparse condition-cost inputs", {
  location <- find.package("PathwaySpectra")
  skip_if_not(file.exists(file.path(location, "Meta", "package.rds")),
              "This test requires the installed package in a new R process.")
  genes <- c("g1", "g2")
  dictionary <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = c(1, 1),
                                      dimnames = list(genes, c("A", "B")))
  expression <- Matrix::sparseMatrix(i = rep(1:2, 2), j = rep(1:2, each = 2),
                                      x = 2:5, dimnames = list(genes, c("s1", "s2")))
  fixture <- tempfile(fileext = ".rds")
  saveRDS(list(complete_component_domain = TRUE, dictionary_matrix = dictionary,
               solver_expression = expression, input_scale = "fixture"), fixture)
  runner <- tempfile(fileext = ".R")
  writeLines(c(
    "args <- commandArgs(trailingOnly = TRUE)",
    ".libPaths(c(args[[1L]], .libPaths()))",
    "library(PathwaySpectra, lib.loc = args[[1L]])",
    "stopifnot(!'package:Matrix' %in% search())",
    "input <- readRDS(args[[2L]])",
    "cost <- ps_condition_cost(input, target = 'A', contrast_weights = c(s1 = -1, s2 = 1))",
    "stopifnot(isTRUE(all.equal(cost$delta_point, 2, tolerance = 1e-10)))"
  ), runner)
  on.exit(unlink(c(fixture, runner)))
  checked <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(c(runner, dirname(location), fixture))),
    stdout = TRUE, stderr = TRUE))
  expect_null(attr(checked, "status"), info = paste(checked, collapse = "\n"))
})





test_that("condition cost reports a short summary and signed contributions", {
  D <- diag(2)
  dimnames(D) <- list(c("g1", "g2"), c("A", "B"))
  X <- matrix(c(2, 3, 4, 5), 2, dimnames = list(rownames(D), c("s1", "s2")))
  data <- list(complete_component_domain = TRUE, dictionary_matrix = D,
               solver_expression = X, input_scale = "test")
  cost <- ps_condition_cost(data, target = "A", contrast_weights = c(s1 = -1, s2 = 1))
  genes <- ps_condition_gene(cost)
  expect_identical(cost$status, "ok")
  expect_identical(cost$baseline$rss, sum((D %*% cost$baseline$H - X)^2))
  expect_identical(cost$constrained$rss, sum((D %*% cost$constrained$H - X)^2))
  expect_identical(genes$sums_match, TRUE)
  expect_identical(genes$signed_rank$kappa_g / cost$delta_point, genes$signed_rank$kappa_ratio)
  expect_output(print(cost), "Condition cost for A")
  expect_length(capture.output(print(cost)), 4L)
})

test_that("condition cost propagates errors from the caller", {
  D <- diag(2)
  dimnames(D) <- list(c("g1", "g2"), c("A", "B"))
  X <- matrix(c(2, 3, 4, 5), 2, dimnames = list(rownames(D), c("s1", "s2")))
  data <- list(complete_component_domain = TRUE, dictionary_matrix = D,
               solver_expression = X, input_scale = "test")
  expect_error(ps_condition_cost(data, target = "A", contrast_weights = c(s1 = -1, s2 = 1),
    boundary = function() stop("Stop the calculation.")), "Stop the calculation.", class = "simpleError")
})

