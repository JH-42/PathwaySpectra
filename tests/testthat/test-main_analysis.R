test_that("stored Known Share uses the same zero and tiny-positive denominators", {
  tiny <- .Machine$double.eps / 8
  activity <- matrix(
    c(0, 0, 2, 6, tiny, 3 * tiny), nrow = 3, byrow = TRUE,
    dimnames = list(c("zero", "ordinary", "tiny"), c("Known_A", "Known_B"))
  )
  roles <- data.frame(component = colnames(activity), role = rep("known", 2))
  out <- .ps_fd_allocation_coords(activity, activity, list(proportion_matrix = activity), roles)

  expect_identical(out$coefficient_within_known, out$nonalpha_coefficient_within_known$share_percent)
  expect_identical(out$contribution_within_known, out$nonalpha_contribution_within_known$share_percent)
  expect_identical(unname(out$coefficient_within_known["zero", ]), rep(NA_real_, 2))
  expect_identical(unname(out$coefficient_within_known["ordinary", ]), c(25, 75))
  expect_identical(unname(out$coefficient_within_known["tiny", ]), c(25, 75))
})

test_that("NULL selects the documented bounded discovery rank", {
  discovery <- outer(seq_len(16), seq_len(10), function(g, u) (g * (u + 1L)) %% 17L)
  fixed_default <- .ps_fd_select_rank(discovery, "bounded_dg")
  explicit_null <- .ps_fd_select_rank(discovery, NULL)

  expect_identical(explicit_null, fixed_default)
})

test_that("NNLS fit block failure identifies the first solver error", {
  expression <- matrix(c(1, 3, 2, 5), nrow = 2)
  solve <- function(block) {
    structure(matrix(1, nrow = ncol(block), ncol = 1),
              nnls_provenance = list(backend = "bppnnls_prod",
                                     fallback_error = "simulated direct worker failure",
                                     kkt = list(pass = TRUE)))
  }

  expect_error(
    .ps_fd_fit_nnls_blocks(expression, as.list(seq_len(2)), solve,
                           "nnls_provenance", "backend", "bppnnls"),
    "simulated direct worker failure"
  )
})

test_that("members of a fitted Reactome merge group report its active genes", {
  expression <- outer(seq_len(44), seq_len(12), function(g, u) 1 + (g * (u + 2L)) %% 23L)
  rownames(expression) <- paste0("g", seq_len(nrow(expression)))
  colnames(expression) <- paste0("s", seq_len(ncol(expression)))
  ids <- setNames(colnames(expression), colnames(expression))
  known <- list(Alias_A = paste0("g", 1:7), Known_A = paste0("g", 1:7), Known_B = paste0("g", 8:14))
  options <- .ps_core_defaults
  options$k <- 2L
  fit <- suppressWarnings(suppressMessages(do.call(.ps_fd_fit_dictionary, c(list(
    counts = expression, sample_id = ids, patient_id = ids, known_gene_sets = known,
    reactome = TRUE, input_scale = "log_expression"
  ), options))))

  members <- fit$known_component_status[c("Alias_A", "Known_A"), , drop = FALSE]
  expect_identical(members$active, c(TRUE, TRUE))
  expect_identical(members$active_genes, c(7L, 7L))
  expect_identical(intersect(c("Alias_A", "Known_A", "Alias_A + Known_A"),
                             colnames(fit$dictionary_matrix)), "Alias_A + Known_A")
})

test_that("HVG cutoff orders exact variance ties by gene ID even in the C locale", {
  genes <- c("a", "B", "_z")
  variance <- apply(matrix(rep(c(1, 2, 3), each = 3L), nrow = 3L), 1L, stats::var)
  locale <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", locale))
  original <- .ps_fd_hvg_names(variance, genes, 1L)
  Sys.setlocale("LC_COLLATE", "C")
  expect_identical(.ps_fd_hvg_names(variance, genes, 1L), "B")
  expect_identical(original, "B")
})

