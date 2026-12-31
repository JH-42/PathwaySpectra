test_that("SuperCell workers are checked before reading the Seurat object", {
  invalid <- list(0L, 1.5, 3e9, NA_real_, "2")
  for (workers in invalid) {
    problem <- tryCatch(
      ps_fit_sc(stop("Seurat object was evaluated"), metacell_num_cores = workers),
      error = identity
    )
    expect_identical(conditionMessage(problem), "metacell_num_cores must be a positive integer.")
    expect_null(conditionCall(problem))
  }
})

test_that("pseudobulk accepts round-off within the raw-count tolerance", {
  skip_if_not_installed("Seurat")
  counts <- outer(seq_len(44), seq_len(12), function(g, u) 1 + (g * (u + 2L)) %% 23L)
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  counts[1, ] <- c(2^24, 1e-9, 1e-9, rep(0, 9))
  meta <- data.frame(sample = c("A", "B", "B", rep(c("C", "D", "E"), each = 3)),
                     row.names = colnames(counts))
  sample_counts <- Matrix::Matrix(counts, sparse = TRUE)
  seu <- SeuratObject::CreateSeuratObject(sample_counts, meta.data = meta)
  sets <- list(A = paste0("g", 1:7), B = paste0("g", 8:14), C = paste0("g", 15:21))
  fit <- suppressMessages(ps_fit_pseudobulk(
    seu, "sample", sets, k = 2L, verbose = FALSE, nmf_algo = c(method = "HALS")
  ))
  expect_identical(fit$fit$parameters$nmf_algo, "HALS")
  expect_identical(fit$fit$provenance$nmf_backend, "portable_hals")

  expect_identical(fit$aggregation$raw_count_sum_identity, TRUE)
  expect_identical(fit$aggregation$samples, 5L)
})

test_that("unmapped mcRigor labels explain why requested filtering stops", {
  skip_if_not_installed("Seurat")
  clone <- function(fun, bindings) {
    eval(call("function", formals(fun), body(fun)), list2env(bindings, parent = environment(fun)))
  }
  paths <- character()
  mc <- clone(.ps_sm_check_metacells, list(
    .ps_si_require_package = function(...) invisible(TRUE),
    `::` = function(package, name) {
      package <- as.character(substitute(package))
      name <- as.character(substitute(name))
      if (identical(package, "mcRigor") && identical(name, "mcRigor_DETECT")) {
        return(function(output_file, ...) {
          paths <<- c(paths, output_file)
          saveRDS(1L, output_file)
          list(mc_res = "trustworthy", obj_metacell = NULL)
        })
      }
      getExportedValue(package, name)
    }
  ))
  fit <- clone(.ps_fap_fit_seurat_units, list(
    .ps_fap_prepare_seurat_pca = function(seu, ...) list(seurat = seu, source = "fixture"),
    .ps_sm_group_supercells = function(seu, ...) {
      list(membership = setNames(seq_len(ncol(seu)), colnames(seu)), target_audit = list())
    },
    .ps_sm_check_metacells = mc
  ))
  counts <- matrix(seq_len(12), 3, 4, dimnames = list(c("g1", "g2", "g3"), paste0("c", 1:4)))
  counts <- Matrix::Matrix(counts, sparse = TRUE)
  meta <- data.frame(sample = c("A", "A", "B", "B"), row.names = colnames(counts))
  seu <- SeuratObject::CreateSeuratObject(counts, meta.data = meta)
  pars <- c(.ps_sc_extra_defaults, .ps_core_defaults)
  pars$sample_column <- "sample"
  pars$verbose <- FALSE

  expect_warning(
    expect_error(fit(seu, counts, list(), pars, supercell = TRUE),
                 "requested filtering cannot be applied"),
    "Cannot recover metacell names for status mapping"
  )
  expect_length(paths, 1L)
  expect_identical(normalizePath(dirname(paths)), normalizePath(tempdir()))
  expect_identical(file.exists(paths), FALSE)
})

test_that("PCA distinguishes a named input from a long vector embedded in a call", {
  expect_silent(.ps_sc_check_seurat_calls(calls = list(quote(ps_fit_sc(seu)))))
  expect_silent(.ps_sc_check_seurat_calls(calls = list(quote(ps_fit_sc(seu, )))))
  expect_silent(.ps_sc_check_seurat_calls(calls = list(call("wrapper", integer(16384L)))))
  expect_error(
    .ps_sc_check_seurat_calls(calls = list(call("wrapper", integer(16385L)))),
    "long vector passed directly as an argument",
    class = "ps_seurat_parenting_compatibility_error"
  )
  expect_error(
    .ps_sc_check_seurat_calls(calls = list(call("wrapper", structure(list(), class = "Seurat")))),
    "Seurat object to be passed by name",
    class = "ps_seurat_parenting_compatibility_error"
  )
})
test_that("SuperCell orders sample strata by their IDs with radix order", {
  strata <- factor(c("b", "A", "_z", "A"), levels = c("b", "_z", "A"))
  expect_identical(.ps_sm_strata(strata), c("A", "_z", "b"))
})

test_that("SuperCell quotas remain finite across the integer product limit", {
  for (size in c(1431655L, 1431656L, 1500000L)) {
    result <- .ps_sm_apportion_metacells(c(B = 80000L, A = size), 1500L)
    allocation <- result$table
    expected <- if (size == 1500000L) c(1424L, 76L) else c(1421L, 79L)
    expect_identical(allocation$stratum_id, c("A", "B"))
    expect_identical(allocation$allocated_target, expected)
    expect_equal(sum(allocation$proportional_quota), 1500)
    expect_identical(sum(allocation$allocated_target), result$audit$effective_target)
  }
})

test_that("fallback labels reserve real samples and other missing cells' labels", {
  cells <- c("c1", "c1.1", "c2", "c3", "c4", "c5")
  ids <- c(NA, " ", " c1 ", "c1.2", "c1.2", NA)
  expected <- c("c1.3", "c1.1", " c1 ", "c1.2", "c1.2", "c5")
  expect_identical(.ps_fap_projection_samples(ids, cells), expected)
  expect_identical(.ps_fap_projection_samples(rev(ids), rev(cells)), rev(expected))
})

test_that("cell and spot projections retain sample identity and the original missing value", {
  skip_if_not_installed("Seurat")
  input <- small_bulk_input()
  counts <- Matrix::Matrix(input$expression, sparse = TRUE)
  seu <- SeuratObject::CreateSeuratObject(counts)
  seu$sid <- colnames(seu)
  fit <- suppressMessages(ps_fit_sc(
    seu, input$gene_sets, supercell = FALSE, sample_column = "sid", k = 2L, verbose = FALSE
  ))
  seu$orig.ident <- c(NA, "s1", "s1.1", "s1", "E", "F")
  expected <- c("s1.2", "s1", "s1.1", "s1", "E", "F")
  for (project in list(ps_project_sc, ps_project_spatial)) {
    projected <- project(fit, seu, verbose = FALSE)
    expect_identical(projected$analysis_metadata$sample_id, expected)
    expect_identical(projected$analysis_metadata$patient_id, expected)
    expect_identical(projected$metadata$orig.ident, unname(seu$orig.ident))
    expect_identical(projected$membership, setNames(colnames(seu), colnames(seu)))
  }
})

test_that("excluded pseudobulk cells cannot borrow a fitted sample's display label", {
  skip_if_not_installed("Seurat")
  input <- small_bulk_input()
  counts <- Matrix::Matrix(input$expression, sparse = TRUE)
  seu <- SeuratObject::CreateSeuratObject(counts)
  label <- "not_in_fit__s1"
  seu$sid <- c(NA, label, label, paste0(label, ".1"), "E", "F")
  fit <- suppressMessages(ps_fit_pseudobulk(seu, "sid", input$gene_sets, k = 2L, verbose = FALSE))
  expected <- c(paste0(label, ".2"), unname(seu$sid[-1]))
  expect_identical(fit$projection$unit_metadata$sample_id, expected)
  expect_identical(fit$projection$unit_metadata$patient_id, expected)
  expect_identical(fit$aggregation$cells_excluded, 1L)
  expect_identical(fit$aggregation$cells_used, 5L)
  expect_identical(fit$aggregation$raw_count_sum_identity, TRUE)
  expect_identical(names(fit$membership), colnames(seu))
  expect_identical(unname(fit$membership), c(NA, sprintf("PB%05d", c(1L, 1:4))))
})

