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

