test_that("SuperCell labels keep punctuation and distinguish missing from mixed labels", {
  fit <- list(membership = setNames(rep(c("U1", "U2"), each = 2), paste0("c", 1:4)))
  meta <- data.frame("drug arm/A" = c("treated", NA, NA, NA),
                     check.names = FALSE, row.names = names(fit$membership))
  aggregate_labels <- function(meta) {
    .ps_ph_metadata_for_units(fit, meta, c("U1", "U2"), names(meta), "ps_market_plot", TRUE)
  }
  units <- aggregate_labels(meta)
  expect_identical(names(units), "drug arm/A")
  expect_identical(units[["drug arm/A"]], c("treated", NA_character_))
  meta[2, 1] <- "other"
  expect_error(aggregate_labels(meta), "not unique within analysis unit 'U1'")
})

test_that("SuperCells retain numeric phenotypes, including wholly missing units", {
  fit <- share_measure_fixture()
  fit$fit_type <- "supercell"
  units <- rownames(fit$analysis_activity)
  fit$membership <- setNames(rep(units, each = 2L), paste0("cell", 1:8))
  age <- c(34, 57, NA, 49)
  cells <- data.frame(age = rep(age, each = 2L), row.names = names(fit$membership))
  cells$age[2] <- NA
  tab <- ps_phenotype_plot(fit, cells, group.by = "age", phenotype_type = "continuous",
                           output = "table")
  expected <- stats::cor(fit$analysis_activity[, "A"], age, use = "complete.obs")
  expect_equal(tab$association[tab$module == "A"], expected)
  expect_true(all(is.na(tab$p_value)))
  expect_true(all(tab$n_level == 3L))
})

test_that("exact Louvain uses the task seed with an existing reduction", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("SuperCell")
  original <- .ps_sw_save_rng()
  on.exit(.ps_sw_restore_rng(original))
  set.seed(107L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  ids <- paste0("c", 1:120)
  emb <- matrix(rnorm(1200), 120, dimnames = list(ids, paste0("PC_", 1:10)))
  counts <- Matrix::Matrix(1, 2, 120, sparse = TRUE, dimnames = list(c("g1", "g2"), ids))
  seu <- SeuratObject::CreateSeuratObject(counts)
  seu[["pca"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "PC_", assay = "RNA")
  cluster <- function() {
    suppressWarnings(.ps_sm_group_supercells(
      seu, "pca", 10L, target_metacells = 12L, max_fraction = 0.5,
      max_metacells = 120L, k_knn = 5L, do_approx = FALSE, approx_N = 2000L,
      block_size = 1000L, igraph_clustering = "louvain", seed = 1L,
      cell_split_condition = setNames(rep("S", 120), ids), split_num_cores = 1L,
      verbose = FALSE
    ))$membership
  }
  first <- cluster()
  set.seed(89L, kind = "L'Ecuyer-CMRG")
  expect_length(first, 120)
  expect_identical(cluster(), first)
})

test_that("mcRigor filtering reports samples lost from the fit", {
  skip_if_not_installed("Seurat")
  counts <- Matrix::Matrix(small_bulk_input()$expression, sparse = TRUE)
  meta <- data.frame(sample = rep(c("A", "B", "C"), each = 2), row.names = colnames(counts))
  seu <- SeuratObject::CreateSeuratObject(counts, meta.data = meta)
  fit <- .ps_fap_fit_seurat_units
  environment(fit) <- list2env(list(
    .ps_fap_prepare_seurat_pca = function(seu, ...) list(seurat = seu, source = "fixture"),
    .ps_sm_group_supercells = function(seu, ...) {
      list(membership = setNames(1:6, colnames(seu)))
    },
    .ps_sm_check_metacells = function(...) {
      labels <- setNames(rep(c("trustworthy", "dubious"), c(4, 2)), 1:6)
      list(mc_label = labels, trustworthy_metacells = 1:4, dubious_metacells = 5:6)
    },
    .ps_fd_fit_dictionary = function(...) NULL
  ), parent = environment(fit))
  pars <- c(.ps_sc_extra_defaults, .ps_core_defaults)
  pars$sample_column <- "sample"
  pars$verbose <- FALSE
  expect_warning(
    out <- fit(seu, counts, list(), pars, supercell = TRUE),
    "sample.* C passed mcRigor filtering.*2 of 3 samples"
  )
  expect_identical(out$aggregation$samples, 3L)
  expect_identical(out$aggregation$samples_in_fit, 2L)
  expect_identical(out$aggregation$dropped_sample_ids, "C")

  pars$drop_dubious <- FALSE
  kept <- fit(seu, counts, list(), pars, supercell = TRUE)
  expect_identical(kept$aggregation$samples_in_fit, 3L)
  expect_length(kept$aggregation$dropped_sample_ids, 0L)
})
