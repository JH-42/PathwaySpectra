test_that("pooled donors and shared libraries constrain only the selected units", {
  fit <- pseudobulk_donors()
  fit$metadata$donor <- fit$membership
  meta <- fit$analysis_metadata
  meta$group <- rep(c("pre", "post"), each = 4)
  meta$block <- rep(1:4, 2)
  meta$donor <- meta$sample_id
  compare <- function(pair = NULL, data = meta[8:1, ], method = "welch_t") {
    ps_find_markers(fit, data, group.by = "group", group.1 = "post", group.2 = "pre",
                    paired_by = pair, method = method, interval_features = character())$table
  }
  pathway <- function(pair = NULL, data = meta, test = "welch_t") {
    p <- ps_pathway_plot(fit, data, group.by = "group", group.1 = "post", group.2 = "pre",
                         paired_by = pair, test = test)
    attr(p, "ps_data")
  }
  phenotype <- function() {
    ps_phenotype_plot(fit, meta, group.by = "group", phenotype_type = "categorical",
                      output = "table")
  }
  fit$metadata$donor[1] <- "s5"
  expect_error(compare(), "Unit s1 contains more than one donor.*method='none'")
  expect_error(pathway(), "Unit s1 contains more than one donor.*test='none'")
  expect_error(compare("block"), "Unit s1 contains more than one donor")
  expect_error(pathway("block"), "Unit s1 contains more than one donor")
  expect_identical(unique(phenotype()$inference_reason), "mixed_donor_within_unit")
  expect_equal(sum(is.finite(phenotype()$p_value)), 0L)
  expect_equal(compare(method = "none")$delta, 4)
  expect_equal(pathway(test = "none")$delta, 4)
  omit <- meta
  omit$group[1] <- "other"
  expect_equal(compare("block", omit)$delta, 3)
  expect_equal(pathway("block", omit)$n_reference, 3L)
  no_pair <- meta
  no_pair$block[1] <- NA_integer_
  expect_equal(compare("block", no_pair)$n_reference, 3L)
  retained <- pathway("block", no_pair)
  expect_equal(c(retained$n_reference, retained$n_comparison), c(3L, 3L))
  x <- fit$analysis_activity[, "A"]
  expect_equal(retained$p_value, stats::t.test(x[6:8], x[2:4], paired = TRUE)$p.value)

  fit$metadata$donor[1] <- "\u3000"
  fit$metadata$sample_id <- fit$membership
  fit$metadata$sample_id[16] <- "second"
  x <- fit$analysis_activity[, "A"]
  expected <- stats::t.test(x[5:8], x[1:4])$p.value
  expect_equal(compare()$p_value, expected)
  expect_equal(pathway()$p_value, expected)
  fit$metadata$sample_id[9] <- "s1"
  expect_error(compare(), "Multiple analysis units share the same sample_id")
  expect_error(pathway(data = fit$metadata), "Multiple analysis units share the same sample_id")
  expect_identical(unique(phenotype()$inference_reason), "repeated_sample_id")
  paired <- stats::t.test(x[5:8], x[1:4], paired = TRUE)$p.value
  expect_equal(compare("block")$p_value, paired)
  expect_equal(pathway("block")$p_value, paired)
  meta$block[5:6] <- 2:1
  expect_error(compare("block"), "Multiple pairs share the same sample_id")
  expect_error(pathway("block"), "Multiple pairs share the same sample_id")
  expect_equal(compare(data = omit)$n_reference, 3L)
})

test_that("extra libraries cannot hide another unit with no sample ID", {
  fit <- pseudobulk_donors()
  fit$analysis_metadata$group <- rep(c("pre", "post"), each = 4)
  fit$analysis_metadata$block <- rep(1:4, 2)
  fit$metadata$donor <- fit$metadata$sample_id <- fit$membership
  fit$metadata$sample_id[1:2] <- NA_character_
  meta <- fit$analysis_metadata
  groups <- meta[c("group", "block")]
  gene <- function(data, pair = NULL) {
    ps_find_markers(fit, data, group.by = "group", group.1 = "post", group.2 = "pre",
                    paired_by = pair, method = "welch_t", interval_features = character())$table
  }
  pathway <- function(data, pair = NULL) {
    p <- ps_pathway_plot(fit, data, group.by = "group", group.1 = "post", group.2 = "pre",
                         paired_by = pair, test = "welch_t")
    attr(p, "ps_data")
  }
  missing <- function(data, message = "saved fit has no sample_id for unit s1.*No refit") {
    expect_error(gene(data), paste0(message, ".*method='none'"))
    expect_error(pathway(data), paste0(message, ".*test='none'"))
    expect_error(gene(data, "block"), message)
    expect_error(pathway(data, "block"), message)
    tab <- ps_phenotype_plot(fit, data, group.by = "group", phenotype_type = "categorical",
                             output = "table")
    expect_identical(unique(tab$inference_reason), "missing_sample_id")
    expect_equal(sum(is.finite(tab$p_value)), 0L)
  }
  missing(groups)
  fit$metadata$sample_id[16] <- "library2"
  missing(groups)
  missing(NULL)
  missing(meta[8:1, ])
  x <- fit$analysis_activity[, "A"]
  fixed <- transform(groups, sample_id = paste0("lib", 1:8))[8:1, ]
  expect_equal(gene(fixed)$p_value, stats::t.test(x[5:8], x[1:4])$p.value)
  expect_equal(pathway(fixed, "block")$p_value, stats::t.test(x[5:8], x[1:4], paired = TRUE)$p.value)
  omit <- groups
  omit$group[1] <- "other"
  expect_equal(gene(omit)$n_reference, 3L)
  expect_equal(pathway(omit, "block")$n_reference, 3L)

  cells <- fit$metadata
  cells$block <- rep(meta$block, each = 2)
  fit$metadata$sample_id <- NULL
  missing(cells[16:1, ], "sample_id is missing for unit s1.*your sample table")
  cells$sample_id[1] <- "first"
  expect_equal(gene(cells)$delta, 4)
  expect_equal(pathway(cells, "block")$delta, 4)
})

test_that("pseudobulk errors identify the saved sample even after reordering", {
  fit <- pseudobulk_donors()
  units <- sprintf("PB%05d", 1:8)
  samples <- sprintf("L%02d", 1:8)
  rownames(fit$analysis_activity) <- colnames(fit$analysis_expression) <- units
  fit$membership[] <- rep(units, each = 2)
  fit$analysis_metadata <- data.frame(
    unit_id = units, sample_id = samples, patient_id = samples, row.names = units
  )[8:1, ]
  fit$metadata$donor <- rep(samples, each = 2)
  meta <- data.frame(group = rep(c("pre", "post"), each = 4),
                     sample_id = samples, row.names = units)
  gene <- function() {
    ps_find_markers(fit, meta, group.by = "group", group.1 = "post",
                    group.2 = "pre", method = "welch_t")
  }
  pathway <- function() {
    ps_pathway_plot(fit, meta, group.by = "group", group.1 = "post",
                    group.2 = "pre", test = "welch_t")
  }
  meta$sample_id[1] <- NA
  expect_error(gene(), "missing for unit PB00001 \\(L01\\).*method='none'")
  expect_error(pathway(), "missing for unit PB00001 \\(L01\\).*test='none'")
  meta$sample_id <- NULL
  fit$metadata$donor[15] <- "other"
  expect_error(gene(), "Unit PB00008 \\(L08\\) contains more than one donor")
  expect_error(pathway(), "Unit PB00008 \\(L08\\) contains more than one donor")
  fit$analysis_metadata["PB00008", "sample_id"] <- NA
  expect_error(gene(), "no sample_id for unit PB00008\\. Check")
  expect_error(pathway(), "no sample_id for unit PB00008\\. Check")
})

test_that("limma distinguishes a singleton fit from displaying one row", {
  skip_if_not_installed("limma")
  skip_if_not_installed("statmod")
  fit <- pseudobulk_donors()
  fit$metadata$donor <- fit$membership
  meta <- fit$analysis_metadata
  meta$group <- rep(c("pre", "post"), each = 4)
  meta$block <- rep(1:4, 2)
  x <- fit$analysis_activity[, "A"]
  fit$analysis_activity <- cbind(B = 1, A = x)
  for (pair in list(NULL, "block")) {
    plot <- function(features = NULL) {
      p <- ps_pathway_plot(fit, meta, group.by = "group", group.1 = "post", group.2 = "pre",
                           paired_by = pair, test = "limma", pathways = features)
      attr(p, "ps_data")
    }
    gene <- ps_find_markers(fit, meta, group.by = "group", group.1 = "post", group.2 = "pre",
                            paired_by = pair, method = "limma", interval_features = character())$table
    expected <- stats::t.test(x[5:8], x[1:4], paired = !is.null(pair), var.equal = TRUE)
    full <- plot()
    expect_identical(full$status[full$pathway == "B"], "not_evaluable")
    for (tab in list(gene, full[full$pathway == "A", ])) {
      expect_equal(tab$n_family, 1L)
      expect_equal(tab$statistic, unname(expected$statistic))
      expect_equal(tab$p_value, expected$p.value)
      expect_equal(tab$q_value, expected$p.value)
    }
    expect_equal(gene$logFC, 4)
    fit$analysis_activity[, "B"] <- c(1, 2, 3, 4, 4, 3, 5, 6)
    both <- plot()
    one <- plot("A")
    expect_equal(one$n_family, 2L)
    expect_equal(one$p_value, both$p_value[both$pathway == "A"])
    expect_equal(one$q_value, both$q_value[both$pathway == "A"])
    fit$analysis_activity[, "B"] <- 1
  }
})

test_that("pseudobulks exclude numeric missing IDs and keep literal labels", {
  cells <- paste0("c", 1:6)
  meta <- data.frame(sample = c(1, 1, 2, 2, NaN, NA), label = c(1, NaN, 1, 2, 1, 2))
  units <- function() .ps_fap_pseudobulk_membership(meta, cells, "sample", "label")
  expected <- units()
  expect_identical(which(expected$valid), c(1L, 3L, 4L))
  expect_identical(expected$key_map$sample_id, c("1", "2", "2"))
  meta$sample <- I(matrix(meta$sample))
  expect_identical(units(), expected)
  meta$sample <- I(matrix(1:12, 6L))
  expect_error(units(), "one value per row")
  meta$sample <- c("NA", "NaN", "NaN", "NA", "\u3000", "\u00a0")
  expect_identical(units()$key_map$sample_id, c("NA", "NaN", "NA"))
  meta$sample[4] <- "NA\u00a0"
  expect_error(units(), "sample_column.*whitespace")
  meta$sample[4] <- "D 1"
  meta$label <- c("a", "a", "a", "a ", "z", "z")
  expect_error(units(), "label_column.*whitespace")
})

test_that("Seurat fit and projection reject ambiguous sample and patient columns", {
  skip_if_not_installed("Seurat")
  input <- small_bulk_input()
  cells <- SeuratObject::CreateSeuratObject(Matrix::Matrix(input$expression, sparse = TRUE))
  cells$sid <- rep(1:3, each = 2)
  cells$pid <- cells$sid
  fit <- suppressMessages(ps_fit_sc(cells, input$gene_sets, sample_column = "sid",
                                    supercell = FALSE, k = 2L, verbose = FALSE))
  bad <- cells
  names(bad@meta.data)[names(bad@meta.data) == "pid"] <- "sid"
  expect_error(ps_fit_pseudobulk(bad, "sid", input$gene_sets), "Duplicate metadata column")
  expect_error(ps_fit_sc(bad, input$gene_sets, sample_column = "sid"), "Duplicate metadata column")
  expect_error(ps_fit_spatial(bad, input$gene_sets, sample_column = "sid"), "Duplicate metadata column")
  for (project in list(ps_project_sc, ps_project_spatial)) {
    expect_error(project(fit, bad, sample_column = "sid"), "Duplicate metadata column")
    changed <- cells
    changed$pid[1] <- NaN
    expect_error(project(fit, changed, patient_column = "pid"), "patient_column.*missing")
    changed$sid <- c("x", "x\u3000", "y", "y", "z", "z")
    expect_error(project(fit, changed, sample_column = "sid"), "sample_column.*whitespace")
  }
})

test_that("bulk fit and projection use unambiguous sample identifiers", {
  fit <- fit_small_bulk()
  x <- as.matrix(fit$analysis_expression)
  meta <- data.frame(a = 1:6, a = 6:1, check.names = FALSE, row.names = colnames(x))
  expect_error(ps_project_bulk(fit, x, metadata = meta), "Duplicate metadata column")
  colnames(x)[2] <- "\u3000"
  expect_error(ps_project_bulk(fit, x), "non-empty")
  expect_error(ps_fit_bulk(x, small_bulk_input()$gene_sets), "unnamed columns")
  colnames(x)[2] <- paste0(colnames(x)[1], "\u00a0")
  expect_error(ps_project_bulk(fit, x), "trailing whitespace")
  expect_error(ps_fit_bulk(x, small_bulk_input()$gene_sets), "trailing whitespace")
})
