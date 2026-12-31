test_that("global contrast options preserve marker and pathway direction", {
  skip_if_not_installed("limma")
  skip_if_not_installed("statmod")
  fit <- share_measure_fixture()
  ids <- paste0("s", 1:8)
  meta <- data.frame(group = rep(c("ref", "cmp"), each = 4), pair = rep(1:4, 2),
                     sample_id = ids, patient_id = ids, row.names = ids)
  counts <- outer(1:96, 1:8, function(i, j) floor(100 + j + i / 2 + 19 * sin(1.3 * i * j)))
  dimnames(counts) <- list(paste0("g", 1:96), ids)
  counts[1, 5:8] <- counts[1, 5:8] + 120
  fit$analysis_metadata <- meta
  fit$analysis_expression <- log2(counts + 1)
  fit$training_scale <- "log2(CPM + 1)"
  fit$analysis_activity <- t(fit$analysis_expression[1:2, ])
  colnames(fit$analysis_activity) <- c("A", "B")
  compare <- function(coding, pair) {
    old <- options(contrasts = c(coding, "contr.poly"))
    on.exit(options(old))
    args <- list(psobj = fit, metadata = meta[8:1, ], paired_by = pair,
                 group.by = "group", group.1 = "cmp", group.2 = "ref")
    plot <- do.call(ps_pathway_plot, c(args, list(test = "limma")))
    tab <- attr(plot, "ps_data")
    args$interval_features <- character()
    limma <- do.call(ps_find_markers, args)$table
    expect_equal(limma$logFC, limma$delta)
    expect_gt(tab$statistic[tab$pathway == "A"], 0)
    result <- list(limma = limma$logFC, pathway = tab$statistic)
    if (requireNamespace("edgeR", quietly = TRUE)) {
      edge <- do.call(ps_find_markers, c(args, list(method = "edger", counts = counts)))
      result$edger <- edge$table$logFC
      expect_gt(result$edger[1], 0)
    }
    result
  }
  for (pair in list(NULL, "pair")) {
    expected <- compare("contr.treatment", pair)
    expect_equal(compare("contr.sum", pair), expected)
    expect_equal(compare("contr.helmert", pair), expected)
  }
})

test_that("ambiguous group, sample and donor fields fail before alignment", {
  fit <- pseudobulk_donors()
  ids <- rownames(fit$analysis_metadata)
  arm <- rep(c("pre", "post"), each = 4)
  meta <- data.frame(arm = arm, arm = rev(arm), id = ids, row.names = ids, check.names = FALSE)
  markers <- function(data) {
    ps_find_markers(fit, data, group.by = "arm", group.1 = "post", group.2 = "pre")
  }
  weights <- function(data) .ps_cg_contrast_weights(data, ids, "arm", "post", "pre", "id")
  expect_error(markers(meta), "Duplicate metadata column name: arm")
  expect_error(weights(meta), "Duplicate metadata column name: arm")
  names(meta)[2] <- "id"
  expect_error(weights(meta), "Duplicate metadata column name: id")
  names(meta)[2:3] <- "donor"
  expect_error(markers(meta), "Duplicate metadata column name: donor")
})

test_that("supplied labels cannot split a recorded pseudobulk donor", {
  fit <- pseudobulk_donors()
  meta <- fit$analysis_metadata
  meta$group <- rep(c("pre", "post"), each = 4)
  meta$donor <- meta$sample_id
  markers <- function(pair = NULL) {
    ps_find_markers(fit, meta, group.by = "group", group.1 = "post", group.2 = "pre",
                    paired_by = pair, method = "welch_t", interval_features = character())
  }
  expect_error(markers(), "Repeated recorded donor")
  expect_error(
    ps_pathway_plot(fit, meta, group.by = "group", group.1 = "post", group.2 = "pre"),
    "repeated_donor"
  )
  meta$donor <- rep(letters[1:4], 2)
  expect_equal(markers("donor")$table$n_comparison, 4L)
  meta$donor[5:8] <- rev(meta$donor[5:8])
  expect_error(markers("donor"), "recorded donor must map to one paired_by")
})

test_that("Welch failures keep their diagnostic", {
  fit <- pseudobulk_donors()
  fit$analysis_expression[1, ] <- rep(1:2, each = 4)
  tab <- ps_find_markers(fit, fit$metadata, group.by = "group", group.1 = "post",
                         group.2 = "pre", paired_by = "donor", method = "welch_t")$table
  error <- tryCatch(stats::t.test(rep(1, 4), rep(2, 4), paired = TRUE), error = identity)
  expect_identical(tab$status, "not_evaluable")
  expect_identical(tab$error_message, conditionMessage(error))
})

test_that("numeric NaN is missing but literal NaN is a group", {
  fit <- pseudobulk_donors()
  fit$metadata$donor <- fit$membership
  ids <- rownames(fit$analysis_metadata)
  meta <- data.frame(arm = c(rep(1:2, each = 3L), NaN, NaN), row.names = ids)
  trait <- function(data, type = "categorical") {
    ps_phenotype_plot(fit, data, group.by = "arm", phenotype_type = type, output = "table")
  }
  labels <- transform(meta, arm = as.character(arm))
  missing <- transform(meta, arm = replace(arm, 7:8, NA_real_))
  observed <- trait(meta[8:1, , drop = FALSE])
  expect_identical(observed, trait(missing))
  expect_identical(trait(meta, "continuous"), trait(missing, "continuous"))
  expect_setequal(observed$phenotype_level, c("1", "2"))
  expect_equal(observed$n_level, c(3, 3))
  expect_equal(observed$n_other, c(3, 3))
  x <- fit$analysis_activity[1:6, "A"]
  expect_equal(observed$p_value, rep(stats::cor.test(x, meta$arm[1:6])$p.value, 2))
  expect_setequal(trait(labels)$phenotype_level, c("1", "2", "NaN"))

  weights <- function(data) .ps_cg_contrast_weights(data, ids, "arm", "2", "1")
  expect_identical(weights(meta), weights(missing))
  counts <- function(data) unname(unlist(weights(data)$provenance[c("n_other", "n_na")]))
  expect_equal(counts(meta), c(0, 2))
  expect_equal(counts(labels), c(2, 0))
  expect_equal(unname(weights(meta)$weights), c(rep(c(-1, 1) / 3, each = 3), 0, 0))
  contrast <- function(data) {
    ps_find_markers(fit, data, group.by = "arm", group.1 = "NaN", group.2 = "1",
                    method = "none", interval_features = character())
  }
  expect_error(contrast(meta), "contrast groups are missing")
  expect_identical(colnames(contrast(labels)$expression), ids[c(1:3, 7:8)])
})

test_that("partial saved identity records cannot bypass marker checks", {
  fit <- pseudobulk_donors()
  fit$fit_type <- "bulk"
  ids <- rownames(fit$analysis_metadata)
  groups <- data.frame(arm = rep(c("pre", "post"), each = 4), row.names = ids)
  markers <- function(method = "welch_t") {
    ps_find_markers(fit, groups[8:1, , drop = FALSE], group.by = "arm", group.1 = "post",
                    group.2 = "pre", method = method, interval_features = character())
  }
  x <- fit$analysis_expression["gene", ]
  expected <- stats::t.test(x[5:8], x[1:4])$p.value
  expect_equal(markers()$table$p_value, expected)
  fit$analysis_metadata$patient_id[5] <- ids[1]
  expect_error(markers(), "Repeated recorded patient_id")
  fit$analysis_metadata <- fit$analysis_metadata[-8, ]
  expect_error(markers(), "unverified_analysis_identity")
  expect_identical(colnames(markers("none")$expression), ids)
  groups$arm[8] <- "other"
  expect_error(markers(), "Repeated recorded patient_id")
  groups$arm[8] <- "post"
  fit$analysis_metadata <- data.frame(sample_id = ids, row.names = ids)
  expect_equal(markers()$table$p_value, expected)
  fit$analysis_metadata <- NULL
  expect_equal(markers()$table$p_value, expected)
})

test_that("saved pseudobulk donor records must cover tested cells or units", {
  fit <- pseudobulk_donors()
  ids <- rownames(fit$analysis_metadata)
  meta <- data.frame(arm = rep(c("pre", "post"), each = 4), row.names = ids)
  markers <- function() {
    ps_find_markers(fit, meta, group.by = "arm", group.1 = "post", group.2 = "pre",
                    method = "welch_t", interval_features = character())
  }
  pathway <- function() {
    ps_pathway_plot(fit, meta, group.by = "arm", group.1 = "post", group.2 = "pre",
                    test = "welch_t")
  }
  fit$metadata <- fit$metadata[-16, ]
  expect_error(markers(), "unverified_analysis_identity")
  expect_error(pathway(), "unverified_analysis_identity")
  rownames(fit$metadata) <- paste0("other", 1:15)
  expect_error(markers(), "unverified_analysis_identity")
  fit$metadata <- data.frame(donor = ids, row.names = ids)
  expect_equal(markers()$table$p_value, attr(pathway(), "ps_data")$p_value)
  fit$analysis_metadata$sample_id[5] <- NA
  expect_error(markers(), "saved fit has no sample_id for unit s5.*restore the missing ID")
  expect_error(pathway(), "saved fit has no sample_id for unit s5.*restore the missing ID")
  fit$analysis_metadata$sample_id[5] <- ids[5]
  fit$metadata$donor[5] <- ids[1]
  expect_error(markers(), "Repeated recorded donor")
  expect_error(pathway(), "repeated_donor")
})

test_that("paired tests check all identities on the same matched units", {
  fit <- pseudobulk_donors()
  meta <- fit$analysis_metadata
  meta$arm <- rep(c("pre", "post"), each = 4)
  meta$block <- rep(1:4, 2)
  meta$donor <- meta$block
  meta$block[8] <- 5L
  meta$donor[c(4, 8)] <- 1L
  fit$metadata$donor[c(7:8, 15:16)] <- 1L
  markers <- function() {
    ps_find_markers(fit, meta[8:1, ], group.by = "arm", group.1 = "post", group.2 = "pre",
                    paired_by = "block", method = "welch_t", interval_features = character())
  }
  pathway <- function(type = "lollipop") {
    ps_pathway_plot(fit, meta, group.by = "arm", group.1 = "post", group.2 = "pre",
                    paired_by = "block", test = "welch_t", type = type)
  }
  x <- fit$analysis_activity[, "A"]
  paired <- markers()
  expected <- stats::t.test(x[5:7], x[1:3], paired = TRUE)$p.value
  expect_identical(colnames(paired$expression), names(x)[-c(4, 8)])
  expect_identical(paired$incomplete_pairs$unit_id, names(x)[c(4, 8)])
  expect_equal(paired$table$p_value, expected)
  delta <- pathway("delta")
  expect_setequal(attr(delta, "ps_plot_data")$pair, as.character(1:3))
  for (plot in list(pathway(), delta)) {
    tab <- attr(plot, "ps_data")
    expect_equal(unique(tab$p_value), expected)
    expect_equal(unique(tab$n_reference), 3L)
    expect_equal(unique(tab$n_comparison), 3L)
    expect_identical(attr(plot, "ps_incomplete_pairs"), paired$incomplete_pairs)
  }
  for (field in c("sample_id", "patient_id", "donor")) {
    original <- meta[[field]]
    meta[[field]][1] <- NA
    if (field == "sample_id") {
      expect_error(markers(), "sample_id is missing for unit s1.*method='none'")
      expect_error(pathway(), "sample_id is missing for unit s1.*test='none'")
    } else {
      expect_error(markers(), paste("Missing supplied", field))
      expect_error(pathway(), paste0("missing_", field))
    }
    meta[[field]] <- original
  }
  meta$block[5:6] <- 2:1
  expect_error(markers(), "supplied donor must map")
  expect_error(pathway(), "donor_maps_to_multiple_pairs")
})

test_that("aggregation rejects ambiguous unit spellings but keeps literal sample IDs", {
  fit <- share_measure_fixture()
  fit$fit$dictionary_matrix <- diag(2)
  meta <- fit$metadata
  meta$sample_id <- c("NA", "NA", "D1", "D1")
  aggregate <- function() ps_aggregate_units(fit, meta, "sample_id")
  expect_setequal(rownames(aggregate()$activity), c("NA", "D1"))
  for (id in c(" D1", "D1\u00a0", "\u3000D1")) {
    meta$sample_id[4] <- id
    expect_error(aggregate(), "leading or trailing whitespace")
  }
  meta$sample_id[3:4] <- " D1"
  expect_setequal(rownames(aggregate()$activity), c("NA", " D1"))
  meta$sample_id[4] <- NA_character_
  expect_error(aggregate(), "missing or empty")
  meta$sample_id <- addNA(factor(meta$sample_id))
  expect_error(aggregate(), "missing or empty")
})
