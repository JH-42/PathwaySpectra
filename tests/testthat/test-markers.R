ranked_markers <- function(method) {
  x <- rbind(tiny = c(1, 1.00001, 1.01, 1.01001),
             clear = c(1, 2, 4, 5), variable = c(1, 3, 2, 20))
  colnames(x) <- paste0("s", 1:4)
  meta <- data.frame(group = c("ref", "ref", "cmp", "cmp"), row.names = colnames(x))
  fit <- structure(
    list(analysis_expression = x, analysis_metadata = meta, fit_type = "bulk",
         training_scale = "log2(CPM + 1)", fit = list(known_gene_sets = list(A = rownames(x)))),
    class = c("psobj", "list")
  )
  ps_find_markers(fit, meta, group.by = "group", group.1 = "cmp", group.2 = "ref",
                  method = method, pathway = "A", adjustment_scope = "selected",
                  interval_features = character())
}

test_that("a bulk sample named NA is not a missing patient unless explicitly supplied", {
  ids <- c("NA", paste0("s", 2:8))
  rec <- data.frame(sample_id = ids, patient_id = ids, row.names = ids)
  meta <- data.frame(arm = rep(c("NA", "drug"), each = 4), row.names = ids)
  fit <- list(fit_type = "bulk", analysis_metadata = rec)
  check <- function(meta, pair = NULL) {
    .ps_iu_check_inference_units(fit, meta, "arm", "NA", "drug", paired_by = pair)
  }
  expect_true(check(meta)$eligible)
  meta$donor <- rep(letters[1:4], 2)
  expect_true(check(meta, "donor")$eligible)
  meta$donor[1] <- "NA"
  expect_identical(check(meta, "donor")$reason, "missing_pair_identity")
  meta$patient_id <- ids
  expect_identical(check(meta)$reason, "missing_patient_id")
})

test_that("unpaired gene and pathway tests require complete donor IDs", {
  fit <- fit_small_bulk()
  ids <- rownames(fit$analysis_activity)
  meta <- data.frame(group = rep(c("ref", "cmp"), each = 3L), row.names = ids)
  for (name in c("patient_id", "donor", "mouse_id")) {
    meta[[name]] <- c("NA", " ", NA_character_, ids[4:6])
    expect_error(
      ps_find_markers(fit, meta, group.by = "group", group.1 = "cmp", group.2 = "ref",
                      method = "wilcoxon", interval_features = character()),
      paste("Missing supplied", name)
    )
    expect_error(
      ps_pathway_plot(fit, meta, group.by = "group", group.1 = "cmp", group.2 = "ref"),
      paste0("missing_", name)
    )
    meta[[name]] <- NULL
  }
})

test_that("marker comparisons use the same complete pairs for text and missing IDs", {
  x <- matrix(c(1, 2, 5, 10, 3, 6, 7, 22), nrow = 1,
              dimnames = list("g", paste0("s", 1:8)))
  meta <- data.frame(arm = rep(c("ref", "cmp"), each = 4),
                     donor = rep(letters[1:4], 2), row.names = colnames(x))
  fit <- structure(list(analysis_expression = x, analysis_metadata = meta,
                        fit_type = "bulk", training_scale = "log2(CPM + 1)",
                        fit = list(known_gene_sets = list(A = "g"))), class = c("psobj", "list"))
  expected <- stats::t.test(c(3, 6, 7), c(1, 2, 5), paired = TRUE)$p.value
  for (missing_id in c("NA", "  ", "\u00a0", "\u3000NA\u3000", NA_character_)) {
    meta$donor[c(4, 8)] <- missing_id
    out <- ps_find_markers(fit, meta, group.by = "arm", group.1 = "cmp", group.2 = "ref",
                           paired_by = "donor", method = "welch_t", interval_features = character())
    expect_equal(out$table$p_value, expected)
    expect_equal(out$table$n_reference, 3)
    expect_equal(out$table$n_comparison, 3)
  }
})

test_that("numeric NaN cannot identify a donor or a pair", {
  fit <- pseudobulk_donors()
  meta <- fit$analysis_metadata
  meta$group <- rep(c("pre", "post"), each = 4)
  meta$donor <- rep(c(1:3, NaN), 2)
  markers <- function(pair = NULL) {
    ps_find_markers(fit, meta, group.by = "group", group.1 = "post", group.2 = "pre",
                    paired_by = pair, method = "welch_t", interval_features = character())
  }
  pathway <- function(pair = NULL) {
    ps_pathway_plot(fit, meta, group.by = "group", group.1 = "post", group.2 = "pre",
                    paired_by = pair, test = "welch_t")
  }

  paired <- markers("donor")
  x <- fit$analysis_expression["gene", ]
  expect_identical(colnames(paired$expression), names(x)[-c(4, 8)])
  expect_equal(paired$table$p_value, stats::t.test(x[5:7], x[1:3], paired = TRUE)$p.value)
  plot <- pathway("donor")
  tab <- attr(plot, "ps_data")
  expect_equal(tab$p_value, paired$table$p_value)
  expect_equal(c(tab$n_reference, tab$n_comparison), c(3L, 3L))
  expect_identical(attr(plot, "ps_incomplete_pairs"), paired$incomplete_pairs)
  expect_identical(paired$incomplete_pairs$unit_id, names(x)[c(4, 8)])
  expect_identical(paired$incomplete_pairs$status, rep("missing_pair_identity", 2))

  meta$donor <- c(1:7, NaN)
  expect_error(markers(), "Missing supplied donor")
  expect_error(pathway(), "missing_donor")
  tab <- ps_phenotype_plot(fit, meta, group.by = "group", phenotype_type = "categorical",
                           output = "table")
  expect_identical(unique(tab$inference_reason), "missing_donor")
  expect_equal(sum(is.finite(tab$p_value)), 0)
})

test_that("gene ranks use p then mean difference and preserve the testing family", {
  tested <- ps_gene_plot(ranked_markers("wilcoxon"), top_n = 2, label = "fdr")
  shown <- attr(tested, "ps_plot_data")
  expect_identical(as.character(shown$gene), c("clear", "tiny"))
  expect_gt(shown$display_effect[2], shown$display_effect[1])
  expect_identical(unique(shown$n_family), 3L)
  expect_match(shown$display_label, "BH q=")
  expect_match(tested$labels$caption, "increasing p")
  untested <- ps_gene_plot(ranked_markers("none"), type = "boxplot", top_n = 1)
  expect_identical(as.character(attr(untested, "ps_plot_data")$gene), "variable")
})

test_that("only a missing statmod error triggers the installation hint", {
  requireNamespace <- function(...) FALSE
  missing_package <- .ps_si_require_package
  environment(missing_package) <- environment()
  testthat::local_mocked_bindings(.ps_si_require_package = missing_package,
                                  .package = "PathwaySpectra")

  expect_identical(.ps_fm_statmod_hint(1), 1)
  original <- simpleError("Invalid design")
  expect_identical(tryCatch(.ps_fm_statmod_hint(stop(original)), error = identity), original)
  failure <- tryCatch(.ps_fm_statmod_hint(stop("statmod package required but is not installed")),
                      error = identity)
  expect_match(conditionMessage(failure), "install.packages('statmod')", fixed = TRUE)
})

test_that("exact zero marker differences have a neutral direction", {
  markers <- small_markers()
  expect_identical(markers$table$direction[markers$table$gene == "tied"],
                   "No difference")
})

test_that("declared repeated patients require explicit pairing for gene inference", {
  sample_ids <- paste0("s", 1:6)
  expression <- matrix(c(4, 3, 9, 8, 1, 15), nrow = 1L,
                       dimnames = list("gene", sample_ids))
  metadata <- data.frame(group = rep(c("ref", "cmp"), 3L),
                         patient_id = c("p2", "p1", "p3", "p2", "p1", "p3"),
                         row.names = sample_ids)
  object <- structure(
    list(analysis_expression = expression, fit_type = "bulk", fit = list(),
         training_scale = "log2(CPM + 1)",
         analysis_metadata = data.frame(sample_id = sample_ids,
                                        patient_id = sample_ids, row.names = sample_ids)),
    class = c("psobj", "list")
  )
  markers <- function(metadata, method = "wilcoxon", paired_by = NULL) {
    ps_find_markers(object, metadata, method = method, paired_by = paired_by,
                    interval_features = character(), group.by = "group",
                    group.1 = "cmp", group.2 = "ref")
  }

  problem <- tryCatch(markers(metadata), error = identity)
  expect_match(conditionMessage(problem), "Repeated supplied patient_id units require paired_by")
  expect_null(conditionCall(problem))
  paired <- markers(metadata[6:1, ], paired_by = "patient_id")
  expected <- stats::wilcox.test(c(8, 15, 3), c(4, 9, 1), paired = TRUE)
  expect_identical(paired$table$p_value, expected$p.value)
  expect_identical(paired$table$test_detail, expected$method)
  expect_identical(paired$provenance$test_config$paired, TRUE)

  padded <- metadata
  for (id in c(" p2", "p2\u00a0", "\u3000p2")) {
    padded$patient_id[4] <- id
    expect_error(markers(padded, paired_by = "patient_id"), "leading or trailing whitespace")
  }
  padded$patient_id[c(1, 4)] <- "\u3000p2\u00a0"
  expect_identical(markers(padded, paired_by = "patient_id")$table$p_value, expected$p.value)

  independent <- markers(metadata["group"])
  rank_sum <- stats::wilcox.test(c(3, 8, 15), c(4, 9, 1))
  expect_identical(independent$table$p_value, rank_sum$p.value)
  expect_identical(markers(metadata, method = "none")$table$test, "none")

  names(metadata)[2L] <- "mouse_id"
  problem <- tryCatch(markers(metadata), error = identity)
  expect_match(conditionMessage(problem), "Repeated supplied mouse_id units require paired_by")
  expect_identical(markers(metadata, paired_by = "mouse_id")$table$p_value,
                   expected$p.value)

  object$analysis_metadata$DonorID <- metadata$mouse_id
  problem <- tryCatch(markers(metadata["group"]), error = identity)
  expect_match(conditionMessage(problem), "Repeated recorded DonorID units require paired_by")
  expect_identical(markers(metadata, paired_by = "mouse_id")$table$p_value,
                   expected$p.value)

  metadata$subject_id <- c("x", "x", "y", "y", "z", "z")
  problem <- tryCatch(markers(metadata, paired_by = "mouse_id"), error = identity)
  expect_match(conditionMessage(problem), "Each supplied subject_id must map to one paired_by value")
})

test_that("pseudobulk gene tests keep recorded donors with group-only metadata", {
  fit <- pseudobulk_donors(technical_libraries = TRUE)
  meta <- fit$metadata
  x <- fit$analysis_expression["gene", ]
  markers <- function(data, method = "welch_t", pair = NULL) {
    ps_find_markers(fit, data, method = method, paired_by = pair,
                    group.by = "group", group.1 = "post", group.2 = "pre",
                    interval_features = character())$table
  }
  units <- data.frame(group = rep(c("pre", "post"), each = 4), row.names = names(x))
  expect_error(markers(meta["group"]), "Repeated recorded donor")
  expect_error(markers(units), "Repeated recorded donor")
  expect_identical(markers(units, "none")$test, "none")
  expect_equal(markers(meta, pair = "donor")$p_value,
               stats::t.test(x[5:8], x[1:4], paired = TRUE)$p.value)

  fit$metadata$donor <- fit$membership
  expect_equal(markers(fit$metadata)$p_value, stats::t.test(x[5:8], x[1:4])$p.value)
  expect_error(markers(meta), "Repeated supplied donor")
})
