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

