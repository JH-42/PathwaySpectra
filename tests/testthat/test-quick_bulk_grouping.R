test_that("a misspelled split or pathway is caught before dictionary fitting", {
  testthat::local_mocked_bindings(
    .ps_fd_fit_dictionary = function(...) stop("Unexpected fit"),
    .package = "PathwaySpectra"
  )
  args <- quick_bulk_test_inputs("log2")$args
  args$pptx <- FALSE
  args$pathway <- "not_a_pathway"
  expect_error(suppressMessages(do.call(ps_quick_bulk, args)), "pathway")
  args[c("pathway", "group.by", "group.1", "group.2")] <- NULL
  args$gene <- "not_a_gene"
  expect_error(suppressMessages(do.call(ps_quick_bulk, args)), "Gene IDs absent")
  args$gene <- NULL
  args$phenotype <- "not_a_trait"
  expect_error(suppressMessages(do.call(ps_quick_bulk, args)), "phenotype must name")
})

test_that("a new fit draws all basic plots for either automatic grouping source", {
  for (source in c("gene", "phenotype")) {
    input <- quick_bulk_test_inputs("log2")
    args <- input$args
    args[c("group.by", "group.1", "group.2")] <- NULL
    args[[source]] <- if (source == "gene") rownames(input$input)[1L] else "Subject"
    args$pptx <- FALSE
    result <- suppressMessages(do.call(ps_quick_bulk, args))
    expect_setequal(names(result$plots), c("pathway_effects", "pathway_samples", "pathway_genes"))
    script <- readLines(file.path(result$output_dir, "run_record.R"))
    expect_false(any(grepl("group.by", script, fixed = TRUE)))
  }
})

test_that("automatic groups keep the full counts fit and reuse the same sample order", {
  skip_if_not_installed("edgeR")
  input <- quick_bulk_test_inputs("counts")
  args <- input$args
  args[c("group.by", "group.1", "group.2")] <- NULL
  args$plots <- character()
  args$phenotype <- "Subject"
  result <- suppressMessages(do.call(ps_quick_bulk, args))
  expect_identical(result$metadata$ps_group, rep(c("Low", NA, "High"), 2))
  expect_identical(rownames(result$metadata), colnames(input$input))
  grouped <- read.csv(file.path(result$output_dir, "grouping.csv"))
  expect_identical(grouped$group, result$metadata$ps_group)
  dge <- edgeR::DGEList(counts = input$input)
  keep <- edgeR::filterByExpr(dge, group = factor(rep("all", ncol(input$input))))
  dge <- edgeR::calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
  expected <- log2(edgeR::cpm(dge, log = FALSE) + 1)
  expect_equal(as.matrix(result$psobj$analysis_expression), expected, tolerance = 1e-12)

  gene <- rownames(expected)[1L]
  by_gene <- suppressMessages(ps_quick_bulk(
    fit_rds = result$fit_rds, gene = gene, plots = "share", pptx = FALSE,
    pathway = ps_pathways(result$psobj, "known")[1L],
    output_dir = file.path(dirname(result$output_dir), "by_gene"), language = "en"
  ))
  expect_identical(by_gene$psobj$analysis_activity, result$psobj$analysis_activity)
  expect_equal(by_gene$metadata$ps_value, unname(expected[gene, ]))
  expect_identical(sum(is.na(by_gene$metadata$ps_group)), 2L)
  expect_true(file.exists(file.path(by_gene$output_dir, "grouping.csv")))
  expect_false(file.exists(file.path(by_gene$output_dir, "ps_result.rds")))
})

test_that("multiple genes use the same score in the dialog, code and export", {
  fit <- fit_small_bulk()
  meta <- data.frame(row.names = rownames(fit$analysis_activity))
  tr <- .ps_qb_text("en")
  genes <- paste0("g", 1:10)
  label <- NULL
  testthat::local_mocked_bindings(
    .ps_qb_confirm_split = function(tr, description) label <<- description,
    .package = "PathwaySpectra"
  )
  for (method in c("mean_z", "mean_expression")) {
    args <- list(gene = genes, score_method = method)
    grouped <- .ps_qb_split_fit(fit, meta, args, tr, TRUE)
    direct <- ps_group_bulk(fit, meta, gene = paste(genes, collapse = ", "),
                            score_method = method)
    expect_identical(grouped, direct)
    expect_match(label, tr(method), fixed = TRUE)
    exported <- .ps_qb_split_table(grouped)
    expect_identical(exported$value, direct$ps_value)
    expect_identical(exported$group, direct$ps_group)
    expect_identical(unique(exported$score_method), method)
  }
})

test_that("changing groups in a preview keeps the full fitted cohort", {
  fit <- fit_small_bulk()
  ids <- rownames(fit$analysis_activity)
  meta <- data.frame(id = ids, arm = rep(c("A", "B"), 3), score = 1:6)
  rds <- tempfile(fileext = ".rds")
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(c(rds, csv)), add = TRUE)
  saveRDS(fit, rds)
  utils::write.csv(meta[1:4, ], csv, row.names = FALSE)
  expect_error(
    ps_quick_bulk(fit_rds = rds, metadata = csv, sample_column = "id", phenotype = "score"),
    "Missing fitted sample IDs in metadata: s5, s6"
  )

  quick <- ps_quick_bulk
  environment(quick) <- list2env(list(interactive = function() TRUE), parent = environment(quick))
  previews <- list()
  resume <- character()
  testthat::local_mocked_bindings(
    .ps_qb_prompt = function(...) FALSE,
    .ps_qb_select_value = function(tr, key, ...) {
      switch(key, plot_mode = "single", paired_title = "no", split_source = "split_phenotype",
             split_method = "tertiles", next_title = resume,
             preview_title = if (length(previews) == 1L) "new_groups" else "exit")
    },
    .ps_qb_select = function(tr, key, choices, ...) {
      switch(key, reference_title = "A", comparison_title = "B", split_column = "score",
             top_title = "8", choices[1L])
    },
    .ps_qb_confirm_split = function(...) NULL,
    .ps_qb_single_plot = function(psobj, meta, ...) {
      previews[[length(previews) + 1L]] <<- meta
      list(p = ggplot2::ggplot())
    },
    .package = "PathwaySpectra"
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  preview <- function() quick(fit_rds = rds, metadata = csv, sample_column = "id",
                              group.by = "arm", language = "en")
  expect_message(result <- preview(), "Missing fitted sample IDs in metadata: s5, s6")
  expect_identical(rownames(result$psobj$analysis_activity), ids)
  expect_length(previews, 1L)
  expect_identical(rownames(previews[[1L]]), ids[1:4])
  resume <- "same_groups"
  previews <- list()
  suppressMessages(preview())
  expect_identical(previews[[2L]], previews[[1L]])

  previews <- list()
  utils::write.csv(meta, csv, row.names = FALSE)
  suppressMessages(preview())
  direct <- ps_group_bulk(fit, meta, phenotype = "score", sample_column = "id")
  expect_identical(rownames(previews[[2L]]), ids[!is.na(direct$ps_group)])
  expect_identical(attr(previews[[2L]], "ps_grouping"), attr(direct, "ps_grouping"))
})
