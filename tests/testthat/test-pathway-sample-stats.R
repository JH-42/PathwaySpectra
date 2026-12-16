pathway_sample_fixture <- function() {
  x <- cbind(A = c(1, 4, 2, 5, 13, 12, 9, 7), B = c(5, 9, 4, 7, 6, 8, 3, 5),
             C = 3, Unknown_Test = c(8, 2, 1, 6, 10, 11, 18, 13))
  rownames(x) <- paste0("s", 1:8)
  meta <- data.frame(sample_id = rownames(x), patient_id = rownames(x),
                     group = rep(c("ref", "cmp"), each = 4L),
                     pair = c(1:4, 4, 3, 1, 2), row.names = rownames(x))
  fit <- share_measure_fixture()
  fit$analysis_activity <- x
  fit$analysis_metadata <- meta
  fit$component_roles["C"] <- "known"
  list(psobj = fit, metadata = meta, type = "delta", group.by = "group",
       group.1 = "cmp", group.2 = "ref")
}

test_that("a single pathway uses the full evaluable Known family for BH", {
  args <- pathway_sample_fixture()
  x <- args$psobj$analysis_activity
  raw <- apply(x[, c("A", "B")], 2, function(z) {
    stats::wilcox.test(z[5:8], z[1:4], exact = !anyDuplicated(z))$p.value
  })
  p <- do.call(ps_pathway_plot, c(args, list(pathways = "A", test = "wilcoxon", use_fdr = TRUE)))
  tab <- attr(p, "ps_data")
  expect_equal(unique(tab$p_value), unname(raw["A"]))
  expect_equal(unique(tab$q_value), unname(stats::p.adjust(raw, "BH")["A"]))
  expect_identical(unique(tab$testing_family), "known")
  expect_identical(unique(tab$n_family), 2L)
  expect_identical(unique(tab$test_detail), "exact")
  args$type <- "lollipop"
  one <- do.call(ps_pathway_plot, c(args, list(pathways = "A", use_fdr = TRUE)))
  expect_equal(attr(one, "ps_data")$q_value, unname(stats::p.adjust(raw, "BH")["A"]))
  args$type <- "delta"
  expect_match(p$labels$subtitle, "Wilcoxon rank-sum test, BH q =")
  expect_identical(attr(p, "ps_contrast"), "cmp - ref")
  constant <- do.call(ps_pathway_plot, c(args, list(pathways = "C", test = "welch_t")))
  expect_match(constant$labels$subtitle, "Not estimable")
  expect_identical(unique(attr(constant, "ps_data")$test_status), "not_evaluable")
})

test_that("top_n limits delta panels without truncating the pathway table", {
  args <- pathway_sample_fixture()
  args$test <- "wilcoxon"
  args$use_fdr <- TRUE
  one <- do.call(ps_pathway_plot, c(args, list(top_n = 1L)))
  all_known <- do.call(ps_pathway_plot, args)
  tab <- attr(one, "ps_data")

  expect_identical(levels(attr(one, "ps_plot_data")$pathway), "A")
  expect_identical(tab, attr(all_known, "ps_data"))
  expect_setequal(tab$pathway, c("A", "B", "C"))
  expect_identical(unique(tab$n_family), 2L)
})

test_that("Wilcoxon tests account for sample size, ties and paired differences", {
  args <- pathway_sample_fixture()
  ids <- c(1, 2, 5, 6)
  x <- args$psobj$analysis_activity
  small <- .ps_pcon_gene_contrast_table(
    x[ids, "A", drop = FALSE], args$metadata[ids, ], "group", "ref", "cmp"
  )
  expect_equal(small$table$p_value, 1 / 3)
  expect_false(.ps_fm_wilcoxon_exact(1:50, 51:52, FALSE))
  expect_false(.ps_fm_wilcoxon_exact(c(1, 3, 5), 1:3, TRUE))
  x[c(7, 8, 6, 5), "A"] <- x[1:4, "A"] + 1:4
  args$psobj$analysis_activity <- x
  args$type <- "lollipop"
  args$paired_by <- "pair"
  args$pathways <- c("A", "B")
  tab <- attr(do.call(ps_pathway_plot, args), "ps_data")
  expect_equal(tab$p_value[1], 0.125)
  expect_identical(tab$test_detail, c("exact", "normal approximation"))
})

test_that("constant pathways do not affect limma moderation", {
  skip_if_not_installed("limma")
  args <- pathway_sample_fixture()
  args$type <- "lollipop"
  args$test <- "limma"
  tab <- attr(do.call(ps_pathway_plot, args), "ps_data")
  x <- args$psobj$analysis_activity[, c("A", "B")]
  design <- stats::model.matrix(~ group, args$metadata)
  fit <- limma::eBayes(limma::lmFit(t(x), design))
  expect_equal(tab$p_value, c(unname(fit$p.value[, 2]), NA_real_))
  args$psobj$analysis_activity[,] <- 3
  constant <- attr(do.call(ps_pathway_plot, args), "ps_data")
  expect_true(all(is.na(constant$p_value)))
  expect_identical(unique(constant$n_family), 0L)
})

test_that("violin tests use the matching pairs and the selected measure", {
  args <- pathway_sample_fixture()
  x <- args$psobj$analysis_activity
  share <- 100 * x[, "A"] / rowSums(x[, c("A", "B", "C")])
  expected <- stats::t.test(share[c(7, 8, 6, 5)], share[1:4], paired = TRUE)
  p <- do.call(ps_pathway_plot, c(args, list(
    pathways = "A", paired_by = "pair", plot_type = "violin",
    measure = "known_share", test = "welch_t"
  )))
  tab <- attr(p, "ps_data")
  expect_identical(unique(tab$test), "paired_t")
  expect_equal(unique(tab$p_value), expected$p.value)
  expect_match(p$labels$subtitle, "paired t test, p =")
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[3L]]), 4L)
})

test_that("delta plots keep descriptive defaults and reject invalid inference", {
  args <- pathway_sample_fixture()
  args$metadata$group[1L] <- "other"
  args$group.1 <- "all_others"
  draw <- function(...) do.call(ps_pathway_plot, c(args, list(...)))
  expect_identical(attr(draw(), "ps_data"), attr(draw(test = "none"), "ps_data"))
  expect_error(draw(test = "wilcoxon"), "one comparison group")
  expect_error(draw(diff_stat = "mean"), "Unused parameter")
  args$group.1 <- "cmp"
  args$metadata$patient_id[2:3] <- "repeat"
  expect_error(draw(test = "wilcoxon"), "repeated_patient_id")
})
