test_that("all Share views align groups before using internal column names", {
  x <- rbind(s1 = c(Sample = 1, Group = 9), s2 = c(3, 7), s3 = c(8, 2))
  meta <- data.frame(Sample = c("s3", "s2", "s1"), Pathway = c("B", "A", "A"),
                     note = 1:3, row.names = rownames(x))
  draw <- function(m, display, group = "Pathway") {
    ps_share_stack_plot(list(raw_activity_matrix = x), meta = m, group.by = group,
                        display = display, group.1 = "B", group.2 = "A")
  }
  by_row <- data.frame(row.names = meta$Sample)
  by_row$Proportion <- matrix(meta$Pathway, ncol = 1L)
  for (display in c("stack", "ledger", "dumbbell")) {
    view <- draw(meta, display)
    tab <- view$allpath$data
    expect_identical(draw(by_row, display, "Proportion")$allpath$data, tab)
    expect_equal(tab$Percentage[tab$Category == "Sample"], c(20, 80))
    raw <- view$allpath_bar_err$data
    expect_equal(raw$mean_prop[raw$Category == "Sample"], c(2, 8))
    expect_error(draw(cbind(meta, Pathway = rev(meta$Pathway)), display),
                 "Duplicate metadata column name: Pathway")
    expect_error(draw(cbind(meta, Sample = rev(meta$Sample)), display),
                 "Duplicate metadata column name: Sample")
  }
  by_row$Proportion <- matrix(rep(meta$Pathway, 2L), ncol = 2L)
  expect_error(draw(by_row, "stack", "Proportion"), "one label per sample")
  rownames(meta) <- meta$Sample
  delta <- ps_diff_plot(list(raw_activity_matrix = x), meta, group.by = "Pathway",
                        reference.group = "A")
  expect_setequal(delta$raw$Pathway, colnames(x))
  expect_equal(delta$raw$Delta[delta$raw$Pathway == "Sample"], c(-1, 1, 6))
})

test_that("real pathway names are distinct from pooled Share and allocation rows", {
  x <- rbind(s1 = c("Other Known" = 6, "Other Known (pooled)" = 3, Sample = 1),
             s2 = c(5, 2, 3))
  meta <- data.frame(arm = c("A", "B"), row.names = rownames(x))
  for (display in c("stack", "ledger", "dumbbell")) {
    view <- ps_share_stack_plot(list(raw_activity_matrix = x), n_top = 1L,
                                display = display, meta = meta, group.by = "arm",
                                group.1 = "B", group.2 = "A")
    expect_equal(view$known_only$data$Percentage, c(60, 50))
    tab <- view$allpath$data
    expect_identical(as.character(tab$Category),
                     rep(c("Other Known", "Other Known (pooled).1"), 2))
    expect_equal(tab$Percentage, c(60, 40, 50, 50))
  }
  stack <- ps_share_stack_plot(list(raw_activity_matrix = x), n_top = 1L)$allpath
  layers <- ggplot2::ggplot_build(stack)$data
  expect_length(unique(layers[[1L]]$fill), 2L)
  expect_setequal(layers[[2L]]$label, c("Pathway", "Other"))

  colnames(x) <- c("Other", "Unknown", "B")
  closed <- suppressMessages(ps_share_stack_plot(
    list(proportion_matrix = x), denominator = "closed", n_top = 2L
  ))
  expect_setequal(as.character(closed$known_only$data$Category), c("Other", "Unknown"))
  expect_equal(sum(closed$known_only$data$Percentage), 80)
  expect_equal(nrow(closed$unknown$data), 0L)
})

test_that("overview keeps a named Known pathway separate from the remainder", {
  fit <- share_measure_fixture()
  ids <- c("Other_known_pathways", "B", "Unknown_Test")
  fit$share <- rbind(c1 = c(6, 3, 1), c2 = c(15, 1, 4))
  colnames(fit$share) <- ids
  fit$component_roles <- setNames(c("known", "known", "unknown"), ids)
  meta <- data.frame(group = c("b", "a"), row.names = c("c2", "c1"))
  view <- ps_overview_plot(fit, meta, "group", output = "both", top_n = 1L)
  expect_identical(view$table$feature, rep(c(ids[1L], "Other_known_pathways (pooled)",
                                            "Unknown_total"), 2L))
  expect_equal(view$table$mean, c(60, 30, 10, 75, 5, 20))
  bars <- ggplot2::ggplot_build(view$plot)$data[[1L]]
  expect_length(unique(bars$fill), 3L)
})

test_that("Quick bulk writes a unique ID header without renaming any pathway", {
  args <- quick_bulk_test_inputs("cpm_tpm")$args
  names(args$gene_sets) <- c("sample_id", "sample_id.1", "Sample")
  args$plots <- character()
  result <- suppressMessages(do.call(ps_quick_bulk, args))
  check_csv <- function(file, values) {
    tab <- utils::read.csv(file.path(result$output_dir, file), check.names = FALSE)
    expect_identical(names(tab), c("sample_id.2", colnames(values)))
    expect_identical(tab[[1L]], rownames(values))
    expect_equal(unname(as.matrix(tab[, -1L])), unname(values), tolerance = 1e-12)
  }
  check_csv("Activity.csv", result$psobj$analysis_activity)
  check_csv("known_share_percent.csv", ps_known_coefficient_share(result$psobj))
})
