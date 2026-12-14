test_that("composition rejects a requested metadata column that does not exist", {
  proportions <- rbind(s1 = c(A = 0.3, B = 0.7), s2 = c(A = 0.6, B = 0.4))
  metadata <- data.frame(group = c("control", "treated"), row.names = rownames(proportions))

  expect_error(
    ps_share_stack_plot(list(proportion_matrix = proportions), meta = metadata,
                        group.by = "missing", denominator = "closed"),
    "group.by column not found in metadata: missing", fixed = TRUE
  )
})

test_that("the bar and ledger labels agree with percent allocation input", {
  proportions <- rbind(s1 = c(A = 0.3, B = 0.7), s2 = c(A = 0.6, B = 0.4))
  metadata <- data.frame(group = rep("treated", nrow(proportions)), row.names = rownames(proportions))
  result <- list(proportion_matrix = proportions)
  bars <- suppressMessages(ps_share_stack_plot(result, meta = metadata, group.by = "group",
                                                denominator = "closed", display = "stack"))
  ledger <- suppressMessages(ps_share_stack_plot(result, meta = metadata, group.by = "group",
                                                  denominator = "closed", display = "ledger"))

  expect_identical(bars$allpath_bar_err$labels$y, "Mean allocation share (%)")
  expect_identical(ledger$allpath_bar_err$labels$x, bars$allpath_bar_err$labels$y)
})

test_that("all six composition plots retain their titles and activity axes", {
  proportions <- rbind(s1 = c(A = 0.3, B = 0.7), s2 = c(A = 0.6, B = 0.4))
  meta <- data.frame(group = c("control", "treated"), row.names = rownames(proportions))
  bars <- suppressMessages(ps_share_stack_plot(
    list(proportion_matrix = proportions), meta = meta, group.by = "group",
    denominator = "closed", n_top = 2L
  ))
  title <- vapply(bars, function(plot) plot$labels$title, character(1))
  expect_identical(unname(title), c("Program composition", "Top 2 Known pathways",
    "Composition within selected Known pathways", "Unknown modules",
    "Mean Activity by group", "Group composition by program"))
  expect_null(bars$allpath_bar_err$labels$x)
  expect_null(bars$allpath_stacked100$labels$x)
})

test_that("dumbbells run from the reference group to the comparison group", {
  proportions <- rbind(t1 = c(A = 0.5, B = 0.5), c1 = c(A = 0.125, B = 0.875),
                       t2 = c(A = 0.75, B = 0.25), c2 = c(A = 0.375, B = 0.625))
  metadata <- data.frame(Sample = c("t2", "t1", "c2", "c1"),
                         group = factor(c("treated", "treated", "control", "control"),
                                        levels = c("treated", "control")))
  plots <- suppressMessages(ps_share_stack_plot(
    list(proportion_matrix = proportions), meta = metadata, group.by = "group",
    group.1 = "treated", group.2 = "control", denominator = "closed",
    display = "dumbbell", n_top = 2L
  ))
  plot <- plots$known_only
  built <- ggplot2::ggplot_build(plot)
  segments <- built$data[[1L]]
  points <- built$data[[2L]]
  reference <- points[points$shape == 16, , drop = FALSE]
  comparison <- points[points$shape == 17, , drop = FALSE]
  pathways <- c("A", "B")
  positions <- match(pathways, built$layout$panel_scales_y[[1L]]$get_limits())
  rows <- match(positions, as.numeric(segments$y))

  expect_identical(attr(plot, "ps_contrast"), "treated - control")
  expect_identical(levels(plot$layers[[2L]]$data$.ps_group), c("control", "treated"))
  expect_identical(segments$x[rows], c(25, 75))
  expect_identical(segments$xend[rows], c(62.5, 37.5))
  expect_identical(segments$xend[rows] - segments$x[rows], c(37.5, -37.5))
  expect_identical(reference$x[match(positions, as.numeric(reference$y))], c(25, 75))
  expect_identical(comparison$x[match(positions, as.numeric(comparison$y))], c(62.5, 37.5))
})


test_that("composition identifies samples missing from metadata", {
  proportion <- rbind(a = c(A = 0.25, B = 0.75), b = c(A = 0.75, B = 0.25))
  meta <- data.frame(group = "treated", row.names = "a")

  expect_error(
    ps_share_stack_plot(list(proportion_matrix = proportion), meta = meta,
                        group.by = "group", denominator = "closed"),
    "metadata must contain every plotted sample. Missing: b.", fixed = TRUE
  )
})
