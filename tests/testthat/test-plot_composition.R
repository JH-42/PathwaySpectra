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


test_that("Known Share displays rank the same pathways using equal group weights", {
  activity <- rbind(s1 = c(A = 40, B = 55, C = 5), s2 = c(40, 10, 50), s3 = c(40, 10, 50))
  meta <- data.frame(group = c("control", "treated", "treated"), row.names = rownames(activity))
  plot_share <- function(display, ...) {
    ps_share_stack_plot(
      list(raw_activity_matrix = activity), meta = meta, group.by = "group",
      group.1 = "treated", group.2 = "control", display = display, n_top = 2L, ...
    )
  }

  stack <- plot_share("stack")
  ledger <- plot_share("ledger", group_colors = c(control = "navy", treated = "firebrick"))
  bell <- plot_share("dumbbell")
  bars <- ggplot2::ggplot_build(ledger$known_only)$data[[1L]]
  data <- ledger$known_only$data

  expect_identical(head(levels(stack$allpath$data$Category), 2), c("A", "B"))
  expect_identical(ledger$allpath$data, stack$allpath$data)
  expect_identical(as.character(stack$allpath$data$Category), rep(c("A", "B", "Other Known"), 2))
  expect_identical(rev(levels(bell$known_only$layers[[2L]]$data$.ps_item)), c("A", "B"))
  expect_identical(as.character(data$Category[order(-bars$y)]), c("A", "A", "B", "B"))
  expect_equal(bars$x[order(-bars$y)], c(40, 40, 55, 10))
  expect_identical(bars$fill[order(-bars$y)], rep(c("navy", "firebrick"), 2))
  expect_equal(length(unique(bars$y)), 4L)
})

test_that("large Known dictionaries default to grouped bars and retain the stack option", {
  plot_share <- function(n, ...) {
    ids <- c(paste0("P", seq_len(n)), "Unknown_Core_001", "Background")
    activity <- matrix(seq_along(ids), 1L, dimnames = list("S1", ids))
    ps_share_stack_plot(list(raw_activity_matrix = activity), ...)
  }

  small <- plot_share(50L)
  large <- plot_share(51L)
  stack <- plot_share(51L, display = "stack")
  expect_equal(nrow(ggplot2::ggplot_build(small$allpath)$data[[1L]]), 9L)
  expect_equal(nrow(ggplot2::ggplot_build(large$allpath)$data[[1L]]), 8L)
  expect_equal(nrow(ggplot2::ggplot_build(stack$allpath)$data[[1L]]), 9L)
  expect_identical(large$allpath$data, stack$allpath$data)
  expect_equal(sum(large$allpath$data$Percentage), 100)
  expect_equal(sum(large$known_only$data$Percentage), 100 * sum(44:51) / sum(1:51))
})

test_that("automatic grouped bars leave Activity and other composition views intact", {
  ids <- c(paste0("P", 1:51), "Unknown_Core_001", "Background")
  activity <- matrix(seq_len(6 * length(ids)), nrow = 6,
                     dimnames = list(paste0("S", 1:6), ids))
  meta <- data.frame(group = rep(letters[1:3], each = 2), row.names = rownames(activity))
  plot_share <- function(...) {
    ps_share_stack_plot(
      list(raw_activity_matrix = activity), meta = meta, group.by = "group", ...
    )
  }

  auto <- plot_share()
  stack <- plot_share(display = "stack")
  ledger <- plot_share(display = "ledger")
  layers <- \(plot) ggplot2::ggplot_build(plot)$data

  expect_identical(unique(layers(auto$known_only)[[1L]]$fill),
                   c("#78ABC5", "#B85C7A", "#7566A6"))
  expect_equal(layers(auto$known_only), layers(ledger$known_only))
  expect_s3_class(ledger$allpath_bar_err$facet, "FacetWrap")
  for (view in c("allpath_bar_err", "unknown", "allpath_stacked100")) {
    expect_identical(auto[[view]]$labels$title, stack[[view]]$labels$title)
    expect_equal(layers(auto[[view]]), layers(stack[[view]]))
  }
})

test_that("grouped Share keeps group identities, missing slots and custom colors", {
  activity <- rbind(s1 = c(A = 3, B = 1), s2 = c(0, 0), s3 = c(1, 4))
  meta <- data.frame(group = c("a", "b", "c"), row.names = rownames(activity))
  bars <- ps_share_stack_plot(
    list(raw_activity_matrix = activity), meta = meta, group.by = "group", display = "ledger",
    group_colors = c(a = "navy", c = "navy"), pathway_colors = c(A = "orange")
  )$known_only
  plot <- ggplot2::ggplot_build(bars)
  labels <- plot$plot$scales$get_scales("fill")$get_labels()
  expect_identical(unname(labels), c("a", "b", "c"))
  expect_identical(plot$data[[1L]]$fill, rep(c("navy", "orange"), 2))
  expect_equal(sum(is.na(bars$data$Percentage)), 2L)
  expect_match(bars$labels$caption, "b 0/1")
  expect_no_warning(ggplot2::ggplotGrob(bars))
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

test_that("composition uses the current closed allocation in percentage units", {
  fit <- list(
    raw_activity_matrix = rbind(
      a = c(A = 8, B = 2, Unknown_Core_001 = 4, Background_noncore = 2),
      b = c(A = 2, B = 8, Unknown_Core_001 = 9, Background_noncore = 1)
    ),
    closed_allocation_proportion_matrix = rbind(
      b = c(Unallocated_Residual = 30, Unknown_Core_001 = 40, B = 6, A = 4, Background_noncore = 20),
      a = c(Unallocated_Residual = 59.75, Unknown_Core_001 = 0.25, B = 2, A = 8, Background_noncore = 30)
    ),
    known_gene_sets = list(A = "a", B = "b"),
    unknown_core = list(Unknown_Core_001 = "u")
  )
  meta <- data.frame(Sample = c("b", "a"), group = c("treated", "control"))
  known <- ps_share_stack_plot(fit, meta = meta, group.by = "group")
  closed <- ps_share_stack_plot(fit, meta = meta, group.by = "group", denominator = "closed")
  allocation <- closed$allpath$data
  percent_by <- function(data, key) setNames(data$Percentage, as.character(data[[key]]))

  expect_equal(percent_by(known$unknown$data, "Group")[c("control", "treated")],
               c(control = 0.25, treated = 40))
  expect_equal(percent_by(closed$unknown$data, "Group")[c("control", "treated")],
               c(control = 0.25, treated = 40))
  expect_identical(closed$unknown$labels$y, "Unknown module proportion (%)")
  expect_equal(percent_by(allocation[allocation$Group == "control", ], "Category")[c("A", "B", "Other", "Unknown")],
               c(A = 8, B = 2, Other = 89.75, Unknown = 0.25))
  expect_setequal(as.character(closed$known_only$data$Category), c("A", "B"))
  expect_equal(unname(attr(known, "ps_structure_coordinate")$sample_share_percent["a", ]), c(80, 20))
  expect_error(ps_share_stack_plot(list(raw_activity_matrix = fit$raw_activity_matrix,
    closed_allocation_proportion_matrix = t(fit$closed_allocation_proportion_matrix)),
    denominator = "closed"), "sample IDs must match")
})

test_that("Known Share reports excluded samples and retains group status", {
  fit <- list(raw_activity_matrix = rbind(
    a = c(A = 3, B = 1), b = c(A = 0, B = 0), c = c(A = NA, B = 1),
    d = c(A = 1e-18, B = 1e-18)
  ))
  meta <- data.frame(Sample = c("d", "b", "c", "a"), group = c("mixed", "mixed", "missing", "mixed"))
  plots <- ps_share_stack_plot(fit, meta = meta, group.by = "group")
  structure <- attr(plots, "ps_structure_coordinate")
  means <- plots$allpath$data

  expect_equal(means$Percentage[means$Group == "mixed"], c(62.5, 37.5))
  expect_equal(means$Percentage[means$Group == "missing"], rep(NA_real_, 2))
  expect_identical(structure$unit_status$status,
                   c("ESTIMABLE", "NOT_ESTIMABLE", "NOT_ESTIMABLE", "TINY_POSITIVE"))
  expect_identical(structure$unit_status$reason[2:3], c("ZERO_KNOWN_TOTAL", "NONFINITE_KNOWN_VALUE"))
  expect_equal(structure$group_support$included, c(2L, 0L))
  expect_match(plots$known_only_100$labels$caption, "mixed 2/3; missing 0/1", fixed = TRUE)
  expect_identical(plots$allpath$scales$get_scales("x")$limits, c("mixed", "missing"))
  expect_null(plots$allpath_bar_err$labels$caption)
})

test_that("closed allocation distinguishes zero input from valid zero Unknown", {
  activity <- rbind(a = c(A = 1, Unknown_Core_001 = 1), b = c(0, 0), c = c(0, 0), d = c(0, 0))
  proportions <- cbind(50 * activity, Unallocated_Residual = c(0, 0, 100, 0))
  fit <- structure(list(raw_activity_matrix = activity,
    closed_allocation_proportion_matrix = proportions[c(4, 2, 3, 1), ],
    component_roles = data.frame(component = colnames(proportions),
                                 role = c("known", "unknown", "unallocated"))),
    class = c("ps_bulk_projection", "list"))
  meta <- data.frame(group = c("mixed", "mixed", "residual", "unavailable"), row.names = rownames(activity))
  known <- ps_share_stack_plot(fit, meta = meta, group.by = "group")
  closed <- ps_share_stack_plot(fit, meta = meta, group.by = "group", denominator = "closed")
  unknown <- setNames(closed$unknown$data$Percentage, as.character(closed$unknown$data$Group))
  composition <- closed$allpath$data

  expect_equal(unknown[c("mixed", "residual", "unavailable")], c(mixed = 50, residual = 0, unavailable = NA))
  expect_equal(known$unknown$data$Percentage, unname(unknown[as.character(known$unknown$data$Group)]))
  expect_equal(composition$Percentage[composition$Group == "mixed" & composition$Category == "Unknown"], 50)
  expect_equal(composition$Percentage[composition$Group == "residual" & composition$Category == "Other"], 100)
  expect_equal(composition$Percentage[composition$Group == "unavailable"], rep(NA_real_, 3))
  expect_match(known$unknown$labels$caption, "mixed 1/2; unavailable 0/1", fixed = TRUE)
  expect_identical(closed$allpath$labels$caption, closed$unknown$labels$caption)
  expect_equal(known$allpath$data$Percentage[known$allpath$data$Group == "mixed"], 100)
  expect_equal(closed$allpath_bar_err$data$mean_prop[closed$allpath_bar_err$data$Group == "mixed" &
    closed$allpath_bar_err$data$Category == "Unknown"], 0.5)
})

test_that("all-invalid Known Share stays missing across displays", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  fit <- list(raw_activity_matrix = rbind(a = c(A = 0, B = 0), b = c(A = NA, B = 1)))
  meta <- data.frame(group = c("control", "treated"), row.names = c("a", "b"))
  for (display in c("stack", "ledger", "dumbbell")) {
    plots <- ps_share_stack_plot(fit, meta = meta, group.by = "group",
                                 group.1 = "treated", group.2 = "control", display = display)
    coordinate <- attr(plots, "ps_structure_coordinate")
    panels <- plots[c("allpath", "known_only", "known_only_100")]

    expect_equal(coordinate$unit_status$estimable, c(FALSE, FALSE))
    expect_equal(coordinate$group_support$included, c(0L, 0L))
    expect_equal(plots$allpath$data$Percentage, rep(NA_real_, 2))
    expect_identical(plots$allpath$labels$caption,
      "Known Share used only estimable samples (included/total): control 0/1; treated 0/1.")
    expect_identical(attr(plots$allpath, "ps_contrast"),
                     if (display == "dumbbell") "treated - control" else NULL)
    expect_equal(vapply(panels, function(p) p$layers[[1L]]$aes_params$label, character(1)),
                 setNames(rep("Known Share could not be estimated.", 3L), names(panels)))
    expect_no_warning(lapply(panels, ggplot2::ggplotGrob))
    expect_null(plots$unknown$labels$caption)
    expect_null(plots$allpath_bar_err$labels$caption)
  }
})

test_that("saved proportion differences retain current and legacy units", {
  proportions <- rbind(b = c(A = 12, Unknown_Module_1 = 10), a = c(A = 2, Unknown_Module_1 = 8))
  meta <- data.frame(group = c("control", "treated"), row.names = c("a", "b"))
  current_fit <- list(closed_allocation_proportion_matrix = proportions,
                      proportion_matrix = proportions / 100)
  legacy_fit <- list(proportion_matrix = proportions / 100)
  current <- ps_diff_plot(current_fit, meta, use = "proportion", within_known = FALSE,
                          pathways = "A", group.by = "group", reference.group = "control")
  legacy <- ps_diff_plot(legacy_fit, meta, use = "proportion", within_known = FALSE,
                         pathways = "A", group.by = "group", reference.group = "control")
  legacy_plots <- suppressMessages(ps_share_stack_plot(legacy_fit, denominator = "closed"))

  expect_equal(current$raw$Delta, c(10, 0))
  expect_identical(current$plot$labels$y, "Closed allocation difference (pp)")
  expect_equal(legacy$raw$Delta, c(0.1, 0))
  expect_identical(legacy$plot$labels$y, "Saved proportion difference")
  expect_equal(legacy_plots$unknown$data$Percentage, 9)

  current_fit$closed_allocation_proportion_matrix <- rbind(proportions, zero = c(0, 0))
  meta <- rbind(meta, data.frame(group = "control", row.names = "zero"))
  with_zero <- ps_diff_plot(current_fit, meta, use = "proportion", within_known = FALSE,
                            pathways = "A", group.by = "group", reference.group = "control")
  expect_equal(with_zero$raw$Delta, c(10, 0, NA))
})

test_that("pathway correlations retain the upper triangle and pair order", {
  x <- cbind(A = c(1, 1, 3, 7), B = c(3, 4, 1, 7), C = 4:1)
  for (method in c("pearson", "spearman", "kendall")) {
    expected <- stats::cor(x, method = method)
    result <- ps_pathway_corr_plot(x, method = method)
    expect_equal(result$pair_correlation_matrix, expected)
    expect_identical(result$pair_data$pathway1, c("A", "A", "B"))
    expect_identical(result$pair_data$pathway2, c("B", "C", "C"))
    expect_equal(result$pair_data$r, expected[upper.tri(expected)])
    expect_identical(result$pair_data$n_complete, rep(4L, 3))
  }
  expected[1, 2] <- expected[2, 1] <- NA_real_
  saved <- ps_pathway_corr_plot(pair_matrix = expected)
  expect_identical(saved$pair_correlation_matrix, expected)
  expect_identical(saved$pair_data$status,
                   c("nonfinite_provided_correlation", "provided", "provided"))
  expect_identical(saved$pair_data$n_complete, rep(NA_integer_, 3))
})

test_that("each pair uses its own finite samples and ranks", {
  x <- cbind(
    A = c(1, 1, 1, 3, 4, 5),
    B = c(3, 2, 1, NA, NA, NA),
    C = c(1, Inf, NA, 5, 3, 2)
  )
  for (method in c("pearson", "spearman", "kendall")) {
    result <- ps_pathway_corr_plot(x, method = method)
    pairs <- result$pair_data
    expected <- stats::cor(x[c(1, 4:6), "A"], x[c(1, 4:6), "C"], method = method)
    expect_equal(pairs$r, c(NA, expected, NA))
    expect_identical(pairs$n_complete, c(3L, 4L, 1L))
    expect_identical(pairs$status,
                     c("constant_within_pair", "computed", "insufficient_pair_samples"))
  }
  empty <- ps_pathway_corr_plot(x, pair_use = "complete.obs")
  single <- ps_pathway_corr_plot(x, pair_min_n = 5)
  expect_identical(dim(empty$pair_correlation_matrix), c(0L, 0L))
  expect_identical(dim(single$pair_correlation_matrix), c(1L, 1L))
  expect_identical(single$pair_data, empty$pair_data)
})

test_that("UPR keeps the same tint in stacks and ledgers", {
  upr <- "HALLMARK_UNFOLDED_PROTEIN_RESPONSE"
  ids <- c(upr, "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_HYPOXIA")
  stack <- .ps_pr_program_colors(ids, stack_ids = ids)
  ledger <- .ps_pr_program_colors(rev(ids))

  expect_identical(stack[[upr]], "#E6AE9B")
  expect_identical(stack[[upr]], ledger[[upr]])
  expect_length(unique(stack), length(ids))
})

test_that("custom stacks keep observed factor levels, labels and palette overrides", {
  m <- rbind(s1 = c(6, 2, 2), s2 = c(5, 4, 1), s3 = c(1, 1, 8))
  colnames(m) <- c("KEGG_A", "KEGG_B", "KEGG_C")
  groups <- factor(c("B", "A", NA), levels = c("A", "B", "unused"))
  meta <- data.frame(group = groups, row.names = rownames(m))
  out <- suppressMessages(ps_share_stack_plot(
    list(proportion_matrix = m), meta = meta, group.by = "group",
    denominator = "closed", pathway_colors = c(KEGG_A = "#123456")
  ))
  expect_identical(levels(out$allpath$data$Group), c("A", "B"))
  expect_equal(nrow(out$allpath$data), 6)
  expect_equal(sum(is.na(out$allpath_bar_err$data$Group)), 0)
  palette <- ggplot2::ggplot_build(out$allpath)$plot$scales$get_scales("fill")
  colors <- palette$map(colnames(m))
  expect_length(unique(colors), 3)
  expect_equal(unname(colors[1]), "#123456")
  expect_identical(unname(.ps_pr_program_category("Other Known")), "Other")
})

test_that("display labels identify collisions between databases", {
  ids <- c("KEGG_APOPTOSIS", "REACTOME_APOPTOSIS")
  expect_identical(.ps_rmar_market_labels(ids), ids)
  expect_identical(.ps_rmar_market_labels(rep(ids[1], 2)), rep("APOPTOSIS", 2))
})
