test_that("a saved zero marker redraws in neutral gray", {
  markers <- small_markers()
  markers$table$direction[markers$table$gene == "tied"] <- "Higher in cmp"
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  saveRDS(markers, path)
  plot <- ps_gene_plot(readRDS(path))
  plot_data <- attr(plot, "ps_plot_data")
  tied <- as.character(plot_data$gene) == "tied"
  expect_identical(plot_data$direction[tied], "No difference")
  expect_identical(ggplot2::ggplot_build(plot)$data[[2L]]$colour[tied], "#8C8C8C")
})

test_that("raw-count projections label both gene plots with their log expression scale", {
  markers <- small_markers()
  markers$settings$plot_scale <- "raw_count_projection"
  markers$table$plot_scale <- "raw_count_projection"
  markers$table$test_scale <- "raw_count_projection"

  lollipop <- ps_gene_plot(markers, type = "lollipop", label = "none")
  boxplot <- ps_gene_plot(markers, type = "boxplot", label = "none")

  expect_identical(lollipop$labels$x, "Mean expression difference (log2)")
  expect_identical(boxplot$labels$y, "Expression, log2(CPM + 1)")
})

test_that("paired gene boxplot lines meet points and independent points still jitter", {
  unpaired <- small_markers()
  metadata <- unpaired$metadata
  metadata$patient_id <- rep(c("p1", "p2"), 2L)
  object <- structure(
    list(analysis_expression = unpaired$expression, fit_type = "bulk",
         fit = list(known_gene_sets = unpaired$pathway_registry),
         training_scale = unpaired$settings$plot_scale),
    class = c("psobj", "list")
  )
  markers <- ps_find_markers(object, metadata, method = "none",
                             paired_by = "patient_id", group.by = "status",
                             group.1 = "cmp", group.2 = "ref", pathway = "A",
                             interval_features = character())
  paired_plot <- ps_gene_plot(markers, type = "boxplot", label = "none")
  built <- ggplot2::ggplot_build(paired_plot)$data
  coordinates <- function(layer) {
    data <- layer[, c("PANEL", "x", "y")]
    data <- data[order(data$PANEL, data$x, data$y), ]
    rownames(data) <- NULL
    data
  }
  expect_identical(coordinates(built[[1L]]), coordinates(built[[3L]]))
  expect_identical(attr(paired_plot, "ps_data")$delta, markers$table$delta)

  independent_plot <- ps_gene_plot(unpaired, type = "boxplot", label = "none")
  points <- ggplot2::ggplot_build(independent_plot)$data[[2L]]
  expect_gt(max(abs(points$x - round(points$x))), 0)
})

test_that("a zero displayed pathway difference has a neutral label and color", {
  activity <- cbind(tied_median = c(1, 3, 2, 2, 2, 6), higher = c(1, 2, 3, 4, 5, 6))
  rownames(activity) <- paste0("s", 1:6)
  metadata <- data.frame(status = rep(c("ref", "cmp"), each = 3L),
                         row.names = rownames(activity))
  roles <- c(tied_median = "known", higher = "known")
  object <- structure(list(analysis_activity = activity, component_roles = roles,
                           analysis_metadata = metadata, fit_type = "bulk"),
                      class = c("psobj", "list"))
  plot <- ps_pathway_plot(object, metadata, group.by = "status",
                          group.1 = "cmp", group.2 = "ref", test = "none")
  plot_data <- attr(plot, "ps_plot_data")
  tied <- as.character(plot_data$pathway) == "tied_median"
  expect_identical(plot_data$direction_group[tied], "No difference")
  expect_identical(ggplot2::ggplot_build(plot)$data[[2L]]$colour[tied], "#8C8C8C")
})

test_that("a missing composition row is absent from the group mean", {
  share <- rbind(s1 = c(A = 30, B = 70), s2 = c(A = NA_real_, B = 80))
  object <- structure(list(share = share, component_roles = c(A = "known", B = "known")),
                      class = "psobj")
  metadata <- data.frame(group = rep("treated", nrow(share)), row.names = rownames(share))
  table <- ps_overview_plot(object, metadata, group.by = "group", type = "composition", output = "table")

  expect_identical(table$mean[match(c("A", "B"), table$feature)], c(30, 70))
  expect_identical(unname(table$n), c(1, 1))
})

test_that("both pathway views reject unsupported component roles and measure values", {
  object <- share_measure_fixture()
  comparison <- list(psobj = object, metadata = object$metadata, group.by = "group",
                     group.1 = "cmp", group.2 = "ref")
  for (type in c("lollipop", "delta")) {
    expect_error(do.call(ps_pathway_plot, c(comparison,
      list(type = type, measure = "share"))), 'Choose "known_share"')
    expect_error(do.call(ps_pathway_plot, c(comparison,
      list(type = type, pathways = "Unknown_Test", measure = "known_share"))),
      "Unsupported component.*Unknown_Test")
    for (excluded in c("Background_noncore", "Unallocated_Residual")) {
      expect_error(do.call(ps_pathway_plot, c(comparison,
        list(type = type, pathways = excluded, measure = "all_share"))),
        paste0("Unsupported component.*", excluded))
    }
  }
  unknown <- do.call(ps_pathway_plot, c(comparison,
    list(pathways = "Unknown_Test", measure = "all_share", test = "none")))
  expect_identical(attr(unknown, "ps_data")$pathway, "Unknown_Test")
})

test_that("phenotype and overview use coefficient shares on analysis rows", {
  object <- share_measure_fixture()
  calls <- list(psobj = object, metadata = object$metadata, group.by = "trait",
                phenotype_type = "continuous", output = "table")
  known <- do.call(ps_phenotype_plot, c(calls, list(measure = "known_share")))
  all_share <- do.call(ps_phenotype_plot, c(calls, list(measure = "all_share")))
  overview_calls <- list(psobj = object, metadata = object$metadata, group.by = "trait",
                         phenotype_type = "continuous", output = "table", type = "phenotype")
  wrapped <- do.call(ps_overview_plot, c(overview_calls, list(measure = "known_share")))
  expect_identical(known, wrapped)
  expect_setequal(known$module, c("A", "B"))
  expect_setequal(all_share$module, c("A", "B", "Unknown_Test"))
  expected <- stats::cor(ps_known_coefficient_share(object)[, "A"], object$metadata$trait,
                        use = "complete.obs")
  expect_equal(known$association[known$module == "A"], expected)
  expect_true(all(known$measure == "known_share"))
  expect_error(do.call(ps_phenotype_plot, c(calls, list(measure = "share"))),
               'Choose "known_share"')
  expect_error(do.call(ps_overview_plot, c(overview_calls, list(measure = "share"))),
               'Choose "known_share"')
})


test_that("Known ranking retains a pathway with all shares missing", {
  share <- rbind(a = c(A = NA_real_, B = 70), b = c(A = NA_real_, B = 80))
  fit <- structure(list(share = share, component_roles = c(A = "known", B = "known")),
                   class = "psobj")
  meta <- data.frame(group = rep("treated", 2L), row.names = rownames(share))

  out <- ps_overview_plot(fit, meta, group.by = "group",
                          type = "composition", output = "table")
  expect_setequal(out$feature, c("A", "B"))
  expect_identical(out$feature, c("B", "A"))
  expect_equal(out$mean[out$feature == "B"], 100)
  expect_equal(out$n, c(2, 0))
  expect_true(is.na(out$mean[out$feature == "A"]))

  both <- ps_overview_plot(fit, meta, group.by = "group",
                           type = "composition", output = "both")
  expect_identical(both$table, out)
  expect_identical(both$plot$data$feature, "B")
  expect_identical(levels(both$plot$data$component), "B")
})

test_that("composition normalizes complete profiles and retains missing summaries", {
  share <- rbind(a = c(A = 30, B = 70), b = c(A = 20, B = 80))
  fit <- structure(list(share = share, component_roles = c(A = "known", B = "known")),
                   class = "psobj")
  meta <- data.frame(group = rep("treated", 2L), row.names = rownames(share))

  finite <- ps_overview_plot(fit, meta, group.by = "group", output = "both")
  expect_identical(finite$table$feature, c("B", "A"))
  expect_equal(finite$table$mean, c(75, 25))
  expect_equal(finite$table$n, c(2, 2))
  expect_identical(finite$plot$data, finite$table)

  fit$share["a", "A"] <- NA_real_
  partial <- ps_overview_plot(fit, meta, group.by = "group", output = "table")
  expect_equal(partial$mean, c(80, 20))
  expect_equal(partial$n, c(1, 1))

  fit$share[,] <- NA_real_
  missing <- ps_overview_plot(fit, meta, group.by = "group", output = "both")
  expect_setequal(missing$table$feature, c("A", "B"))
  expect_equal(missing$table$n, c(0, 0))
  expect_true(all(is.na(missing$table$mean)))
  expect_equal(nrow(missing$plot$data), 0)
})

test_that("blank pairing columns cannot silently become independent contrasts", {
  fit <- share_measure_fixture()
  for (paired in c("", NA_character_)) {
    expect_error(
      ps_pathway_plot(fit, fit$metadata, pathways = "A", type = "delta",
                      group.by = "group", group.1 = "cmp", group.2 = "ref",
                      paired_by = paired),
      "paired_by must name one metadata column.", fixed = TRUE
    )
  }
})
