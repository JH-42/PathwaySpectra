test_that("group labels wrap at ID boundaries and count wide characters", {
  groups <- c("WT_untreated_control_d7", strrep("\u4e2d", 17L))
  labels <- .ps_ph_wrap_labels(groups, 18L)
  expect_identical(labels[1L], "WT_untreated_\ncontrol_d7")
  expect_equal(nchar(strsplit(labels[2L], "\n")[[1L]], type = "width"), c(18L, 16L))
  expect_identical(gsub("\n", "", labels, fixed = TRUE), groups)
  expect_identical(.ps_ph_wrap_labels("\u4e2d\u6587", 1L), "\u4e2d\n\u6587")
})

test_that("dense pathway plots use wider labels without merging pathway IDs", {
  ids <- paste0("REACTOME_RESPONSE_TO_A_LONG_TREATMENT_NAME_", 1:20)
  ids[20] <- paste0("REACTOME_", strrep("TREATMENT_", 11), "RESPONSE")
  activity <- matrix(seq_len(120L), 6, dimnames = list(paste0("s", 1:6), ids))
  meta <- data.frame(group = rep(c("A", "B"), each = 3), row.names = rownames(activity))
  fit <- structure(list(analysis_activity = activity, fit_type = "bulk",
                        component_roles = stats::setNames(rep("known", 20), ids)),
                   class = "psobj")
  p <- ps_pathway_plot(fit, meta, group.by = "group", group.1 = "A", group.2 = "B",
                       test = "none")
  labels <- p$scales$get_scales("y")$labels
  expect_setequal(names(labels), ids)
  expect_false(any(grepl("\n", labels[ids[1:19]])))
  expect_length(strsplit(labels[ids[20]], "\n")[[1]], 2L)
  expect_true(all(grepl("\n", .ps_ph_pathway_labels(ids[1:8]))))
  expect_gt(.ps_qb_plot_size("activity_difference", p)[1] * 2.54, 10.5)
  expect_equal(.ps_qb_plot_size("share_difference", p), .ps_qb_plot_size("activity_difference", p))
})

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
  tab <- attr(plot, "ps_data")
  expect_identical(tab$direction[tab$pathway == "tied_median"], "No difference")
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

test_that("phenotype tests check IDs only for units with a phenotype", {
  fit <- share_measure_fixture()
  ids <- paste0("s", 1:8)
  fit$analysis_activity <- cbind(A = c(1, 3, 4, 2, 8, 6, 5, 7))
  rownames(fit$analysis_activity) <- ids
  fit$analysis_metadata <- data.frame(sample_id = ids, patient_id = ids, row.names = ids)
  meta <- data.frame(mouse_id = c(ids[1:6], NA, NA), row.names = ids,
                     group = factor(c(rep(c("A", "B"), each = 3), NA, " ")),
                     age = c(1:6, Inf, NA))
  assoc <- function(column, type) {
    ps_phenotype_plot(fit, meta, group.by = column, phenotype_type = type, output = "table")
  }
  x <- fit$analysis_activity[1:6, "A"]
  p <- stats::cor.test(x, rep(0:1, each = 3))$p.value
  expect_equal(assoc("group", "categorical")$p_value, c(p, p))
  expect_equal(assoc("age", "continuous")$p_value, stats::cor.test(x, 1:6)$p.value)

  meta$mouse_id[1] <- NA
  expect_identical(assoc("age", "continuous")$inference_reason, "missing_mouse_id")
})

test_that("pseudobulk sample labels cannot hide recorded patients", {
  fit <- pseudobulk_donors()
  names(fit$metadata)[2] <- "patient_id"
  fit$analysis_metadata$label <- rep(c("pre", "post"), each = 4)
  units <- fit$analysis_metadata[8:1, ]
  units$extra <- 1:8
  pathway <- function(meta) {
    p <- ps_pathway_plot(fit, meta, group.by = "label", group.1 = "post",
                         group.2 = "pre", test = "welch_t")
    attr(p, "ps_data")$p_value
  }
  phenotype <- function(meta) {
    ps_phenotype_plot(fit, meta, group.by = "label", phenotype_type = "categorical",
                      output = "table")
  }
  for (meta in list(NULL, units)) {
    expect_error(pathway(meta), "repeated_patient_id")
    expect_identical(unique(phenotype(meta)$inference_reason), "repeated_patient_id")
    expect_equal(sum(is.finite(phenotype(meta)$p_value)), 0)
  }
  other <- units
  other$label[1] <- "other"
  other$patient_id[1] <- "corrected"
  expect_error(pathway(other), "repeated_patient_id")

  partial <- units
  partial$patient_id[1] <- "P8"
  expect_error(pathway(partial), "repeated_patient_id")
  partial$patient_id[1:4] <- paste0("P", 8:5)
  expect_identical(unique(phenotype(partial)$inference_reason), "repeated_patient_id")
  expect_error(ps_find_markers(fit, partial, group.by = "label", group.1 = "post",
                               group.2 = "pre", method = "welch_t"),
               "Repeated recorded patient_id")

  fit$metadata$patient_id <- fit$membership
  fit$metadata$patient_id[1:2] <- NA
  expect_error(pathway(NULL), "missing_patient_id")
  expect_identical(unique(phenotype(NULL)$inference_reason), "missing_patient_id")
  expect_equal(sum(is.finite(phenotype(NULL)$p_value)), 0)
  expect_error(ps_find_markers(fit, units, group.by = "label", group.1 = "post",
                               group.2 = "pre", method = "welch_t"),
               "Missing recorded patient_id")

  units$patient_id <- paste0("P", units$sample_id)
  x <- fit$analysis_activity[, "A"]
  expect_equal(pathway(units), stats::t.test(x[5:8], x[1:4])$p.value)
  expect_identical(unique(phenotype(units)$status), "estimable")
})

test_that("recorded patients must map to the pairs selected by the user", {
  fit <- pseudobulk_donors()
  names(fit$metadata)[2] <- "patient_id"
  fit$metadata$patient_id[3:4] <- 1
  units <- fit$analysis_metadata
  units$label <- rep(c("T", "B"), each = 4)
  units$sample_id <- units$patient_id <- rep(letters[1:4], 2)
  fit$analysis_metadata <- units
  for (pair in c("sample_id", "patient_id")) {
    expect_error(
      ps_pathway_plot(fit, units, group.by = "label", group.1 = "T", group.2 = "B",
                      paired_by = pair, test = "welch_t"),
      "patient_id_maps_to_multiple_pairs"
    )
  }
})

test_that("a missing donor ID in one cell leaves the donor pair intact", {
  fit <- pseudobulk_donors()
  fit$metadata$donor[1] <- NA
  x <- fit$analysis_activity[, "A"]
  expected <- stats::t.test(x[5:8], x[1:4], paired = TRUE)$p.value
  gene <- ps_find_markers(fit, fit$metadata, group.by = "group", group.1 = "post",
                          group.2 = "pre", paired_by = "donor", method = "welch_t",
                          interval_features = character())$table
  expect_equal(gene$n_reference, 4)
  expect_equal(gene$n_comparison, 4)
  expect_equal(gene$p_value, expected)
  plot <- ps_pathway_plot(fit, fit$metadata, group.by = "group", group.1 = "post",
                          group.2 = "pre", paired_by = "donor", test = "welch_t")
  expect_equal(attr(plot, "ps_data")$p_value, expected)
})

test_that("unpaired donors with trailing spaces leave both marker inputs", {
  fit <- pseudobulk_donors()
  fit$metadata$donor <- rep(c("D1 ", "D2", "D3", "D4"), each = 2, times = 2)
  fit$metadata$donor[9:10] <- "other "
  markers <- ps_find_markers(fit, fit$metadata, group.by = "group", group.1 = "post",
                             group.2 = "pre", paired_by = "donor", method = "welch_t",
                             interval_features = character())
  expect_equal(nrow(markers$metadata), 6)
  expect_equal(ncol(markers$expression), 6)
})

test_that("supplied donor IDs replace only the matching recorded column", {
  fit <- pseudobulk_donors()
  fit$metadata$donor <- fit$membership
  fit$metadata$donor[1:2] <- NA
  x <- fit$analysis_activity[, "A"]
  meta <- data.frame(group = rep(c("pre", "post"), each = 4),
                     donor = names(x), row.names = names(x))
  markers <- function(data) {
    ps_find_markers(fit, data, group.by = "group", group.1 = "post", group.2 = "pre",
                    method = "welch_t", interval_features = character())$table
  }
  pathway <- function(data) {
    p <- ps_pathway_plot(fit, data, group.by = "group", group.1 = "post",
                         group.2 = "pre", test = "welch_t")
    attr(p, "ps_data")$p_value
  }
  phenotype <- function(data) {
    ps_phenotype_plot(fit, data, group.by = "group", phenotype_type = "categorical",
                      output = "table")
  }
  expected <- stats::t.test(x[5:8], x[1:4])$p.value
  expect_equal(markers(meta)$p_value, expected)
  expect_equal(pathway(meta), expected)
  p <- stats::cor.test(x, rep(0:1, each = 4))$p.value
  expect_equal(phenotype(meta)$p_value, c(p, p))

  padded <- meta
  padded$donor[1] <- "D1"
  for (id in c("D1 ", "\u00a0D1", "D1\u3000")) {
    padded$donor[5] <- id
    expect_error(markers(padded), "Repeated supplied donor")
    expect_error(pathway(padded), "repeated_donor")
    tab <- phenotype(padded)
    expect_identical(unique(tab$inference_reason), "repeated_donor")
    expect_equal(sum(is.finite(tab$p_value)), 0)
  }
  padded$donor[5] <- "D\u30001"
  expect_equal(markers(padded)$p_value, expected)
  expect_equal(pathway(padded), expected)

  fit$metadata$mouse_id <- "M"
  expect_error(markers(meta), "Repeated recorded mouse_id")
  expect_error(pathway(meta), "repeated_mouse_id")
  expect_identical(unique(phenotype(meta)$inference_reason), "repeated_mouse_id")

  fit$metadata$mouse_id <- NULL
  fit$metadata$donor[1:2] <- "s5"
  expect_error(markers(meta["group"]), "Repeated recorded donor")
  expect_error(pathway(meta["group"]), "repeated_donor")
  expect_identical(unique(phenotype(meta["group"])$inference_reason), "repeated_donor")
})

test_that("a missing factor level from addNA is excluded from phenotype tests", {
  fit <- pseudobulk_donors()
  fit$metadata$donor <- fit$membership
  meta <- fit$analysis_metadata
  meta$group <- addNA(factor(c(rep(c("pre", "post"), each = 3), NA, NA)))
  tab <- ps_phenotype_plot(fit, meta, group.by = "group",
                           phenotype_type = "categorical", output = "table")
  x <- fit$analysis_activity[1:6, "A"]
  p <- stats::cor.test(x, rep(0:1, each = 3))$p.value
  expect_setequal(tab$phenotype_level, c("pre", "post"))
  expect_equal(tab$n_level, c(3, 3))
  expect_equal(tab$p_value, c(p, p))
})

test_that("pseudobulk plots distinguish donors from technical libraries", {
  fit <- pseudobulk_donors(technical_libraries = TRUE)
  meta <- fit$metadata
  fit$metadata <- share_measure_fixture()$metadata
  pathway <- function(pair = NULL) {
    p <- ps_pathway_plot(fit, meta, group.by = "group", group.1 = "post",
                         group.2 = "pre", paired_by = pair, test = "welch_t")
    attr(p, "ps_data")$p_value
  }
  phenotype <- function() {
    ps_phenotype_plot(fit, meta, group.by = "group", phenotype_type = "categorical",
                      output = "table")
  }
  x <- fit$analysis_activity[, "A"]
  expect_error(pathway(), "repeated_donor")
  expect_identical(unique(phenotype()$inference_reason), "repeated_donor")
  expect_equal(pathway("donor"), stats::t.test(x[5:8], x[1:4], paired = TRUE)$p.value)

  fit$metadata <- meta
  meta <- meta["group"]
  expect_error(pathway(), "repeated_donor")
  meta <- meta[seq(1, 15, by = 2), , drop = FALSE]
  rownames(meta) <- names(x)
  expect_identical(unique(phenotype()$inference_reason), "repeated_donor")

  meta <- fit$metadata
  fit$metadata <- NULL
  meta$donor <- fit$membership
  expect_equal(pathway(), stats::t.test(x[5:8], x[1:4])$p.value)
  expect_identical(unique(phenotype()$status), "estimable")
  meta$donor[1] <- "another"
  expect_error(pathway(), "Unit s1 contains more than one donor.*test='none'")
  expect_identical(unique(phenotype()$inference_reason), "mixed_donor_within_unit")
  expect_identical(unique(phenotype()$status), "descriptive_only")
  names(meta)[names(meta) == "donor"] <- "patient_id"
  expect_error(pathway(), "Unit s1 contains more than one ID in the patient_id column")
  expect_identical(unique(phenotype()$inference_reason), "mixed_patient_id_within_unit")
  names(meta)[names(meta) == "patient_id"] <- "donor"
  meta$donor[1:2] <- NA_character_
  expect_error(pathway(), "missing_donor")
  expect_identical(unique(phenotype()$inference_reason), "missing_donor")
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
