test_that("invalid UTF-8 cannot silently turn a complete file into a subset", {
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path), add = TRUE)
  read_input <- function(kind, lang) {
    .ps_qb_read_table(path, kind, .ps_qb_text(lang), lang)
  }
  before <- charToRaw(paste0("id,note\n", paste0("s", 1:12, ",\n", collapse = ""), "s13,"))
  after <- charToRaw(paste0("\n", paste0("s", 14:24, ",\n", collapse = "")))
  gbk <- as.raw(c(0xb8, 0xb4, 0xb2, 0xe9))
  writeBin(c(before, gbk, after), path)
  expect_error(read_input("metadata", "en"), "metadata.*CSV UTF-8.*docs/en/")
  expect_error(read_input("expression", "zh"), "CSV UTF-8.*docs/zh/")
  writeBin(c(charToRaw("id,"), gbk, charToRaw("\ns1,1\n")), path)
  expect_error(read_input("expression", "en"), "invalid UTF-8")

  note <- "\u590d\u67e5"
  for (bom in list(raw(), as.raw(c(0xef, 0xbb, 0xbf)))) {
    writeBin(c(bom, before, charToRaw(enc2utf8(note)), after), path)
    meta <- read_input("metadata", "en")
    expect_identical(meta$id, paste0("s", 1:24))
    expect_identical(meta$note[13], note)
  }
})

test_that("plot choices are validated before opening files or fitting", {
  expect_error(ps_quick_bulk(expression = "unused.csv", plots = "quadrant", language = "en"), "plots")
  expect_error(ps_quick_bulk(expression = "unused.csv", pptx = "yes", language = "en"), "pptx")
})

test_that("changing from a gene split only offers samples in the saved fit", {
  ids <- paste0("s", 1:6)
  meta <- data.frame(group = rep(c("A", "B"), 4), row.names = c(rev(ids), "x1", "x2"))
  tr <- .ps_qb_text("en")
  expect_message(scope <- .ps_qb_sample_scope(meta, ids, NULL, NULL, TRUE, TRUE, tr), "x1, x2")
  expect_identical(rownames(scope$metadata), ids)
  subset <- .ps_qb_sample_scope(meta[1:4, , drop = FALSE], ids, NULL, "group", TRUE, TRUE, tr)
  expect_identical(rownames(subset$metadata), ids[3:6])
})

test_that("a cutoff in a replay script preserves its exact double", {
  args <- quick_bulk_test_inputs("log2")$args
  meta <- read.delim(args$metadata, check.names = FALSE)
  meta$Subject[meta$Subject == 1] <- 0L
  write.table(meta, args$metadata, sep = "\t", row.names = FALSE)

  args[c("group.by", "group.1", "group.2", "output_dir")] <- NULL
  args$phenotype <- "Subject"
  args$split_method <- "cutoff"
  args$plots <- character()

  for (cutoff in c(2 - .Machine$double.eps, 1e-308)) {
    args$cutoff <- cutoff
    result <- suppressMessages(do.call(ps_quick_bulk, args))
    record <- file.path(result$output_dir, "run_record.R")
    if (cutoff >= .Machine$double.xmin) {
      text <- paste(readLines(record, encoding = "UTF-8"), collapse = "\n")
      expect_match(text, sprintf("%a", args$cutoff), fixed = TRUE)
    }
    env <- new.env(parent = baseenv())
    replay <- suppressMessages(source(record, local = env, encoding = "UTF-8")$value)
    saved <- env$choices
    expect_identical(saved$cutoff, args$cutoff)
    expect_identical(result$metadata$ps_group, rep(c("Low", "High", "High"), 2))
    expect_identical(replay$metadata$ps_group, result$metadata$ps_group)
  }
})

test_that("default export sizes follow displayed rows and four-column gene facets", {
  size <- function(kind, n) .ps_qb_plot_size(kind, list(data = data.frame(gene = seq_len(n)))) * 2.54
  expect_equal(size("activity_difference", 8), c(10.5, 9))
  expect_equal(size("share_difference", 8), size("activity_difference", 8))
  expect_equal(size("share_samples", 8), size("activity_samples", 8))
  for (kind in c("activity_difference", "share_difference", "gene_lollipop", "gene_box", "cc")) {
    expect_lt(size(kind, 3)[2], size(kind, 8)[2])
    expect_lt(size(kind, 8)[2], size(kind, 12)[2])
  }
})

test_that("wrapped pathway labels preserve IDs and make room for all rows", {
  ids <- paste0("REACTOME_ANTIGEN_PRESENTATION_FOLDING_ASSEMBLY_AND_PEPTIDE_LOADING_OF_CLASS_I_MHC_", 1:8)
  labels <- .ps_ph_pathway_labels(ids)
  expect_identical(names(labels), ids)
  expect_lte(max(nchar(unlist(strsplit(labels, "\n")))), 25L)
  expect_identical(.ps_ph_size_labels(4.903528), "4.9")
  expect_identical(.ps_ph_size_labels(15.346262), "15.3")

  plot <- list(data = data.frame(pathway = ids))
  expect_gt(.ps_qb_plot_size("activity_difference", plot)[2L] * 2.54, 9)
  expect_gt(.ps_qb_plot_size("gsea", plot)[2L] * 2.54, 9)
  cc <- .ps_qb_cc_plot(ids, 1:8, "Condition cost", "Cost",
                       paste(ids[1L], "| CC = 10"), .ps_ph_short_component_names(ids))
  expect_match(cc$labels$subtitle, "\n")
  expect_identical(as.character(cc$data$id), ids)
  short <- .ps_qb_cc_plot(letters[1:8], 1:8, "Condition cost", "Cost", "CC = 10")
  expect_gt(.ps_qb_plot_size("cc", cc)[2L], .ps_qb_plot_size("cc", short)[2L])
})

test_that("group names leave room for both legends and the composition axis title", {
  file <- tempfile(fileext = ".png")
  grDevices::png(file, width = 10.5, height = 9, units = "cm", res = 144)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  })

  activity <- cbind(INFLAMMATORY_RESPONSE = 1:6, MYC_TARGETS_V1 = 6:1)
  rownames(activity) <- paste0("s", 1:6)
  meta <- data.frame(sample_id = rownames(activity), patient_id = rownames(activity),
                     group = rep(c("Non-responder", "Responder"), each = 3),
                     row.names = rownames(activity))
  fit <- structure(list(analysis_activity = activity, share = 100 * activity / 7,
                        component_roles = stats::setNames(c("known", "known"), colnames(activity)),
                        analysis_metadata = meta, fit_type = "bulk"), class = "psobj")
  for (measure in c("activity", "known_share")) {
    p <- ps_pathway_plot(fit, meta, group.by = "group", group.1 = "Responder",
                         group.2 = "Non-responder", measure = measure, test = "none")
    expect_identical(p$labels$subtitle, "Responder \u2212 Non-responder")
    layout <- ggplot2::ggplotGrob(p)
    legend <- layout$grobs[[match("guide-box-top", layout$layout$name)]]
    width <- sum(layout$widths) + sum(legend$widths)
    expect_lt(grid::convertWidth(width, "in", valueOnly = TRUE), grDevices::dev.size()[1])
  }

  stack <- ps_overview_plot(fit, meta, group.by = "group", type = "composition")
  layout <- ggplot2::ggplotGrob(stack)
  title <- layout$grobs[[match("ylab-l", layout$layout$name)]]$children[[1L]]
  height <- attr(stack, "ps_recommended_height_in") - stack$facet$outer_height
  expect_lt(grid::convertHeight(grid::grobHeight(title), "in", valueOnly = TRUE), height)

  meta$group <- rep(c("Baseline, control mice", "Early treatment group"), each = 3)
  meta$pair <- c(1:3, 3:1)
  paired <- ps_pathway_plot(fit, meta, group.by = "group", group.1 = "Early treatment group",
                            group.2 = "Baseline, control mice", paired_by = "pair",
                            diff_stat = "mean", test = "wilcoxon")
  lines <- strsplit(paired$labels$subtitle, "\n", fixed = TRUE)[[1L]]
  expect_identical(lines[1], "Early treatment group \u2212 Baseline, control mice")
  expect_match(lines[2], "^Wilcoxon signed-rank test, unadjusted p, paired ")

  meta$group <- rep(c("Knockout untreated", "Wild type untreated"), each = 3)
  samples <- ps_pathway_plot(fit, meta, group.by = "group", group.1 = "Knockout untreated",
                             group.2 = "Wild type untreated", type = "delta",
                             pathways = "INFLAMMATORY_RESPONSE", test = "wilcoxon")
  axis <- ggplot2::ggplot_build(samples)$layout$panel_params[[1L]]$x
  expect_identical(as.character(axis$get_limits()), rev(unique(meta$group)))
  expect_match(samples$labels$subtitle, "\nWilcoxon rank-sum test, p = ")
  expect_match(samples$labels$y, "from\nWild type untreated mean")
})
