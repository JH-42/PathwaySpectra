# Keep the selected comparison while the user previews several plots.
.ps_qb_single <- function(psobj, meta, sample_column, group.by, fit_rds, tr, language,
                          sample_test = "none", sample_fdr = FALSE, group.2 = NULL,
                          group.1 = NULL, paired_by = NULL, ask_pair = TRUE, pathway = NULL,
                          original_meta = meta) {
  force(original_meta)
  kinds <- c("activity_difference", "activity_samples", "share_difference", "share_samples",
             "gene_box", "gene_lollipop", "observed", "alpha")
  labels <- if (language == "zh") {
    c("Activity \u5747\u503c\u5dee\u68d2\u68d2\u7cd6", "Activity \u5355\u901a\u8def\u9010\u6837\u672c\u5dee\u503c",
      "Known Share \u5747\u503c\u5dee\u68d2\u68d2\u7cd6", "Known Share \u5355\u901a\u8def\u9010\u6837\u672c\u5dee\u503c",
      "\u6210\u5458\u57fa\u56e0\u7bb1\u7ebf\u56fe", "\u6210\u5458\u57fa\u56e0\u5dee\u5f02\u68d2\u68d2\u7cd6")
  } else {
    c("Activity mean difference", "Activity per-sample differences",
      "Known Share mean difference", "Known Share per-sample differences",
      "Member genes - boxplots", "Member genes - lollipops")
  }
  labels <- c(labels, unname(.ps_qb_choices(language)[c("observed", "quadrants")]))
  previous <- list(test = sample_test, fdr = sample_fdr)
  paths <- sort(ps_pathways(psobj, "known"))
  if (!is.null(pathway)) .ps_qb_check_choice(pathway, paths, "pathway", tr)
  palettes <- c(tr("ps_default"), "color4", "color5", "color7")
  tops <- list(activity_difference = 8, share_difference = 8, gene_box = 6, gene_lollipop = 10)
  saves <- c("save_plot", "resize_plot")
  actions <- c("same_groups", "new_groups", "exit")
  style <- "boxplot"
  color <- palettes[1L]
  plot <- comparison <- NULL
  path <- pathway

  # A failed preview or split leaves the last comparison available.
  show_error <- function(e) {
    message(conditionMessage(e))
    NULL
  }

  repeat {
    if (is.null(comparison)) {
      comparison <- .ps_qb_contrast(
        meta, sample_column, group.by, tr, group.2, group.1, paired_by, ask_pair
      )
      selected <- comparison$metadata
      fit <- .ps_qb_subset_fit(psobj, rownames(selected), tr)
      contrast <- comparison[-1L]
      paired <- !is.null(contrast$paired_by)
      groups <- selected[[contrast$group.by]]
      ref <- contrast$group.2
      cmp <- contrast$group.1
      message(tr("comparison_summary", cmp, ref, ref, sum(groups == ref), cmp, sum(groups == cmp)),
              if (paired) tr("pair_summary", nrow(selected) / 2))
    }

    plot <- .ps_qb_select(tr, "single_title", labels, plot, allow_cancel = TRUE)
    if (!length(plot)) break
    kind <- kinds[match(plot, labels)]
    market <- kind %in% c("observed", "alpha")
    view <- NULL
    if (paired && market) {
      message(tr("no_pair_quadrants"))
    } else {
      if (!endsWith(kind, "_difference")) {
        choice <- .ps_qb_select(tr, "single_path", paths, path, allow_cancel = TRUE)
        if (!length(choice)) next
        path <- choice
      }
      can_style <- !paired || nrow(selected) >= 6L
      if (can_style && endsWith(kind, "_samples")) {
        choice <- .ps_qb_select_value(tr, "style_title", c("boxplot", "violin"), style,
                                      allow_cancel = TRUE)
        if (!length(choice)) next
        style <- choice
      }
      if (kind %in% names(tops)) {
        top <- .ps_qb_select(tr, "top_title", c("3", "5", "6", "8", "10", "12"),
                             as.character(tops[[kind]]), allow_cancel = TRUE)
        if (!length(top)) next
        tops[[kind]] <- as.integer(top)
      }
      stats <- list(test = "none", fdr = FALSE)
      if (endsWith(kind, "_samples") || kind == "gene_box") {
        stats <- .ps_qb_sample_test(tr, paired, nrow(selected), previous$test, previous$fdr,
                                    allow_cancel = TRUE)
        if (is.null(stats)) next
        if (can_style) previous <- stats
      }
      choice <- .ps_qb_select(tr, "palette_title", palettes, color, allow_cancel = TRUE)
      if (!length(choice)) next
      color <- choice
      palette <- if (color != palettes[1L]) color
      view <- tryCatch(
        .ps_qb_single_plot(fit, selected, contrast, kind, path, tops[[kind]], palette, tr,
                           if (can_style) style else "boxplot", stats$test, stats$fdr),
        error = show_error
      )
    }

    action <- NULL
    if (!is.null(view)) {
      print(view$p)
      action <- .ps_qb_select_value(tr, "preview_title", c(saves, actions), allow_cancel = TRUE)
      if (!length(action)) next
      if (action == "resize_plot") {
        view$size <- tryCatch(.ps_qb_resize_plot(tr), error = show_error)
        if (is.null(view$size)) next
      }
      if (action %in% saves) {
        if (!is.null(attr(meta, "ps_grouping"))) view$grouping <- .ps_qb_split_table(meta)
        .ps_qb_save_single(view, fit_rds, selected, sample_column, kind, tr)
        action <- NULL
      }
    }
    if (is.null(action)) {
      action <- .ps_qb_select_value(tr, "next_title", actions, allow_cancel = TRUE)
    }
    if (!length(action)) next
    if (action == "exit") break
    if (action != "new_groups") next

    request <- .ps_qb_group_request(original_meta, sample_column, tr)
    if (is.null(request$group.by)) {
      request["group.by"] <- NULL
      grouped <- tryCatch(
        .ps_qb_split_fit(psobj, original_meta, request, tr, TRUE),
        error = show_error
      )
      if (is.null(grouped)) next
      meta <- grouped
      group.by <- "ps_group"
      group.1 <- "High"
      group.2 <- "Low"
    } else {
      meta <- original_meta
      group.by <- request$group.by
      group.1 <- group.2 <- NULL
    }
    paired_by <- comparison <- NULL
    ask_pair <- !is.null(request$group.by)
  }
  invisible(NULL)
}

# Generate an ordinary R call from the same arguments used in the preview.
# Only fixed function and variable names become symbols. Labels stay strings.
.ps_qb_single_plot <- function(psobj, meta, contrast, kind, path, top, palette, tr,
                               style = "boxplot", sample_test = "none", sample_fdr = FALSE) {
  lines <- character()
  draw <- function(target, fn, inputs, args) {
    vars <- switch(fn, ps_gene_plot = list(quote(markers)),
                   ps_find_markers = list(quote(gene_fit), quote(meta)),
                   list(quote(psobj), quote(meta)))
    cmd <- as.call(c(list(as.name(fn)), vars, args))
    lines <<- c(lines, paste0(target, " <- ", deparse1(cmd, width.cutoff = 85L, collapse = "\n")))
    if (!is.null(inputs)) do.call(fn, c(inputs, args))
  }
  data <- list(psobj = psobj, metadata = meta)
  if (kind %in% c("observed", "alpha")) {
    contrast$paired_by <- NULL
    alpha <- kind == "alpha"
    # The market API needs four explicit colours, in Q1 to Q4 order.
    if (!is.null(palette)) palette <- .ps_pr_catalog_colors(palette, n = 4L)
    view <- draw("view", "ps_market_plot", data, c(contrast, list(
      alpha = alpha, output = "both", palette = palette,
      title = .ps_qb_choices("en")[[if (alpha) "quadrants" else "observed"]],
      label_pathways = path, top_per_quadrant = 1L, label_unknown_top_n = 1L)))
    reason <- .ps_qb_market_note(view$table, alpha, tr)
    if (length(reason)) stop(reason, call. = FALSE)
    p <- view$plot + ggplot2::theme(plot.margin = ggplot2::margin(5, 14, 5, 5))
    lines <- c(lines, "p <- view$plot + ggplot2::theme(plot.margin = ggplot2::margin(5, 14, 5, 5))")
    size <- c(6.6, 4.8)
  } else if (kind %in% c("gene_box", "gene_lollipop")) {
    box <- kind == "gene_box"
    if (!box) sample_test <- "none"
    markers <- .ps_qb_markers(psobj, meta, contrast$group.by, contrast$group.1,
                              contrast$group.2, contrast$paired_by, path, sample_test)
    lines <- "gene_fit <- psobj"
    if (sample_test != "limma") {
      lines <- c(lines, paste0("genes <- psobj$fit$known_gene_sets_identity[[", deparse1(path), "]]"),
                 "expr <- psobj$analysis_expression",
                 "if (length(genes)) gene_fit$analysis_expression <- expr[rownames(expr) %in% genes, , drop = FALSE]")
    }
    draw("markers", "ps_find_markers", NULL, c(contrast, list(
      pathway = path, method = sample_test, interval_features = character(), adjustment_scope = "selected")))
    if (sample_test != "limma") lines <- c(lines, "markers$table$n_ps_expression_genes <- nrow(expr)")
    p <- draw("p", "ps_gene_plot", list(markers = markers), list(
      pathway = path, type = if (box) "boxplot" else "lollipop",
      label = if (box) .ps_qb_gene_label(sample_test, sample_fdr) else "effect",
      use_fdr = if (sample_test == "none") TRUE else sample_fdr, top_n = top, palette = palette))
    size <- if (box) c(8, max(5, ceiling(top / 3) * 1.8)) else c(6.6, max(4.8, top * .32))
  } else {
    sample_plot <- endsWith(kind, "_samples")
    opts <- if (sample_plot) {
      list(pathways = path, type = "delta", plot_type = style, test = sample_test, use_fdr = sample_fdr)
    } else {
      list(diff_stat = "mean", test = "none", top_n = top)
    }
    p <- draw("p", "ps_pathway_plot", data, c(contrast, opts, list(
      measure = if (startsWith(kind, "share")) "known_share" else "activity", palette = palette)))
    size <- if (sample_plot) {
      c(6.6, 3.9)
    } else if (kind == "share_difference") {
      c(7, max(4.8, top * .52))
    } else {
      c(9, 8)
    }
  }
  stats <- if (sample_test != "none") attr(p, "ps_data", exact = TRUE)
  list(p = p, lines = lines, size = size, statistics = stats)
}

# Read the device only after the modal menu has closed.
.ps_qb_resize_plot <- function(tr, read = readline) {
  device <- grDevices::dev.cur()
  answer <- if (.ps_qb_mac()) {
    trimws(.ps_qb_native(tr, "input", tr("resize_prompt"), ""))
  } else trimws(read(tr("resize_prompt")))
  if (nzchar(answer)) {
    cm <- suppressWarnings(as.numeric(strsplit(answer, "[[:space:]]+")[[1L]]))
  } else {
    if (device == 1L || device != grDevices::dev.cur()) {
      stop(tr("preview_closed"), call. = FALSE)
    }
    cm <- grDevices::dev.size("in") * 2.54
    if (max(cm) > 50) {
      cm <- 50 * (cm / max(cm))
      message(tr("scaled_size", cm[1], cm[2]))
    }
  }
  if (length(cm) != 2L || any(!is.finite(cm)) || any(cm < 1 | cm > 50)) {
    stop(tr("invalid_size"), call. = FALSE)
  }
  # Avoid truncating a whole pixel or PDF point due to device round-off.
  round(cm / 2.54, 12L)
}

.ps_qb_save_single <- function(view, fit_rds, meta, sample_column, kind, tr) {
  folder <- .ps_qb_output_path(fit_rds, NULL, tr, prefix = paste0("PS_plot_", kind, "_"))
  if (!dir.create(folder)) stop(tr("output_save_failed", folder), call. = FALSE)
  csv <- file.path(folder, "metadata.csv")
  utils::write.csv(meta, csv, row.names = FALSE, fileEncoding = "UTF-8", na = "")
  if (!is.null(view$grouping)) {
    utils::write.csv(view$grouping, file.path(folder, "grouping.csv"),
                     row.names = FALSE, fileEncoding = "UTF-8")
  }
  if (!is.null(view$statistics)) {
    utils::write.csv(view$statistics, file.path(folder, "statistics.csv"),
                     row.names = FALSE, fileEncoding = "UTF-8")
  }
  cm <- view$size * 2.54
  dimensions <- sprintf('width = %.8g, height = %.8g, units = "cm"', cm[1], cm[2])
  pdf_hint <- if (.ps_qb_quartz()) {
    'function(filename, ...) grDevices::quartz(type = "pdf", file = filename, ...)'
  } else "grDevices::cairo_pdf"
  script <- c(
    paste("# PathwaySpectra", utils::packageVersion("PathwaySpectra")),
    "# Keep the original fit. If files move, update these two paths.",
    "library(PathwaySpectra)",
    paste0("psobj <- readRDS(", deparse1(normalizePath(fit_rds, winslash = "/")), ")"),
    paste0("meta <- read.csv(", deparse1(csv), ","),
    '  fileEncoding = "UTF-8", colClasses = "character", check.names = FALSE, na.strings = "")',
    paste0("id <- ", deparse1(sample_column)),
    "ids <- rownames(psobj$analysis_activity)",
    "stopifnot(id %in% names(meta), !anyDuplicated(meta[[id]]), all(meta[[id]] %in% ids))",
    "# Only compared samples are in the CSV. Other fitted samples get no group.",
    "meta <- meta[match(ids, meta[[id]]), , drop = FALSE]",
    "rownames(meta) <- ids",
    "", "# Effect direction: group.1 minus group.2", view$lines, "print(p)", "",
    paste0('# ggplot2::ggsave("new.png", p, ', dimensions, ', dpi = 600, bg = "white")'),
    paste0('# ggplot2::ggsave("new.pdf", p, ', dimensions, ', device = ', pdf_hint, ', bg = "white")')
  )
  writeLines(enc2utf8(script), file.path(folder, "replot.R"), useBytes = TRUE)
  for (ext in c("png", "pdf")) {
    device <- if (ext == "pdf" && .ps_qb_quartz()) {
      .ps_qb_quartz_pdf
    } else if (ext == "pdf" && capabilities("cairo")) grDevices::cairo_pdf else ext
    ggplot2::ggsave(file.path(folder, paste0("plot.", ext)), plot = view$p, device = device,
                    width = view$size[1], height = view$size[2], dpi = 600, bg = "white")
  }
  message(tr("plot_saved", cm[1], cm[2], folder))
}
