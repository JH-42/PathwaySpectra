#################################################
############## Single plot preview ##############
#################################################

.ps_qb_single <- function(psobj, meta, sample_column, group.by, fit_rds, tr, language,
                          sample_test = "none", sample_fdr = FALSE, group.2 = NULL,
                          group.1 = NULL, paired_by = NULL, ask_pair = TRUE, pathway = NULL,
                          original_meta = meta, pptx = NULL) {
  .ps_qb_check_pptx(pptx, tr)
  force(original_meta)
  kinds <- c("activity_difference", "activity_samples", "share_difference", "share_samples",
             "gene_box", "gene_lollipop", "observed", "alpha", "ledger", "stack")
  labels <- if (language == "zh") {
    c("Activity \u5747\u503c\u5dee\u68d2\u68d2\u7cd6", "Activity \u5355\u901a\u8def\u9010\u6837\u672c\u5dee\u503c",
      "Known Share \u5747\u503c\u5dee\u68d2\u68d2\u7cd6", "Known Share \u5355\u901a\u8def\u9010\u6837\u672c\u5dee\u503c",
      "\u6210\u5458\u57fa\u56e0\u7bb1\u7ebf\u56fe", "\u6210\u5458\u57fa\u56e0\u5dee\u5f02\u68d2\u68d2\u7cd6")
  } else {
    c("Activity mean difference", "Activity per-sample differences",
      "Known Share mean difference", "Known Share per-sample differences",
      "Member genes - boxplots", "Member genes - lollipops")
  }
  extra <- c("observed", "quadrants", "ledger", "stack")
  labels <- c(labels, unname(.ps_qb_choices(language)[extra]))
  previous <- list(test = sample_test, fdr = sample_fdr)
  paths <- sort(ps_pathways(psobj, "known"))
  if (!is.null(pathway)) .ps_qb_check_choice(pathway, paths, "pathway", tr)
  palettes <- c(tr("ps_default"), "color4", "color5", "color7")
  tops <- list(activity_difference = 8, share_difference = 8, gene_box = 6,
               gene_lollipop = 10, ledger = 8, stack = 8)
  saves <- c("save_plot", "resize_plot")
  actions <- c("same_groups", "new_groups", "exit")
  style <- "boxplot"
  color <- palettes[1L]
  plot <- if (.ps_pcom_default_display(length(paths)) == "ledger") labels[kinds == "ledger"]
  path <- pathway

  show_error <- function(e) {
    .ps_qb_single_notice(tr, conditionMessage(e))
  }

  prepare <- function(data, column, ref = NULL, cmp = NULL, pair = NULL, ask = TRUE) {
    comparison <- .ps_qb_contrast(data, sample_column, column, tr, ref, cmp, pair, ask)
    selected <- comparison$metadata
    fit <- .ps_qb_subset_fit(psobj, rownames(selected), tr)
    contrast <- comparison[-1L]
    groups <- selected[[contrast$group.by]]
    ref <- contrast$group.2
    cmp <- contrast$group.1
    .ps_qb_progress(tr("comparison_summary", cmp, ref, ref, sum(groups == ref), cmp, sum(groups == cmp)),
                    if (!is.null(contrast$paired_by)) tr("pair_summary", nrow(selected) / 2))
    derived <- !is.null(attr(data, "ps_grouping"))
    note <- .ps_qb_filter_note(psobj, contrast$group.by, derived, tr)
    if (length(note)) .ps_qb_progress(note)
    list(meta = data, selected = selected, fit = fit, contrast = contrast, filter_note = note)
  }

  change_groups <- function() {
    request <- .ps_qb_group_request(original_meta, sample_column, tr)
    if (!is.null(request$group.by)) return(prepare(original_meta, request$group.by))
    request["group.by"] <- NULL
    grouped <- .ps_qb_split_fit(psobj, original_meta, request, tr, TRUE)
    prepare(grouped, "ps_group", "Low", "High", ask = FALSE)
  }

  choose_groups <- function(initial = FALSE) {
    choose <- change_groups
    if (initial) choose <- function() prepare(meta, group.by, group.2, group.1, paired_by, ask_pair)
    repeat {
      candidate <- tryCatch(choose(), error = identity)
      if (!inherits(candidate, "error")) return(candidate)
      if (identical(conditionMessage(candidate), tr("cancelled"))) return(NULL)
      prefix <- if (!initial) tr("change_failed")
      reason <- .ps_qb_group_error(candidate, tr, echo = TRUE, prefix = prefix)
      prompt <- paste(reason, tr("retry_compare"), sep = "\n\n")
      if (!.ps_qb_prompt(tr, prompt, retry = TRUE)) return(NULL)
      choose <- change_groups
    }
  }

  next_action <- function() {
    .ps_qb_select_value(tr, "next_title", actions, allow_cancel = TRUE)
  }

  current <- choose_groups(initial = TRUE)
  if (is.null(current)) return(invisible(NULL))
  action <- "same_groups"
  repeat {
    if (identical(action, "exit")) break
    if (identical(action, "new_groups")) {
      candidate <- choose_groups()
      if (is.null(candidate)) {
        action <- next_action()
        if (!length(action)) break
        next
      }
      current <- candidate
      action <- "same_groups"
    }

    selected <- current$selected
    contrast <- current$contrast
    paired <- !is.null(contrast$paired_by)

    choices <- if (paired) labels[!kinds %in% c("observed", "alpha")] else labels
    if (!is.null(plot) && !plot %in% choices) plot <- NULL
    plot <- .ps_qb_select(tr, "single_title", choices, plot, allow_cancel = TRUE)
    if (!length(plot)) break
    kind <- kinds[match(plot, labels)]

    if (!endsWith(kind, "_difference") && !kind %in% c("ledger", "stack")) {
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
      stats <- .ps_qb_sample_test(tr, paired, current$fit, selected,
                                  previous$test, previous$fdr, allow_cancel = TRUE,
                                  contrast = contrast)
      if (is.null(stats)) next
      if (isTRUE(stats$chosen)) previous <- stats
    }
    palette <- NULL
    if (kind != "stack") {
      choice <- .ps_qb_select(tr, "palette_title", palettes, color, allow_cancel = TRUE)
      if (!length(choice)) next
      color <- choice
      if (color != palettes[1L]) palette <- color
    }
    view <- tryCatch({
      preview <- .ps_qb_single_plot(current$fit, selected, contrast, kind, path,
                                    tops[[kind]], palette, tr, if (can_style) style else "boxplot",
                                    stats$test, stats$fdr)
      print(preview$p)
      preview
    }, error = show_error)
    if (is.null(view)) {
      action <- next_action()
      next
    }

    action <- .ps_qb_select_value(tr, "preview_title", c(saves, actions), allow_cancel = TRUE)
    if (!length(action) || !action %in% saves) next
    if (action == "resize_plot") {
      view$size <- tryCatch(.ps_qb_resize_plot(tr), error = show_error)
      if (is.null(view$size)) next
    }
    repeat {
      saved <- tryCatch({
        if (!is.null(attr(current$meta, "ps_grouping"))) view$grouping <- .ps_qb_split_table(current$meta)
        view$filter_note <- current$filter_note
        .ps_qb_save_single(view, fit_rds, selected, sample_column, kind, tr, pptx)
      }, error = identity)
      if (!inherits(saved, "error")) break
      reason <- paste(tr("save_failed"), conditionMessage(saved), sep = "\n")
      if (!.ps_qb_single_notice(tr, reason, "retry_save")) break
    }
    action <- next_action()
  }
  invisible(NULL)
}

.ps_qb_single_notice <- function(tr, text, retry = NULL) {
  .ps_qb_progress(text)
  if (!is.null(retry)) {
    return(.ps_qb_prompt(tr, paste(text, tr(retry), sep = "\n\n"), retry = TRUE))
  }
  .ps_qb_prompt(tr, text)
  NULL
}

##################################################
############## Plot and replay code ##############
##################################################

# Only fixed function and variable names become symbols. Labels stay strings.
.ps_qb_single_plot <- function(psobj, meta, contrast, kind, path, top, palette, tr,
                               style = "boxplot", sample_test = "none", sample_fdr = FALSE) {
  lines <- character()
  draw <- function(target, fn, inputs, args) {
    vars <- switch(fn, ps_gene_plot = list(quote(markers)),
                   ps_find_markers = list(quote(gene_fit), quote(meta)),
                   ps_share_stack_plot = list(quote(psobj$fit), meta = quote(group_data)),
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
  } else if (kind %in% c("ledger", "stack")) {
    groups <- c(contrast$group.2, contrast$group.1)
    condition <- factor(meta[[contrast$group.by]], levels = groups)
    group_data <- data.frame(Sample = rownames(meta), condition = condition)
    lines <- c(
      paste0("groups <- ", deparse1(groups)),
      paste0("condition <- factor(meta[[", deparse1(contrast$group.by), "]], levels = groups)"),
      "group_data <- data.frame(Sample = rownames(meta), condition = condition)"
    )
    colors <- if (!is.null(palette)) .ps_pr_catalog_colors(palette, 2L, groups)
    view <- draw("view", "ps_share_stack_plot", list(psobj$fit, meta = group_data), list(
      group.by = "condition", display = kind, n_top = top,
      label_categories = FALSE, group_colors = colors
    ))
    panel <- if (kind == "stack") "allpath" else "known_only"
    p <- view[[panel]]
    lines <- c(lines, paste0("p <- view$", panel))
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
  } else {
    sample_plot <- endsWith(kind, "_samples")
    opts <- if (sample_plot) {
      list(pathways = path, type = "delta", plot_type = style, test = sample_test, use_fdr = sample_fdr)
    } else {
      list(diff_stat = "mean", test = "none", top_n = top)
    }
    p <- draw("p", "ps_pathway_plot", data, c(contrast, opts, list(
      measure = if (startsWith(kind, "share")) "known_share" else "activity", palette = palette)))
  }
  stats <- if (sample_test != "none") attr(p, "ps_data", exact = TRUE)
  list(p = p, lines = lines, size = .ps_qb_plot_size(kind, p), statistics = stats)
}

#############################################
############## Resize and save ##############
#############################################

.ps_qb_resize_cm <- function(value) {
  cm <- suppressWarnings(as.numeric(strsplit(trimws(value), "[[:space:]]+")[[1L]]))
  if (length(cm) == 2L && all(is.finite(cm)) && all(cm >= 1 & cm <= 50)) cm
}

.ps_qb_resize_plot <- function(tr, read = readline) {
  device <- grDevices::dev.cur()
  mac <- missing(read) && .ps_qb_mac()
  tk <- missing(read) && !mac && .ps_qb_graphics_enabled() && .ps_qb_tk_up()
  prompt <- tr("resize_dialog")
  validate <- function(value) {
    if (is.null(.ps_qb_resize_cm(value))) tr("invalid_size")
  }
  repeat {
    answer <- if (mac) {
      .ps_qb_native(tr, "input", tr("resize_title"), "", prompt, optional = TRUE)
    } else if (tk) {
      tryCatch(.ps_qb_tk_split(tr, prompt, title = tr("resize_title"), allow_blank = TRUE,
                               validate = validate), error = function(e) NULL)
    }
    console <- is.null(answer)
    if (console) answer <- read(tr("resize_prompt"))
    answer <- trimws(answer)
    if (!length(answer)) return(NULL)
    if (!nzchar(answer)) break
    cm <- .ps_qb_resize_cm(answer)
    if (!is.null(cm)) break
    if (console) stop(tr("invalid_size"), call. = FALSE)
    prompt <- paste(tr("invalid_size"), tr("resize_dialog"), sep = "\n")
  }
  # Read the device only after the modal menu has closed.
  if (!nzchar(answer)) {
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

.ps_qb_save_single <- function(view, fit_rds, meta, sample_column, kind, tr, pptx = NULL) {
  folder <- .ps_qb_output_path(fit_rds, NULL, tr, prefix = paste0("PS_plot_", kind, "_"))
  if (!dir.create(folder)) stop(tr("output_save_failed", folder), call. = FALSE)
  csv <- file.path(folder, "metadata.csv")
  if (length(view$filter_note)) {
    writeLines(enc2utf8(view$filter_note), file.path(folder, "output_summary.txt"), useBytes = TRUE)
  }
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
  pdf_device <- .ps_qb_pdf_device(view$p)
  pdf_hint <- if (identical(pdf_device, grDevices::cairo_pdf)) {
    "grDevices::cairo_pdf"
  } else if (identical(pdf_device, grDevices::pdf)) {
    "grDevices::pdf"
  } else deparse1(pdf_device)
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
  slides <- !identical(pptx, FALSE)
  if (slides) {
    script <- c(script,
      sprintf('# export::graph2ppt(p, file = "new.pptx", width = %.12g, height = %.12g,',
              view$size[1], view$size[2]),
      '#                   margins = 0, vector.graphic = TRUE, upscale = FALSE, append = FALSE)')
  }
  writeLines(enc2utf8(script), file.path(folder, "replot.R"), useBytes = TRUE)
  for (ext in c("png", "pdf")) {
    file <- file.path(folder, paste0("plot.", ext))
    device <- if (ext == "pdf") pdf_device else ext
    .ps_qb_save_plot(view$p, file, view$size, device, tr)
  }
  if (slides && requireNamespace("export", quietly = TRUE)) {
    file <- file.path(folder, "plot.pptx")
    report <- function(text) .ps_qb_single_notice(tr, text)
    .ps_qb_attempt("plot.pptx", tr, report, .ps_qb_write_pptx(view$p, file, view$size), file)
  } else if (isTRUE(pptx)) {
    .ps_qb_single_notice(tr, tr("no_export"))
  } else if (slides) {
    .ps_qb_progress(tr("no_export"))
  }
  .ps_qb_progress(tr("plot_saved", cm[1], cm[2], folder))
}
