#########################################################
############## Language and file selection ##############
#########################################################

.ps_qb_language <- function(language, preferences = c(
    Sys.getenv(c("LANGUAGE", "LC_ALL", "LC_MESSAGES")),
    Sys.getlocale("LC_MESSAGES"), Sys.getenv("LANG"), Sys.getlocale("LC_CTYPE"))) {
  if (!is.character(language) || length(language) != 1L || is.na(language) ||
      !language %in% c("auto", "en", "zh")) {
    stop("language must be 'auto', 'en', or 'zh'.", call. = FALSE)
  }
  if (language != "auto") return(language)
  preferences <- trimws(preferences)
  preferences <- preferences[!is.na(preferences) & nzchar(preferences)]
  preferred <- sub(":.*$", "", c(preferences, "en")[[1L]])
  if (grepl("^(zh([_.@-]|$)|chinese)", preferred, ignore.case = TRUE)) "zh" else "en"
}

.ps_qb_text <- function(language) {
  column <- match(language, c("en", "zh"))
  function(key, ...) sprintf(.ps_qb_copy[[key]][[column]], ...)
}

.ps_qb_mac <- function() {
  interactive() && Sys.info()[["sysname"]] == "Darwin" &&
    .ps_qb_graphics_enabled() && !nzchar(Sys.getenv("SSH_CONNECTION")) &&
    file.access("/usr/bin/osascript", 1L) == 0L &&
    identical(file.info("/dev/console")$uname, Sys.info()[["effective_user"]])
}

.ps_qb_native <- function(tr, kind, title, ..., optional = FALSE) {
  script <- system.file("quick_bulk.js", package = "PathwaySpectra", mustWork = TRUE)
  input <- tempfile()
  on.exit(unlink(input))
  fields <- enc2utf8(c(kind, title, tr("ok"), tr("cancel"), ...))
  writeLines(vapply(fields, utils::URLencode, character(1), reserved = TRUE,
                    repeated = TRUE, USE.NAMES = FALSE), input, useBytes = TRUE)
  response <- processx::run("/usr/bin/osascript", c("-l", "JavaScript", script, input))$stdout
  response <- sub("[\r\n]+$", "", response)
  if (identical(response, "cancel")) {
    if (optional) return(character())
    stop(tr(if (kind == "file") "file_cancelled" else "cancelled"), call. = FALSE)
  }
  if (!startsWith(response, "ok:")) stop(tr("cancelled"), call. = FALSE)
  utils::URLdecode(substring(response, 4L))
}

.ps_qb_mac_checks <- function(tr, title, labels, defaults, count, locked = character(), note = "") {
  plots <- !is.null(names(defaults))
  flags <- function(x) paste(as.integer(x), collapse = "")
  value <- .ps_qb_native(tr, "checks", title, note, count, flags(defaults),
                         flags(seq_along(labels) %in% match(locked, names(labels))),
                         tr("select_all"), tr(if (plots) "recommended" else "clear_all"),
                         tr(if (plots) "need_plot" else "need_sample"),
                         flags(plots & defaults), labels)
  if (nchar(value) != length(labels) || grepl("[^01]", value)) stop(tr("cancelled"), call. = FALSE)
  stats::setNames(strsplit(value, "")[[1L]] == "1", names(defaults))
}

.ps_qb_choose_file <- function(tr, key) {
  title <- tr(key)
  message(title)
  if (.ps_qb_mac()) return(.ps_qb_native(tr, "file", title))
  path <- if (.ps_qb_graphics_enabled()) {
    tryCatch(
      if (.Platform$OS.type == "windows") {
        chooser <- getExportedValue("utils", "choose.files")
        chooser(caption = title, multi = FALSE)
      } else if (.ps_qb_tk_up()) {
        tcltk::tk_choose.files(caption = title, multi = FALSE)
      } else if (.Platform$GUI == "AQUA") {
        tryCatch(file.choose(), error = function(e) character())
      },
      error = function(e) NULL
    )
  } else NULL
  if (is.null(path)) path <- readline(tr("file_prompt"))
  if (!length(path) || !nzchar(path)) stop(tr("file_cancelled"), call. = FALSE)
  path
}

.ps_qb_graphics_enabled <- function(menu_graphics = getOption("menu.graphics", TRUE),
                                    gui = .Platform$GUI) {
  identical(gui, "RStudio") || isTRUE(menu_graphics)
}

.ps_qb_tk_up <- function() {
  isTRUE(capabilities("tcltk")) &&
    suppressWarnings(requireNamespace("tcltk", quietly = TRUE)) &&
    isTRUE(tcltk::.TkUp)
}

.ps_qb_prompt <- function(tr, text, retry = FALSE) {
  if (!interactive() || !.ps_qb_graphics_enabled()) return(FALSE)
  tryCatch({
    if (.ps_qb_mac()) {
      answer <- .ps_qb_native(tr, "confirm", "PathwaySpectra", text, optional = TRUE)
      return(identical(answer, "yes"))
    }
    if (!.ps_qb_tk_up()) return(FALSE)
    owner <- "."
    if (.Platform$OS.type == "windows") {
      # Keep the message above the preview without changing the shared Tk root.
      owner <- tcltk::tktoplevel()
      on.exit(try(tcltk::tkdestroy(owner), silent = TRUE))
      tcltk::tkwm.withdraw(owner)
      tcltk::tcl("wm", "attributes", owner, "-topmost", 1L)
    }
    answer <- tcltk::tkmessageBox(
      parent = owner, title = "PathwaySpectra", message = text,
      icon = if (retry) "warning" else "info", type = if (retry) "okcancel" else "ok"
    )
    identical(tcltk::tclvalue(answer), "ok")
  }, error = function(e) FALSE)
}

.ps_qb_select <- function(tr, key, choices, preselect = NULL, allow_cancel = FALSE) {
  title <- tr(key)
  if (!length(choices)) stop(tr("no_choices", title), call. = FALSE)
  message(title)
  choice <- if (.ps_qb_mac()) {
    index <- .ps_qb_native(tr, "choice", title, if (is.null(preselect)) 0L else match(preselect, choices, 0L),
                           choices, tr("selection_required"), optional = allow_cancel)
    choices[as.integer(index)]
  } else if (.ps_qb_graphics_enabled() && .ps_qb_tk_up()) {
    tryCatch(.ps_qb_tk_choice(tr, title, choices, preselect), error = function(e) NULL)
  } else NULL
  if (is.null(choice)) choice <- .ps_qb_console_choice(tr, choices, preselect)
  if (!length(choice) && !allow_cancel) stop(tr("cancelled"), call. = FALSE)
  choice
}

.ps_qb_tk_choice <- function(tr, title, choices, preselect) {
  dialog <- tcltk::tktoplevel()
  on.exit(try(tcltk::tkdestroy(dialog), silent = TRUE), add = TRUE)
  tcltk::tkwm.title(dialog, title)
  if (.Platform$OS.type == "windows") {
    # Reserve space for the window icon and caption buttons at the current DPI.
    caption <- as.integer(tcltk::tcl("font", "measure", "TkCaptionFont", title))
    controls <- as.numeric(tcltk::tkwinfo("fpixels", dialog, "2.1i"))
    tcltk::tkwm.minsize(dialog, ceiling(caption + controls), 1)
  }
  answer <- character()
  cancel <- function() tcltk::tkdestroy(dialog)
  accept <- function() {
    current <- as.integer(tcltk::tkcurselection(box))
    if (!length(current)) return(invisible(NULL))
    answer <<- choices[[current + 1L]]
    tcltk::tkdestroy(dialog)
  }

  header <- tcltk::ttklabel(dialog, text = title)
  body <- tcltk::ttkframe(dialog)
  buttons <- tcltk::ttkframe(dialog)
  tcltk::tkpack(header, anchor = "w", padx = 12, pady = 7)
  tcltk::tkpack(body, fill = "both", expand = TRUE, padx = 12)
  tcltk::tkpack(buttons, anchor = "e", padx = 12, pady = 8)
  scroll <- tcltk::ttkscrollbar(body, command = function(...) tcltk::tkyview(box, ...))
  box <- tcltk::tklistbox(body, selectmode = "browse", exportselection = FALSE,
                          height = max(3L, min(12L, length(choices))),
                          width = min(60L, max(32L, nchar(choices, type = "width"))),
                          yscrollcommand = function(...) tcltk::tkset(scroll, ...))
  tcltk::tkpack(scroll, side = "right", fill = "y")
  tcltk::tkpack(box, side = "left", fill = "both", expand = TRUE)
  do.call(tcltk::tkinsert, c(list(box, "end"), as.list(enc2utf8(choices))))

  ok_button <- tcltk::ttkbutton(buttons, text = tr("ok"), width = 8, command = accept)
  cancel_button <- tcltk::ttkbutton(buttons, text = tr("cancel"), width = 8, command = cancel)
  tcltk::tkpack(ok_button, cancel_button, side = "left", padx = 4)
  selected <- match(preselect, choices)
  if (length(selected) && !is.na(selected)) {
    tcltk::tkselection.set(box, selected - 1L)
    tcltk::tkactivate(box, selected - 1L)
    tcltk::tksee(box, selected - 1L)
  }
  tcltk::tkbind(box, "<Double-ButtonPress-1>", accept)
  .ps_qb_tk_wait(dialog, box, accept, cancel)
  answer
}

.ps_qb_console_choice <- function(tr, choices, preselect, read = readline) {
  cat(paste0(seq_along(choices), ". ", choices), sep = "\n")
  prompt <- if (is.null(preselect)) tr("choose_number") else tr("choose_number_default", preselect)
  repeat {
    answer <- trimws(read(prompt))
    if (!nzchar(answer)) return(if (is.null(preselect)) character() else preselect)
    if (answer == "0") return(character())
    if (grepl("^[0-9]+$", answer)) {
      index <- suppressWarnings(as.integer(answer))
      if (!is.na(index) && index %in% seq_along(choices)) return(choices[[index]])
    }
    message(tr("invalid_number"))
  }
}

.ps_qb_check_choice <- function(x, choices, name, tr) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !x %in% choices) {
    text <- .ps_qb_id_text(tr, "choice_invalid", choices, name)
    .ps_qb_stop_ids(text, errorCondition(text[[1L]], class = "ps_choice_error"))
  }
}

.ps_qb_select_value <- function(tr, key, values, preselect = NULL, allow_cancel = FALSE) {
  labels <- vapply(values, tr, character(1), USE.NAMES = FALSE)
  default <- if (is.null(preselect)) NULL else tr(preselect)
  selected <- .ps_qb_select(tr, key, labels, default, allow_cancel = allow_cancel)
  unname(values[match(selected, labels)])
}

################################################
############## Groups and samples ##############
################################################

.ps_qb_numeric_columns <- function(meta, columns) {
  numeric_column <- function(x) {
    x <- trimws(.ps_iu_as_id(x))
    x <- x[!is.na(x) & !x %in% c("", "NA")]
    length(x) > 0L && all(is.finite(suppressWarnings(as.numeric(x))))
  }
  columns[vapply(meta[columns], numeric_column, logical(1L))]
}

.ps_qb_group_request <- function(meta, sample_column, tr, derived_only = FALSE) {
  request <- list(group.by = NULL, gene = NULL, phenotype = NULL,
                  split_method = "tertiles", cutoff = NULL)
  columns <- setdiff(names(meta), sample_column)
  numeric_columns <- .ps_qb_numeric_columns(meta, columns)
  # Retrying a derived split must preserve the fit's original filtering design.
  sources <- c(if (!derived_only && length(columns)) "split_group", "split_gene",
               if (length(numeric_columns)) "split_phenotype")
  source <- sources[[1L]]
  if (length(sources) > 1L) {
    source <- .ps_qb_select_value(tr, "split_source", sources, source)
  }
  if (source == "split_group") {
    request$group.by <- .ps_qb_select(tr, "group_title", columns)
    return(request)
  }
  if (source == "split_gene") {
    request$gene <- .ps_qb_split_input(tr, "split_ids")
  } else {
    request$phenotype <- .ps_qb_select(tr, "split_column", numeric_columns)
  }

  n_genes <- length(request$gene)
  if (n_genes > 1L) {
    request$score_method <- .ps_qb_select_value(
      tr, "split_score", c("mean_z", "mean_expression"), "mean_z"
    )
  }
  methods <- c("tertiles", "median", "quartiles", "cutoff")
  if (n_genes == 1L) methods <- c(methods, "detected")
  request$split_method <- .ps_qb_select_value(tr, "split_method", methods, "tertiles")
  if (request$split_method != "cutoff") return(request)

  key <- if (n_genes == 0L) {
    "split_value"
  } else if (n_genes == 1L) {
    "split_log_value"
  } else {
    paste0("split_", request$score_method, "_value")
  }
  request$cutoff <- .ps_qb_split_input(tr, key)
  request
}

.ps_qb_split_input <- function(tr, key, read = readline) {
  prompt <- tr(key)
  title <- tr(if (key == "split_ids") "enter_gene" else "enter_cutoff")
  repeat {
    value <- if (.ps_qb_mac()) {
      .ps_qb_native(tr, "input", title, "", prompt)
    } else if (.ps_qb_graphics_enabled() && .ps_qb_tk_up()) {
      tryCatch(.ps_qb_tk_split(tr, prompt, title = title), error = function(e) NULL)
    } else NULL
    console <- is.null(value)
    if (console) {
      message(prompt)
      value <- read(tr("split_prompt"))
    }
    value <- trimws(value)
    if (!length(value)) stop(tr("cancelled"), call. = FALSE)
    if (!nzchar(value)) {
      if (console) stop(tr("cancelled"), call. = FALSE)
      prompt <- paste(tr("split_required"), tr(key), sep = "\n")
      next
    }
    if (key == "split_ids") {
      ids <- tryCatch(.ps_gb_genes(value), error = function(e) NULL)
      if (length(ids)) return(ids)
      prompt <- paste(tr("split_bad_ids"), tr(key), sep = "\n")
    } else {
      number <- suppressWarnings(as.numeric(value))
      if (is.finite(number)) return(number)
      prompt <- paste(tr("split_bad_value"), tr(key), sep = "\n")
    }
  }
}

.ps_qb_confirm_split <- function(tr, description) {
  accepted <- if (.ps_qb_mac()) {
    .ps_qb_native(tr, "confirm", tr("split_confirm"), description) == "yes"
  } else if (.ps_qb_graphics_enabled() && .ps_qb_tk_up()) {
    tryCatch(.ps_qb_tk_split(tr, description, confirm = TRUE), error = function(e) NULL)
  } else NULL
  if (is.null(accepted)) {
    message(description)
    accepted <- .ps_qb_select_value(tr, "split_confirm", c("yes", "no")) == "yes"
  }
  if (!isTRUE(accepted)) stop(tr("cancelled"), call. = FALSE)
  invisible(TRUE)
}

.ps_qb_tk_split <- function(tr, prompt, confirm = FALSE, title = tr("enter_gene"),
                            allow_blank = FALSE, validate = NULL) {
  window <- tcltk::tktoplevel()
  on.exit(try(tcltk::tkdestroy(window), silent = TRUE))
  tcltk::tkwm.title(window, if (confirm) tr("split_confirm") else title)
  if (confirm) tcltk::tkwm.minsize(window, 360, 1)
  answer <- if (confirm) FALSE else character()
  cancel <- function() tcltk::tkdestroy(window)
  accept <- function() {
    if (!confirm) {
      input <- tcltk::tclvalue(value)
      problem <- if (!nzchar(trimws(input))) {
        input <- ""
        if (!allow_blank) tr("split_required")
      } else if (!is.null(validate)) validate(input)
      if (!is.null(problem)) {
        tcltk::tkconfigure(label, text = paste(prompt, problem, sep = "\n"))
        tcltk::tkfocus(entry)
        return(invisible(NULL))
      }
    }
    answer <<- if (confirm) TRUE else input
    tcltk::tkdestroy(window)
  }
  label <- tcltk::ttklabel(window, text = prompt, wraplength = 520, justify = "left")
  tcltk::tkpack(label, anchor = "w", padx = 12, pady = 10)
  if (!confirm) {
    value <- tcltk::tclVar("")
    entry <- tcltk::ttkentry(window, width = 48, textvariable = value)
    tcltk::tkpack(entry, fill = "x", padx = 12)
  }
  bar <- tcltk::ttkframe(window)
  tcltk::tkpack(bar, anchor = "e", padx = 8, pady = 8)
  ok <- tcltk::ttkbutton(bar, text = tr("ok"), command = accept)
  back <- tcltk::ttkbutton(bar, text = tr("cancel"), command = cancel)
  tcltk::tkpack(ok, back, side = "left", padx = 4)
  .ps_qb_tk_wait(window, if (confirm) ok else entry, accept, cancel)
  answer
}

.ps_qb_fit_samples <- function(meta, group.by, tr, excluded = character()) {
  ids <- rownames(meta)
  defaults <- !ids %in% excluded
  labels <- if (is.null(group.by)) ids else paste(ids, meta[[group.by]], sep = "    ")
  selected <- if (.ps_qb_mac()) {
    .ps_qb_mac_checks(tr, tr("sample_selection"), labels, defaults, length(ids))
  } else if (.ps_qb_graphics_enabled() && .ps_qb_tk_up()) {
    tryCatch(.ps_qb_tk_samples(labels, tr, defaults),
             error = function(e) .ps_qb_console_samples(labels, tr, defaults = defaults))
  } else .ps_qb_console_samples(labels, tr, defaults = defaults)
  if (is.null(selected)) stop(tr("cancelled"), call. = FALSE)
  ids[selected]
}

.ps_qb_console_samples <- function(labels, tr, read = readline,
                                   defaults = rep(TRUE, length(labels))) {
  message(tr("sample_selection"))
  cat(paste0(seq_along(labels), ". ", labels), sep = "\n")
  prompt <- tr("exclude_prompt")
  if (!all(defaults)) {
    message(tr("excluded", paste(which(!defaults), collapse = ", ")))
    prompt <- tr("exclude_again")
  }
  repeat {
    answer <- trimws(read(prompt))
    if (answer == "0") return(NULL)
    if (tolower(answer) == "all") return(rep(TRUE, length(labels)))
    if (!nzchar(answer)) {
      if (any(defaults)) return(defaults)
      message(tr("need_sample"))
      next
    }
    exclude <- strsplit(answer, "[,[:space:]\u3001\uff0c]+")[[1L]]
    if (!length(exclude) || !all(exclude %in% seq_along(labels))) {
      message(tr("invalid_number"))
      next
    }
    keep <- !seq_along(labels) %in% exclude
    if (any(keep)) return(keep)
    message(tr("need_sample"))
  }
}

.ps_qb_tk_samples <- function(labels, tr, defaults) {
  window <- tcltk::tktoplevel()
  on.exit(try(tcltk::tkdestroy(window), silent = TRUE))
  tcltk::tkwm.withdraw(window)
  tcltk::tkwm.title(window, tr("sample_selection"))
  values <- lapply(ifelse(defaults, "1", "0"), tcltk::tclVar)
  answer <- NULL
  cancel <- function() tcltk::tkdestroy(window)
  accept <- function() {
    keep <- vapply(values, tcltk::tclvalue, character(1L)) == "1"
    if (!any(keep)) {
      tcltk::tkmessageBox(parent = window, message = tr("need_sample"), type = "ok")
      return(invisible(NULL))
    }
    answer <<- keep
    tcltk::tkdestroy(window)
  }
  set_all <- function(value) {
    for (v in values) tcltk::tclvalue(v) <- value
  }

  bar <- tcltk::ttkframe(window)
  tcltk::tkpack(bar, side = "bottom", pady = 8)
  button <- function(key, action) tcltk::ttkbutton(bar, text = tr(key), command = action)
  tcltk::tkgrid(button("select_all", function() set_all("1")),
                button("clear_all", function() set_all("0")),
                button("ok", accept), button("cancel", cancel), padx = 4)
  # Keep scrolling inside Tk so redraws do not call back into R.
  scroll <- tcltk::ttkscrollbar(window)
  canvas <- tcltk::tkcanvas(window, highlightthickness = 0,
                            yscrollcommand = paste(scroll$ID, "set"))
  tcltk::tkconfigure(scroll, command = paste(canvas$ID, "yview"))
  tcltk::tkpack(scroll, side = "right", fill = "y")
  tcltk::tkpack(canvas, fill = "both", expand = TRUE)
  frame <- tcltk::ttkframe(canvas)
  tcltk::tkcreate(canvas, "window", 0, 0, anchor = "nw", window = frame)
  for (i in seq_along(labels)) {
    box <- tcltk::ttkcheckbutton(frame, text = labels[i], variable = values[[i]])
    tcltk::tkpack(box, anchor = "w", padx = 8, pady = 2)
    if (i == 1L) first <- box
  }
  tcltk::tcl("update", "idletasks")
  width <- as.integer(tcltk::tkwinfo("reqwidth", frame))
  height <- as.integer(tcltk::tkwinfo("reqheight", frame))
  tcltk::tkconfigure(canvas, width = max(380L, width), height = min(380L, height),
                     scrollregion = paste(0, 0, width, height))
  wheel <- paste(canvas$ID, "yview scroll [expr {(%D < 0) - (%D > 0)}] units")
  tcltk::tkbind(window, "<MouseWheel>", wheel)
  .ps_qb_tk_wait(window, first, accept, cancel)
  answer
}

.ps_qb_tk_wait <- function(window, first, accept, cancel) {
  tcltk::tkwm.protocol(window, "WM_DELETE_WINDOW", cancel)
  tcltk::tkbind(window, "<Escape>", cancel)
  tcltk::tkbind(window, "<Return>", accept)
  tcltk::tkwm.deiconify(window)
  tcltk::tcl("update", "idletasks")
  if (tcltk::tclvalue(tcltk::tkwinfo("viewable", window)) == "0") {
    tcltk::tkwait.visibility(window)
  }
  tcltk::tkgrab.set(window)
  tcltk::tkfocus(first)
  tcltk::tkwait.window(window)
}

############################################
############## Plot selection ##############
############################################

# Keep the same option order in both interfaces.
.ps_qb_choices <- function(language) {
  zh <- language == "zh"
  labels <- if (zh) c(
    basic = "\u57fa\u7840\u4e09\u56fe\uff08Activity \u5dee\u5f02\u3001\u5206\u5e03\u548c\u57fa\u56e0\uff09",
    quadrants = "\u5360\u6bd4\u4e0e\u8d85\u989d\u56de\u62a5\u56db\u8c61\u9650\uff08\u03b1\uff09",
    observed = "\u5360\u6bd4\u4e0e\u6d3b\u6027\u56db\u8c61\u9650\uff08\u03b4\uff09",
    cc = "\u5355\u6761\u901a\u8def CC\uff08\u57fa\u56e0\u3001\u6837\u672c\u548c\u8865\u507f\uff0c\u9700\u53e6\u7b97\uff09",
    cc_rank = "\u6bd4\u8f83\u591a\u6761\u901a\u8def\u7684\u6761\u4ef6\u4ee3\u4ef7\uff08CC\uff09",
    share = "\u5df2\u77e5\u901a\u8def Share \u5dee\u5f02\u548c\u5355\u6761\u901a\u8def\u5206\u5e03",
    genes = "\u901a\u8def\u5185\u57fa\u56e0\u5dee\u5f02\u6392\u884c",
    composition = "\u901a\u8def\u7ec4\u6210",
    unknown = "\u672a\u77e5\u6210\u5206",
    gsea = "\u7528 GSEA \u6ce8\u91ca Unknown \u6a21\u5757\uff08\u9700 fgsea\uff09",
    phenotype = "\u901a\u8def\u4e0e\u5206\u7ec4\u7684\u5173\u8054",
    stack = "Share \u5806\u53e0\u56fe",
    ledger = "Share \u5206\u7ec4\u6761\u5f62\u56fe",
    dumbbell = "Share \u54d1\u94c3\u56fe",
    correlation = "\u901a\u8def\u76f8\u5173\u6027\u70ed\u56fe\uff08\u56fe\u793a\u524d 8 \u6761\uff0c\u8868\u683c\u4fdd\u7559\u5168\u90e8\u901a\u8def\u5bf9\uff09",
    ecdf = "\u5168\u90e8\u6709\u6548\u901a\u8def\u5bf9\u7684\u7edd\u5bf9\u76f8\u5173\u7cfb\u6570\u7d2f\u79ef\u5206\u5e03"
  ) else c(
    basic = "Activity differences, distribution and genes",
    quadrants = "Share and excess return quadrants (\u03b1)",
    observed = "Share and Activity quadrants (\u03b4)",
    cc = "One pathway: genes, samples and compensation (extra fit)",
    cc_rank = "Compare pathways by condition cost (CC)",
    share = "Known Share differences and pathway distribution",
    genes = "Rank gene differences in one pathway",
    composition = "Composition",
    unknown = "Unknown components",
    gsea = "GSEA for Unknown modules (requires fgsea)",
    phenotype = "Pathway associations with group",
    stack = "Share: stacked bars",
    ledger = "Share: grouped bars",
    dumbbell = "Share: dumbbell",
    correlation = "Correlation heatmap (top 8 pathways, all pairs in CSV)",
    ecdf = "Cumulative distribution of absolute correlations for all valid pairs"
  )
  labels
}

.ps_qb_recommended <- function(n_samples, n_known = 0L, guided = TRUE) {
  plots <- "basic"
  if (guided) plots <- c(plots, if (n_samples < 10L) "observed" else "quadrants")
  if (.ps_pcom_default_display(n_known) == "ledger") plots <- c(plots, "ledger")
  plots
}

.ps_qb_groups <- function(language) {
  groups <- list(c(1, 2, 3, 6), c(4, 5, 7), 8:11, 12:16)
  names(groups) <- if (language == "zh") {
    c("\u4e24\u7ec4\u6bd4\u8f83", "\u57fa\u56e0\u4e0e\u6761\u4ef6\u4ee3\u4ef7 (CC)", "\u7ec4\u6210\u4e0e\u672a\u77e5\u6210\u5206", "\u66f4\u591a\u56fe\u5f62")
  } else {
    c("Compare groups", "Genes and condition cost (CC)", "Composition and Unknowns", "More plots")
  }
  groups
}

.ps_qb_validate_plots <- function(plots, keys, tr) {
  if (identical(plots, "all")) return(keys)
  if (!is.character(plots) || !length(plots) || any(!plots %in% keys)) {
    stop(tr("choice_invalid", "plots", paste(c(keys, "all"), collapse = ", ")), call. = FALSE)
  }
  unique(unname(plots))
}

.ps_qb_tk_plots <- function(labels, groups, settings, defaults, locked, note, tr) {
  window <- tcltk::tktoplevel()
  on.exit(try(tcltk::tkdestroy(window), silent = TRUE))
  tcltk::tkwm.title(window, tr("plots_title"))
  answer <- NULL
  cancel <- function() tcltk::tkdestroy(window)
  values <- lapply(defaults, function(x) tcltk::tclVar(if (x) "1" else "0"))
  current <- function() vapply(values, tcltk::tclvalue, character(1L)) == "1"
  accept <- function() {
    if (!any(current()[names(labels)])) {
      tcltk::tkmessageBox(parent = window, message = tr("need_plot"), type = "ok")
      return(invisible(NULL))
    }
    answer <<- current()
    tcltk::tkdestroy(window)
  }
  check <- function(frame, key, label) {
    box <- tcltk::ttkcheckbutton(frame, text = label, variable = values[[key]])
    if (key %in% locked) tcltk::tkconfigure(box, state = "disabled")
    tcltk::tkgrid(box, sticky = "w", padx = 6, pady = 2)
    box
  }
  for (i in seq_along(groups)) {
    frame <- tcltk::ttklabelframe(window, text = names(groups)[i])
    tcltk::tkgrid(frame, row = (i - 1L) %/% 2L, column = (i - 1L) %% 2L,
                  sticky = "nsew", padx = 6, pady = 4)
    for (j in groups[[i]]) {
      box <- check(frame, names(labels)[j], labels[[j]])
      if (j == 1L) first <- box
    }
  }
  choices <- tcltk::ttkframe(window)
  tcltk::tkgrid(choices, columnspan = 2, sticky = "w", padx = 6)
  for (key in names(settings)) check(choices, key, settings[[key]])
  if (nzchar(note)) {
    tcltk::tkgrid(tcltk::ttklabel(choices, text = note), sticky = "w", padx = 6)
  }
  set_plots <- function(keys) {
    for (key in names(labels)) {
      tcltk::tclvalue(values[[key]]) <- if (key %in% keys) "1" else "0"
    }
  }
  bar <- tcltk::ttkframe(window)
  tcltk::tkgrid(bar, columnspan = 2, sticky = "e", padx = 8, pady = 8)
  button <- function(key, action) tcltk::ttkbutton(bar, text = tr(key), command = action)
  tcltk::tkgrid(
    button("select_all", function() set_plots(names(labels))),
    button("recommended", function() set_plots(names(labels)[defaults[names(labels)]])),
    button("ok", accept), button("cancel", cancel), padx = 4
  )
  .ps_qb_tk_wait(window, first, accept, cancel)
  answer
}

.ps_qb_console_plots <- function(labels, groups, settings, defaults, locked, note, tr,
                                  read = readline) {
  message(tr("plots_title"))
  for (i in seq_along(groups)) {
    message(names(groups)[i])
    for (j in groups[[i]]) message(sprintf("  %2d  %s", j, labels[[j]]))
  }
  if (nzchar(note)) message(note)
  if ("pptx" %in% locked && "pptx" %in% names(settings)) message(settings[["pptx"]])
  recommended <- paste(which(defaults[names(labels)]), collapse = ", ")
  repeat {
    answer <- trimws(read(tr("plot_prompt", recommended)))
    if (answer == "0") return(NULL)
    if (answer == "") break
    ids <- if (tolower(answer) == "all") seq_along(labels) else {
      strsplit(answer, "[,[:space:]\u3001\uff0c]+")[[1L]]
    }
    if (length(ids) && all(ids %in% seq_along(labels))) {
      defaults[names(labels)] <- seq_along(labels) %in% ids
      break
    }
    message(tr("invalid_number"))
  }
  for (key in setdiff(names(settings), locked)) {
    if (key == "pick" && !.ps_qb_uses_target(names(defaults)[defaults])) next
    selected <- if (defaults[[key]]) "yes" else "no"
    message(settings[[key]])
    value <- .ps_qb_console_choice(tr, c(tr("no"), tr("yes")), tr(selected), read)
    if (!length(value)) return(NULL)
    defaults[[key]] <- value == tr("yes")
  }
  defaults
}

.ps_qb_uses_target <- function(plots) {
  any(plots %in% c("basic", "quadrants", "observed", "cc", "share", "genes"))
}

.ps_qb_check_pptx <- function(pptx, tr) {
  if (!is.null(pptx) && (!is.logical(pptx) || length(pptx) != 1L || is.na(pptx))) {
    stop(tr("choice_invalid", "pptx", "TRUE, FALSE"), call. = FALSE)
  }
}

.ps_qb_plot_options <- function(plots, pathway, pptx, use_dialogs, paired, language, tr,
                                n_samples = Inf, n_known = 0L) {
  labels <- .ps_qb_choices(language)
  keys <- names(labels)
  .ps_qb_check_pptx(pptx, tr)
  available <- !identical(pptx, FALSE) && if (use_dialogs && is.null(plots)) {
    nzchar(system.file(package = "export"))
  } else {
    requireNamespace("export", quietly = TRUE)
  }
  if (!use_dialogs || !is.null(plots)) {
    if (is.null(plots)) plots <- .ps_qb_recommended(n_samples, n_known, guided = FALSE)
    return(list(plots = .ps_qb_validate_plots(plots, keys, tr),
                pptx = if (is.null(pptx)) available else pptx, pick = FALSE))
  }
  groups <- .ps_qb_groups(language)
  settings <- c(pick = tr("pick_pathway"), pptx = tr("save_pptx"))
  if (!available) settings["pptx"] <- tr("no_export")
  if (!is.null(pathway)) settings <- settings[names(settings) != "pick"]
  if (!is.null(pptx)) settings <- settings[names(settings) != "pptx"]
  defaults <- c(stats::setNames(keys %in% .ps_qb_recommended(n_samples, n_known), keys),
                pick = FALSE, pptx = available)
  locked <- if (!available) "pptx"
  note <- paste(c(if (n_samples < 10L) tr("small_sample", n_samples),
                  if (paired) tr("pair_plots")), collapse = "\n")
  choose <- function(fun) fun(labels, groups, settings, defaults, locked, note, tr)
  selected <- if (.ps_qb_mac()) {
    items <- c(labels, settings)
    defaults[names(items)] <- .ps_qb_mac_checks(
      tr, tr("plots_title"), items, defaults[names(items)], length(labels), locked, note
    )
    defaults
  } else if (.ps_qb_graphics_enabled() && .ps_qb_tk_up()) {
    tryCatch(choose(.ps_qb_tk_plots), error = function(e) choose(.ps_qb_console_plots))
  } else choose(.ps_qb_console_plots)
  if (is.null(selected)) stop(tr("cancelled"), call. = FALSE)
  plots <- keys[selected[keys]]
  list(plots = plots, pptx = if (is.null(pptx)) selected[["pptx"]] else pptx,
       pick = selected[["pick"]] && .ps_qb_uses_target(plots))
}

.ps_qb_pick_gsea <- function(ids, ranks, tr, allow_cancel) {
  if (length(ids) == 1L) return(ids)
  labels <- ids
  cc_rank <- ranks$cc_rank[match(ids, ranks$pathway)]
  ranked <- which(!is.na(cc_rank))
  labels[ranked] <- sprintf("%s  [CC #%d]", ids[ranked], cc_rank[ranked])
  labels[1L] <- paste(labels[1L], tr("gsea_default"))
  labels <- append(labels, tr("gsea_all", length(ids)), after = 1L)
  chosen <- .ps_qb_select(tr, "gsea_title", labels, labels[1L], allow_cancel)
  append(ids, "all", after = 1L)[match(chosen, labels)]
}

.ps_qb_pick_gsea_sets <- function(tr, allow_cancel) {
  .ps_qb_select_value(tr, "gsea_sets_title", c("fitted", "go:bp"), "fitted", allow_cancel)
}

####################################################
############## Condition cost ranking ##############
####################################################

.ps_qb_cc_options <- function(cc_rank_top_n, cc_rank_prefilter, language, tr) {
  title <- .ps_qb_choices(language)[["cc_rank"]]
  if (.ps_qb_mac()) {
    filter <- .ps_qb_mac_cc(tr, title, "cc_console_filter",
                            if (is.null(cc_rank_prefilter)) tr("cc_all") else cc_rank_prefilter)
    top <- .ps_qb_mac_cc(tr, title, "cc_show", cc_rank_top_n)
    return(list(top_n = top, prefilter = filter))
  }
  if (.ps_qb_graphics_enabled() && .ps_qb_tk_up()) {
    result <- tryCatch(
      .ps_qb_tk_cc(title, cc_rank_top_n, cc_rank_prefilter, tr),
      error = function(e) NULL
    )
    if (identical(result, FALSE)) stop(tr("cancelled"), call. = FALSE)
    if (!is.null(result)) return(result)
  }
  message(title, "\n", tr("cc_scope"))
  filter <- .ps_qb_console_cc(tr("cc_console_filter"), cc_rank_prefilter, tr, allow_all = TRUE)
  top <- .ps_qb_console_cc(tr("cc_show"), cc_rank_top_n, tr)
  list(top_n = top, prefilter = filter)
}

.ps_qb_mac_cc <- function(tr, title, key, default) {
  prompt <- tr(key)
  repeat {
    value <- trimws(.ps_qb_native(
      tr, "input", title, default, paste(tr("cc_scope"), prompt, sep = "\n")
    ))
    if (key == "cc_console_filter" && tolower(value) %in% .ps_qb_copy$cc_all) return(NULL)
    number <- .ps_qb_cc_number(value)
    if (!is.na(number)) return(number)
    prompt <- paste(tr(key), tr("cc_invalid"), sep = "\n")
  }
}

.ps_qb_cc_number <- function(value) {
  value <- trimws(value)
  if (!grepl("^[0-9]+$", value)) return(NA_integer_)
  n <- suppressWarnings(as.integer(value))
  if (is.na(n) || n < 1L) NA_integer_ else n
}

.ps_qb_console_cc <- function(label, default, tr, allow_all = FALSE, read = readline) {
  hint <- if (is.null(default)) tr("cc_all") else default
  repeat {
    value <- trimws(read(tr("cc_prompt", label, hint)))
    if (value == "") return(default)
    if (value == "0") stop(tr("cancelled"), call. = FALSE)
    if (allow_all && tolower(value) %in% c("all", "\u5168\u90e8")) return(NULL)
    n <- .ps_qb_cc_number(value)
    if (!is.na(n)) return(n)
    message(tr("cc_invalid"))
  }
}

.ps_qb_tk_cc <- function(title, top_n, prefilter, tr) {
  window <- tcltk::tktoplevel()
  on.exit(try(tcltk::tkdestroy(window), silent = TRUE))
  tcltk::tkwm.title(window, title)
  answer <- FALSE
  cancel <- function() tcltk::tkdestroy(window)
  enabled <- tcltk::tclVar(if (is.null(prefilter)) "0" else "1")
  limit <- tcltk::tclVar(if (is.null(prefilter)) "" else as.character(prefilter))
  shown <- tcltk::tclVar(as.character(top_n))
  screening <- function() tcltk::tclvalue(enabled) == "1"

  body <- tcltk::ttkframe(window, padding = 12)
  tcltk::tkpack(body)
  tcltk::tkgrid(tcltk::ttklabel(body, text = tr("cc_scope")), columnspan = 2, sticky = "w", pady = 4)
  candidates <- tcltk::ttkentry(body, width = 7, textvariable = limit)
  toggle <- function() {
    tcltk::tkconfigure(candidates, state = if (screening()) "normal" else "disabled")
    if (screening()) tcltk::tkfocus(candidates)
  }
  check <- tcltk::ttkcheckbutton(body, text = tr("cc_filter"), variable = enabled, command = toggle)
  tcltk::tkgrid(check, candidates, sticky = "w", pady = 4)
  toggle()
  display <- tcltk::ttkentry(body, width = 7, textvariable = shown)
  tcltk::tkgrid(tcltk::ttklabel(body, text = tr("cc_show")), display, sticky = "w", pady = 4)
  warning <- tcltk::ttklabel(body, text = "", foreground = "#A01D24")
  tcltk::tkgrid(warning, columnspan = 2, sticky = "w")

  accept <- function() {
    n <- .ps_qb_cc_number(tcltk::tclvalue(shown))
    k <- if (screening()) .ps_qb_cc_number(tcltk::tclvalue(limit))
    if (anyNA(k) || is.na(n)) {
      tcltk::tkconfigure(warning, text = tr("cc_invalid"))
      tcltk::tkfocus(if (anyNA(k)) candidates else display)
      return(invisible(NULL))
    }
    answer <<- list(top_n = n, prefilter = k)
    tcltk::tkdestroy(window)
  }
  bar <- tcltk::ttkframe(body)
  tcltk::tkgrid(bar, columnspan = 2, sticky = "e")
  tcltk::tkgrid(tcltk::ttkbutton(bar, text = tr("ok"), command = accept),
                tcltk::ttkbutton(bar, text = tr("cancel"), command = cancel), padx = 4)
  .ps_qb_tk_wait(window, display, accept, cancel)
  answer
}

###########################################################
############## Sample IDs and test selection ##############
###########################################################

.ps_qb_identity_note <- function(tr, reason, paired = FALSE) {
  if (!paired) return(tr("check_identity", sub("^(missing|repeated)_", "", reason)))
  if (endsWith(reason, "_maps_to_multiple_pairs")) {
    return(tr("pair_conflict", sub("_maps_to_multiple_pairs$", "", reason)))
  }
  if (startsWith(reason, "missing_") &&
      !reason %in% c("missing_pair_identity", "missing_group", "missing_recorded_identity")) {
    return(tr("pair_missing_id", sub("^missing_", "", reason)))
  }
  stop(tr("pair_check_failed", reason), call. = FALSE)
}

# Both plotting modes offer the same tests for the selected two groups.
.ps_qb_sample_test <- function(tr, paired, fit, metadata, test = "none", fdr = FALSE,
                               ask = TRUE, allow_cancel = FALSE, report = message,
                               contrast = NULL) {
  none <- list(test = "none", fdr = FALSE)
  if (!ask && test == "none") return(none)
  descriptive <- function(reason) {
    report(reason)
    if (ask) .ps_qb_prompt(tr, reason)
    none
  }
  if (paired && nrow(metadata) < 6L) return(descriptive(tr("two_pairs")))
  units <- .ps_iu_check_inference_units(
    fit, metadata, contrast$group.by, contrast$group.2, contrast$group.1, contrast$paired_by
  )
  if (!units$eligible) return(descriptive(.ps_qb_identity_note(tr, units$reason, paired)))
  if (!ask) return(list(test = test, fdr = fdr))
  methods <- if (paired) {
    c(tr("signed_rank"), tr("paired_t"), tr("paired_limma"))
  } else {
    c(tr("rank_sum"), tr("welch_t"), "limma")
  }
  tests <- c("none", rep(c("wilcoxon", "welch_t", "limma"), each = 2L))
  adjust <- c(FALSE, rep(c(FALSE, TRUE), 3L))
  labels <- c(tr("no_test"), paste(rep(methods, each = 2L), c("P", "BH q"), sep = " - "))
  default <- labels[tests == test & adjust == (test != "none" && fdr)]
  selected <- .ps_qb_select(tr, "sample_test_title", labels, default, allow_cancel = allow_cancel)
  if (!length(selected)) return(NULL)
  i <- match(selected, labels)
  list(test = tests[i], fdr = adjust[i], chosen = TRUE)
}

##########################################################
############## English and Chinese messages ##############
##########################################################

.ps_qb_copy <- list(
  ambiguous_na = c(
    'Cannot distinguish missing values from "NA" labels. Check the quotes in the sample table.',
    '\u65e0\u6cd5\u533a\u5206\u7f3a\u5931\u503c\u548c "NA" \u6807\u7b7e\u3002\u8bf7\u68c0\u67e5\u6837\u672c\u8868\u4e2d\u7684\u5f15\u53f7\u3002'
  ),
  gsea_install = c("Install fgsea to annotate Unknown modules.",
                   "\u8bf7\u5b89\u88c5 fgsea \u540e\u518d\u4e3a Unknown \u6a21\u5757\u505a GSEA \u6ce8\u91ca\u3002"),
  gsea_sets = c("GSEA skipped because the fitted gene sets are unavailable.",
                "\u62df\u5408\u5bf9\u8c61\u672a\u4fdd\u5b58\u57fa\u56e0\u96c6\uff0c\u5df2\u8df3\u8fc7 GSEA\u3002"),
  gsea_loading = c("GSEA ranks genes by NMF loading in %s. It does not compare groups.",
                   "GSEA \u6309 %s \u7684 NMF \u8f7d\u8377\u6392\u5e8f\uff0c\u4e0d\u6bd4\u8f83\u4e24\u7ec4\u3002"),
  gsea_overlap = c("No gene set met the overlap size limits.",
                   "\u6ca1\u6709\u57fa\u56e0\u96c6\u6ee1\u8db3\u91cd\u53e0\u57fa\u56e0\u6570\u8981\u6c42\u3002"),
  gsea_title = c("Which Unknown modules should be annotated?", "\u8981\u6ce8\u91ca\u54ea\u4e9b Unknown \u6a21\u5757\uff1f"),
  gsea_all = c("All Unknown modules (%d)", "\u5168\u90e8 Unknown \u6a21\u5757\uff08%d \u4e2a\uff09"),
  gsea_sets_title = c("Which gene sets should GSEA use?", "\u7528\u54ea\u5957\u57fa\u56e0\u96c6\u505a GSEA\uff1f"),
  fitted = c("Gene sets used in the fit (default)", "\u672c\u6b21\u62df\u5408\u7528\u7684\u57fa\u56e0\u96c6\uff08\u9ed8\u8ba4\uff09"),
  "go:bp" = c("GO Biological Process (first use may need internet access)",
              "GO \u751f\u7269\u8fc7\u7a0b\uff08GO BP\uff0c\u9996\u6b21\u4f7f\u7528\u53ef\u80fd\u9700\u8981\u8054\u7f51\uff09"),
  gsea_batch = c(
    paste("GSEA ranks genes by NMF loading in each module. It does not compare groups.",
          "In unknown_gsea_summary.csv, significant = 0 means no evaluable gene set had FDR < 0.05.",
          "NA means the count is unavailable. Check status for the reason."),
    paste0("GSEA \u6309\u5404\u6a21\u5757\u7684 NMF \u8f7d\u8377\u6392\u5e8f\uff0c\u4e0d\u6bd4\u8f83\u4e24\u7ec4\u3002",
           "\u5728 unknown_gsea_summary.csv \u4e2d\uff0csignificant = 0 \u8868\u793a\u53ef\u8bc4\u4f30\u7684\u57fa\u56e0\u96c6\u4e2d\u6ca1\u6709\u4e00\u9879\u8fbe\u5230 FDR < 0.05\u3002",
           "NA \u8868\u793a\u65e0\u6cd5\u7edf\u8ba1\u663e\u8457\u9879\u6570\uff0c\u539f\u56e0\u89c1 status\u3002")
  ),
  gsea_no_fdr = c("No gene set has both a finite NES and a finite FDR.",
                  "\u6ca1\u6709\u57fa\u56e0\u96c6\u540c\u65f6\u5177\u5907\u6709\u6548\u7684 NES \u548c FDR\u3002"),
  gsea_plot_failed = c("The GSEA table is available, but the plot failed. %s",
                       "GSEA \u660e\u7ec6\u8868\u53ef\u7528\uff0c\u7ed8\u56fe\u5931\u8d25\u3002%s"),
  gsea_invalid_id = c("Invalid Unknown module ID.", "Unknown \u6a21\u5757\u7f16\u53f7\u65e0\u6548\u3002"),
  gsea_progress = c("Annotating %s (%d/%d)", "\u6b63\u5728\u6ce8\u91ca %s\uff08%d/%d\uff09"),
  gsea_go_error = c("Could not load GO BP. Check your connection and msigdbr, or select the fitted gene sets.",
                    "\u672a\u80fd\u8bfb\u53d6 GO BP\u3002\u8bf7\u68c0\u67e5\u7f51\u7edc\u548c msigdbr\uff0c\u6216\u6539\u9009\u62df\u5408\u65f6\u7684\u57fa\u56e0\u96c6\u3002"),
  gsea_species = c("Choose the species in ps_gsea() to use GO BP with this fit.",
                   "\u8be5\u62df\u5408\u672a\u8bb0\u5f55\u7269\u79cd\uff0c\u8bf7\u7528 ps_gsea() \u6307\u5b9a\u7269\u79cd\u540e\u518d\u505a GO BP\u3002"),
  gsea_default = c("(highest mean Activity, default)", "\uff08\u5e73\u5747 Activity \u6700\u9ad8\uff0c\u9ed8\u8ba4\uff09"),
  gsea_none = c("No retained Unknown module is available for GSEA.",
                "\u6ca1\u6709\u53ef\u7528\u4e8e GSEA \u7684 Unknown \u6a21\u5757\u3002"),
  cc_scope_title = c("Which programs should be ranked?", "\u54ea\u4e9b\u7a0b\u5e8f\u53c2\u4e0e\u6392\u540d\uff1f"),
  known = c("Known pathways only (default)", "\u4ec5\u5df2\u77e5\u901a\u8def\uff08\u9ed8\u8ba4\uff09"),
  known_unknown = c("Known pathways and Unknown modules", "\u5df2\u77e5\u901a\u8def\u548c Unknown \u6a21\u5757"),
  cc_scope = c(
    "The CSV lists all programs in this scope, including those without a rank.",
    "CSV \u4fdd\u7559\u6240\u9009\u8303\u56f4\u5185\u7684\u6240\u6709\u901a\u8def\u548c\u6a21\u5757\uff0c\u5305\u62ec\u672a\u83b7\u5f97\u6392\u540d\u7684\u9879\u76ee\u3002"
  ),
  cc_filter = c("Calculate CC for the top N by absolute mean Activity difference: ",
                "\u6309 Activity \u5747\u503c\u5dee\u7684\u7edd\u5bf9\u503c\u7b5b\u9009\uff0c\u8ba1\u7b97\u524d\u51e0\u6761\uff1a"),
  cc_show = c("Number of top-ranked programs to plot", "\u56fe\u4e2d\u6309 CC \u4ece\u9ad8\u5230\u4f4e\u663e\u793a\u524d\u51e0\u9879"),
  cc_console_filter = c("Top N by absolute mean Activity difference, or all", "\u6309 Activity \u5747\u503c\u5dee\u7edd\u5bf9\u503c\u53d6\u524d\u51e0\u6761\uff08\u8f93\u5165 all \u8ba1\u7b97\u5168\u90e8\uff09"),
  cc_all = c("all", "\u5168\u90e8"),
  cc_prompt = c("%s [%s, 0 to cancel]: ", "%s [\u9ed8\u8ba4 %s\uff0c0 \u53d6\u6d88]\uff1a"),
  cc_invalid = c("Enter a positive whole number.", "\u8bf7\u8f93\u5165\u6b63\u6574\u6570\u3002"),
  sample_test_title = c("Statistics for sample and gene distributions", "\u9009\u62e9\u6837\u672c\u4e0e\u57fa\u56e0\u5206\u5e03\u56fe\u7684\u7edf\u8ba1\u6807\u6ce8"),
  no_test = c("No test", "\u4e0d\u68c0\u9a8c"),
  signed_rank = c("Wilcoxon signed-rank", "Wilcoxon \u7b26\u53f7\u79e9\u68c0\u9a8c"),
  rank_sum = c("Wilcoxon rank-sum", "Wilcoxon \u79e9\u548c\u68c0\u9a8c"),
  paired_t = c("Paired t test", "\u914d\u5bf9 t \u68c0\u9a8c"),
  welch_t = c("Welch t test", "Welch t \u68c0\u9a8c"),
  paired_limma = c("Paired limma", "\u914d\u5bf9 limma"),
  check_identity = c(
    "Showing descriptive plots without P values. Check that IDs in %s are complete and unique.",
    "\u672c\u6b21\u53ea\u5c55\u793a\u63cf\u8ff0\u56fe\uff0c\u4e0d\u8ba1\u7b97 P \u503c\u3002\u8bf7\u68c0\u67e5 %s \u5217\u7684\u7f16\u53f7\u662f\u5426\u5b8c\u6574\u4e14\u65e0\u91cd\u590d\u3002"
  ),
  pair_conflict = c(
    "Showing descriptive plots without P values. An ID in %s occurs in multiple pairs.",
    "%s \u5217\u4e2d\u6709\u540c\u4e00\u7f16\u53f7\u51fa\u73b0\u5728\u591a\u4e2a\u914d\u5bf9\u4e2d\u3002\u672c\u6b21\u53ea\u5c55\u793a\u63cf\u8ff0\u56fe\uff0c\u4e0d\u8ba1\u7b97 P \u503c\u3002"
  ),
  pair_missing_id = c(
    "Showing descriptive plots without P values. Some IDs in %s are missing.",
    "%s \u5217\u6709\u7f16\u53f7\u7f3a\u5931\u3002\u672c\u6b21\u53ea\u5c55\u793a\u63cf\u8ff0\u56fe\uff0c\u4e0d\u8ba1\u7b97 P \u503c\u3002"
  ),
  pair_check_failed = c(
    "Could not verify paired samples (%s).",
    "\u65e0\u6cd5\u6838\u5b9e\u914d\u5bf9\u6837\u672c\uff08%s\uff09\u3002"
  ),
  two_pairs = c(
    "Only two complete pairs. Tests need at least three pairs. Showing descriptive plots only.",
    "\u672c\u6b21\u53ea\u6709\u4e24\u5bf9\u5b8c\u6574\u6837\u672c\u3002\u68c0\u9a8c\u81f3\u5c11\u9700\u8981\u4e09\u5bf9\uff0c\u672c\u6b21\u4ec5\u5c55\u793a\u5206\u5e03\u3002"
  ),
  plot_mode = c("What would you like to do with the fit?", "\u9009\u62e9\u51fa\u56fe\u65b9\u5f0f"),
  single = c("Preview and save one plot at a time", "\u9010\u5f20\u9884\u89c8\u5e76\u4fdd\u5b58"),
  batch = c("Export several plots together", "\u6279\u91cf\u51fa\u56fe"),
  finish = c("Finish without plotting", "\u7ed3\u675f\uff0c\u4e0d\u51fa\u56fe"),
  fit_samples_invalid = c("fit_samples must contain unique, nonempty sample IDs.", "fit_samples \u987b\u4e3a\u975e\u7a7a\u3001\u65e0\u91cd\u590d\u7684\u6837\u672c ID \u5411\u91cf\u3002"),
  fit_samples_unknown = c("Unknown IDs in fit_samples: %s.", "fit_samples \u4e2d\u627e\u4e0d\u5230\u7684\u6837\u672c ID\uff1a%s\u3002"),
  group_spaces = c(
    "Group labels in '%s' differ only in leading or trailing spaces. Check samples: %s.",
    "\u201c%s\u201d\u5217\u6709\u4e9b\u7ec4\u540d\u53ea\u5dee\u9996\u5c3e\u7a7a\u683c\u3002\u8bf7\u6838\u5bf9\u8fd9\u4e9b\u6837\u672c\uff1a%s\u3002"
  ),
  missing_group_dialog = c("Missing group labels in '%s' for samples: %s.",
                           "\u201c%s\u201d\u5217\u4e2d\u4ee5\u4e0b\u6837\u672c\u7f3a\u5c11\u7ec4\u540d\uff1a%s\u3002"),
  retry_group_column = c("Click OK to choose another group column.",
                         "\u70b9\u201c\u786e\u5b9a\u201d\u6539\u9009\u5176\u4ed6\u5206\u7ec4\u5217\u3002"),
  filter_changed = c(
    "Low-count filtering used '%s'. To filter by '%s', start a new analysis from counts.",
    "\u4f4e\u8868\u8fbe\u57fa\u56e0\u6309\u201c%s\u201d\u5217\u8fc7\u6ee4\u3002\u82e5\u8981\u6309\u201c%s\u201d\u5217\u8fc7\u6ee4\uff0c\u8bf7\u4ece\u539f\u59cb\u8ba1\u6570\u91cd\u65b0\u5206\u6790\u3002"
  ),
  filter_all = c(
    "Low-count filtering used all samples as one group. To filter by '%s', start a new analysis from counts.",
    "\u8fc7\u6ee4\u4f4e\u8868\u8fbe\u57fa\u56e0\u65f6\uff0c\u6240\u6709\u6837\u672c\u6309\u4e00\u7ec4\u5904\u7406\u3002\u82e5\u8981\u6309\u201c%s\u201d\u5217\u8fc7\u6ee4\uff0c\u8bf7\u4ece\u539f\u59cb\u8ba1\u6570\u91cd\u65b0\u5206\u6790\u3002"
  ),
  filter_split = c(
    "Low-count filtering used '%s'. To filter all samples as one group, start a new High vs Low analysis from counts.",
    "\u4f4e\u8868\u8fbe\u57fa\u56e0\u6309\u201c%s\u201d\u5217\u8fc7\u6ee4\u3002\u82e5\u8981\u628a\u6240\u6709\u6837\u672c\u6309\u4e00\u7ec4\u8fc7\u6ee4\uff0c\u8bf7\u4ece\u539f\u59cb\u8ba1\u6570\u91cd\u65b0\u505a\u9ad8\u4f4e\u5206\u7ec4\u3002"
  ),
  fit_groups_missing = c(
    "Missing group labels for %s in '%s'. Fill them in or select the samples to include (fit_samples in R).",
    "\u6837\u672c %s \u5728\u201c%s\u201d\u5217\u7f3a\u5c11\u7ec4\u540d\u3002\u8bf7\u8865\u4e0a\u7ec4\u540d\uff0c\u6216\u53ea\u9009\u62e9\u8981\u7eb3\u5165\u7684\u6837\u672c\uff08\u4ee3\u7801\u4e2d\u7528 fit_samples \u6307\u5b9a\uff09\u3002"
  ),
  unfitted = c("Omitting samples outside the saved fit: %s.", "\u4ee5\u4e0b\u6837\u672c\u672a\u53c2\u4e0e\u5df2\u4fdd\u5b58\u7684\u62df\u5408\uff0c\u672c\u6b21\u4e0d\u4f7f\u7528\uff1a%s\u3002"),
  sample_selection = c("Select samples to fit together", "\u52fe\u9009\u8981\u4e00\u8d77\u62df\u5408\u7684\u6837\u672c"),
  need_sample = c("Select at least one sample.", "\u8bf7\u81f3\u5c11\u52fe\u9009\u4e00\u4e2a\u6837\u672c\u3002"),
  clear_all = c("Clear all", "\u6e05\u7a7a"),
  excluded = c("Currently excluded: %s", "\u5f53\u524d\u6392\u9664\u7684\u6837\u672c\u5e8f\u53f7\uff1a%s"),
  exclude_again = c(
    "Enter to keep this selection, new numbers to exclude, all to select all or 0 to cancel: ",
    "\u56de\u8f66\u4fdd\u7559\u5f53\u524d\u9009\u62e9\uff0c\u8f93\u5165\u65b0\u7684\u6392\u9664\u5e8f\u53f7\u3001all \u5168\u9009\u6216 0 \u53d6\u6d88\uff1a"
  ),
  exclude_prompt = c(
    "Enter to keep all, numbers to exclude (e.g. 2,5) or 0 to cancel: ",
    "\u56de\u8f66\u4fdd\u7559\u5168\u90e8\uff0c\u8f93\u5165\u8981\u6392\u9664\u7684\u6837\u672c\u5e8f\u53f7\uff08\u5982 2,5\uff09\uff0c\u6216\u8f93\u5165 0 \u53d6\u6d88\uff1a"
  ),
  single_title = c("Choose one plot", "\u9009\u62e9\u4e00\u5f20\u56fe"),
  single_path = c("Choose a Known pathway", "\u9009\u62e9\u4e00\u6761\u5df2\u77e5\u901a\u8def"),
  style_title = c("Plot style", "\u56fe\u5f62\u6837\u5f0f"),
  top_title = c("Top N", "\u663e\u793a\u524d\u51e0\u6761"),
  enter_gene = c("Enter genes", "\u8f93\u5165\u57fa\u56e0"),
  selection_required = c("Please select an option.", "\u8bf7\u9009\u62e9\u4e00\u9879\u3002"),
  enter_cutoff = c("Enter a cutoff", "\u8f93\u5165\u9608\u503c"),
  split_required = c("Please fill in this field.", "\u8bf7\u586b\u5199\u540e\u518d\u786e\u5b9a\u3002"),
  palette_title = c("Palette", "\u914d\u8272"),
  ps_default = c("PS default", "PS \u9ed8\u8ba4"),
  boxplot = c("Boxplot", "\u7bb1\u7ebf\u56fe"),
  violin = c("Violin", "\u5c0f\u63d0\u7434\u56fe"),
  no_coordinates = c("No Known pathway has estimable coordinates.", "\u6ca1\u6709\u53ef\u4f30\u8ba1\u5750\u6807\u7684\u5df2\u77e5\u901a\u8def\u3002"),
  sparse_alpha = c(
    "Each Known pathway has fewer than %d samples with nonzero Activity.",
    "\u6bcf\u6761\u5df2\u77e5\u901a\u8def\u4e2d Activity \u975e\u96f6\u7684\u6837\u672c\u5747\u4e0d\u8db3 %d \u4efd\u3002"
  ),
  few_references = c(
    "Too few eligible reference pathways to estimate alpha.",
    "\u7b26\u5408\u6761\u4ef6\u7684\u53c2\u8003\u901a\u8def\u592a\u5c11\uff0c\u65e0\u6cd5\u4f30\u8ba1 \u03b1\u3002"
  ),
  try_delta = c("Try Share and Activity quadrants (\u03b4).", "\u5efa\u8bae\u6539\u770b\u5360\u6bd4\u4e0e\u6d3b\u6027\u56db\u8c61\u9650\uff08\u03b4\uff09\u3002"),
  market_table = c("See the pathway statuses in %s.csv.", "\u8bf7\u67e5\u770b %s.csv \u4e2d\u5404\u901a\u8def\u7684\u72b6\u6001\u3002"),
  preview_title = c("After preview", "\u9884\u89c8\u540e\u9009\u62e9"),
  next_title = c("Next", "\u4e0b\u4e00\u6b65"),
  save_plot = c("Save this plot", "\u4fdd\u5b58\u8fd9\u5f20\u56fe"),
  resize_plot = c("Resize and save", "\u8c03\u6574\u5c3a\u5bf8\u540e\u4fdd\u5b58"),
  same_groups = c("Same comparison, choose plot or style", "\u6cbf\u7528\u6bd4\u8f83\uff0c\u53e6\u9009\u56fe\u6216\u6837\u5f0f"),
  new_groups = c("Change comparison", "\u66f4\u6362\u6bd4\u8f83"),
  exit = c("Exit", "\u9000\u51fa"),
  resize_title = c("Plot size", "\u56fe\u5f62\u5c3a\u5bf8"),
  resize_dialog = c(
    "Enter width and height in cm, separated by a space (e.g. 18 12). Leave blank to use the plot window size.",
    "\u7528\u7a7a\u683c\u5206\u9694\u5bbd\u548c\u9ad8\uff08\u5398\u7c73\uff09\uff0c\u4f8b\u5982 18 12\u3002\u7559\u7a7a\u5219\u4f7f\u7528\u5f53\u524d\u56fe\u7a97\u5927\u5c0f\u3002"
  ),
  resize_prompt = c(
    "Resize the plot window or RStudio Plots pane and press Enter, or type width and height in cm (e.g. 18 12) ",
    "\u62d6\u52a8\u56fe\u7a97\u6216 RStudio \u7684 Plots \u9762\u677f\u540e\u6309\u56de\u8f66\uff0c\u6216\u8f93\u5165\u5bbd\u548c\u9ad8\uff08\u5398\u7c73\uff0c\u5982 18 12\uff09 "
  ),
  preview_closed = c("Keep the preview window open.", "\u8bf7\u4fdd\u6301\u9884\u89c8\u7a97\u53e3\u6253\u5f00\u3002"),
  scaled_size = c(
    "Scaled the preview proportionally to %.2f \u00d7 %.2f cm to fit the 50 cm limit.",
    "\u9884\u89c8\u7a97\u53e3\u8d85\u8fc7 50 \u5398\u7c73\uff0c\u5df2\u6309\u6bd4\u4f8b\u7f29\u5c0f\u81f3 %.2f \u00d7 %.2f \u5398\u7c73\u3002"
  ),
  invalid_size = c("Width and height must each be 1 to 50 cm.", "\u5bbd\u548c\u9ad8\u90fd\u987b\u5728 1 \u81f3 50 \u5398\u7c73\u4e4b\u95f4\u3002"),
  save_failed = c("Could not save all plot files.", "\u672a\u80fd\u4fdd\u5b58\u5168\u90e8\u56fe\u4ef6\u3002"),
  retry_save = c("Click OK to try saving again.", "\u70b9\u201c\u786e\u5b9a\u201d\u91cd\u8bd5\u4fdd\u5b58\u3002"),
  change_failed = c("Could not change groups. The previous comparison is still active.",
                    "\u66f4\u6362\u5206\u7ec4\u5931\u8d25\u3002\u4ecd\u6cbf\u7528\u539f\u6bd4\u8f83\u3002"),
  plot_saved = c("Saved %.2f \u00d7 %.2f cm  %s", "\u5df2\u4fdd\u5b58 %.2f \u00d7 %.2f cm  %s"),
  retry_input = c("Click OK to choose the file again.", "\u70b9\u201c\u786e\u5b9a\u201d\u91cd\u65b0\u9009\u62e9\u6587\u4ef6\u3002"),
  retry_column = c("Click OK to choose the sample ID column again.",
                   "\u70b9\u201c\u786e\u5b9a\u201d\u91cd\u65b0\u9009\u62e9\u6837\u672c ID \u5217\u3002"),
  retry_group = c("Click OK to choose the groups again.", "\u70b9\u201c\u786e\u5b9a\u201d\u91cd\u65b0\u9009\u62e9\u5206\u7ec4\u3002"),
  retry_compare = c("Click OK to choose the comparison again.", "\u70b9\u201c\u786e\u5b9a\u201d\u91cd\u65b0\u9009\u62e9\u6bd4\u8f83\u3002"),
  background_needed = c(
    "Use the full expression matrix. Keep genes outside the pathways for the background.",
    "\u8bf7\u4f7f\u7528\u5b8c\u6574\u8868\u8fbe\u77e9\u9635\uff0c\u4fdd\u7559\u901a\u8def\u4ee5\u5916\u7684\u57fa\u56e0\u4f5c\u4e3a\u80cc\u666f\u3002"
  ),
  missing_fitted_samples = c(
    "Missing fitted sample IDs in metadata: %s.",
    "\u6837\u672c\u4fe1\u606f\u8868\u7f3a\u5c11\u4ee5\u4e0b\u5df2\u62df\u5408\u7684\u6837\u672c ID\uff1a%s\u3002"
  ),
  missing_genes = c("Genes missing from the fit: %s.", "\u62df\u5408\u4e2d\u672a\u627e\u5230\u4ee5\u4e0b\u57fa\u56e0\uff1a%s\u3002"),
  retry_fit = c("Click OK to choose inputs and fit again, or Cancel to stop.",
                "\u70b9\u201c\u786e\u5b9a\u201d\u91cd\u9009\u8f93\u5165\u5e76\u91cd\u65b0\u62df\u5408\uff0c\u6216\u70b9\u201c\u53d6\u6d88\u201d\u505c\u6b62\u3002"),
  mode_title = c("How would you like to start?", "\u9009\u62e9\u5206\u6790\u65b9\u5f0f"),
  new_fit = c("New analysis", "\u65b0\u5206\u6790"),
  open_fit = c("Open a saved fit to regroup and plot", "\u6253\u5f00\u5df2\u6709\u62df\u5408\uff0c\u91cd\u65b0\u5206\u7ec4\u753b\u56fe"),
  fit_file = c("saved bulk fit", "\u5df2\u4fdd\u5b58\u7684 bulk \u62df\u5408"),
  fit_title = c("Open ps_result.rds", "\u6253\u5f00 ps_result.rds"),
  fit_invalid = c(
    "Choose ps_result.rds from a completed bulk analysis.",
    "\u8bf7\u9009\u62e9\u5df2\u5b8c\u6210\u7684 bulk \u5206\u6790\u751f\u6210\u7684 ps_result.rds\u3002"
  ),
  fit_axes = c(
    "Check that ps_result.rds is complete and compatible with this version of PathwaySpectra.",
    "\u8bf7\u68c0\u67e5 ps_result.rds \u662f\u5426\u5b8c\u6574\uff0c\u662f\u5426\u4e0e\u5f53\u524d PathwaySpectra \u7248\u672c\u5339\u914d\u3002"
  ),
  fit_unknown_ids = c(
    paste("These samples were not in the saved fit: %s.",
          "Regroup the samples in the original aligned_metadata.csv or run a new analysis to include new samples."),
    "\u4ee5\u4e0b\u6837\u672c\u6ca1\u6709\u53c2\u4e0e\u4e0a\u6b21\u62df\u5408\uff1a%s\u3002\u53ef\u4ee5\u7528\u539f\u7ed3\u679c\u4e2d\u7684 aligned_metadata.csv \u6539\u5206\u7ec4\u3002\u82e5\u8981\u52a0\u5165\u65b0\u6837\u672c\uff0c\u8bf7\u91cd\u65b0\u5206\u6790\u3002"
  ),
  fit_conflict = c("Do not supply %s with fit_rds.", "\u4f7f\u7528 fit_rds \u65f6\u8bf7\u53bb\u6389 %s\u3002"),
  fit_samples = c(
    "Use only samples included in the saved fit (%d samples).",
    "\u4e0a\u6b21\u62df\u5408\u5171\u7eb3\u5165 %d \u4efd\u6837\u672c\u3002\u672c\u6b21\u53ea\u80fd\u4f7f\u7528\u8fd9\u4e9b\u6837\u672c\u6216\u5176\u4e2d\u4e00\u90e8\u5206\u3002"
  ),
  reuse_table = c("Use the previous sample table", "\u6cbf\u7528\u4e0a\u6b21\u6837\u672c\u8868"),
  new_table = c("Choose a new sample table", "\u9009\u62e9\u65b0\u6837\u672c\u8868"),
  id_required = c(
    "Set sample_column to the column of sample IDs from the saved fit.",
    "\u8bf7\u7528 sample_column \u6307\u5b9a\u4e0e\u5df2\u4fdd\u5b58\u62df\u5408\u5bf9\u5e94\u7684\u6837\u672c ID \u5217\u3002"
  ),
  fit_saved = c(
    "Saved fit: %s\nNext time, run ps_quick_bulk() and choose 'Open a saved fit to regroup and plot'.",
    "\u62df\u5408\u5df2\u4fdd\u5b58\u81f3 %s\n\u4e0b\u6b21\u8fd0\u884c ps_quick_bulk()\uff0c\u9009\u62e9\u201c\u6253\u5f00\u5df2\u6709\u62df\u5408\uff0c\u91cd\u65b0\u5206\u7ec4\u753b\u56fe\u201d\u3002"
  ),
  fit_used = c(
    "Used saved fit: %s\nSample table: %s",
    "\u672c\u6b21\u4f7f\u7528\u7684\u62df\u5408\u6587\u4ef6\uff1a%s\n\u6837\u672c\u8868\uff1a%s"
  ),
  record_reuse = c(
    "# Replot from the saved fit and this run's sample table.",
    "# \u4f7f\u7528\u5df2\u4fdd\u5b58\u7684\u62df\u5408\u6587\u4ef6\u548c\u672c\u6b21\u6837\u672c\u8868\u91cd\u65b0\u753b\u56fe\u3002"
  ),
  plots_title = c("Choose plots", "\u9009\u62e9\u8981\u5bfc\u51fa\u7684\u56fe"),
  need_plot = c("Select at least one plot.", "\u8bf7\u81f3\u5c11\u9009\u62e9\u4e00\u9879\u3002"),
  select_all = c("Select all", "\u5168\u9009"),
  recommended = c("Recommended", "\u6062\u590d\u63a8\u8350"),
  pick_pathway = c(
    "Choose a Known pathway (default: largest absolute mean Activity difference)",
    "\u624b\u9009\u4e00\u6761\u5df2\u77e5\u901a\u8def\uff08\u9ed8\u8ba4\u7528 Activity \u5747\u5dee\u7edd\u5bf9\u503c\u6700\u5927\u7684\u4e00\u6761\uff09"
  ),
  pathway_title = c(
    "Choose a Known pathway (Cancel uses the default)",
    "\u9009\u62e9\u4e00\u6761\u5df2\u77e5\u901a\u8def\uff08\u53d6\u6d88\u5219\u6cbf\u7528\u9ed8\u8ba4\u901a\u8def\uff09"
  ),
  pathway_default = c(
    "Selection canceled. Using the default pathway: %s.",
    "\u5df2\u53d6\u6d88\u624b\u9009\uff0c\u6cbf\u7528\u9ed8\u8ba4\u901a\u8def %s\u3002"
  ),
  save_pptx = c("Also save editable PowerPoint slides", "\u540c\u65f6\u4fdd\u5b58\u53ef\u7f16\u8f91\u7684 PowerPoint"),
  no_export = c(
    "PowerPoint requires export. PNG, PDF and CSV are still available.",
    "PowerPoint \u9700\u5b89\u88c5 export\u3002PNG\u3001PDF \u548c CSV \u53ef\u6b63\u5e38\u4fdd\u5b58\u3002"
  ),
  small_sample = c(
    "Only %d samples. We recommend Share and Activity quadrants (\u03b4). Alpha requires nonzero Activity in at least 10 samples per pathway.",
    "\u672c\u6b21\u53ea\u6709 %d \u4efd\u6837\u672c\uff0c\u63a8\u8350\u770b\u5360\u6bd4\u4e0e\u6d3b\u6027\u56db\u8c61\u9650\uff08\u03b4\uff09\u3002\u4f30\u8ba1 \u03b1 \u65f6\uff0c\u6bcf\u6761\u901a\u8def Activity \u975e\u96f6\u7684\u6837\u672c\u81f3\u5c11\u9700\u8981 10 \u4efd\u3002"
  ),
  plot_prompt = c(
    "Numbers separated by commas, Enter for %s, all for every plot, 0 to cancel: ",
    "\u8f93\u5165\u7f16\u53f7\uff08\u9017\u53f7\u5206\u9694\uff09\uff0c\u56de\u8f66\u9009 %s\uff0call \u5168\u9009\uff0c0 \u53d6\u6d88\uff1a"
  ),
  pair_plots = c(
    "Both quadrant plots use complete pairs only and compare groups without pair adjustment. CC compares means across complete pairs.",
    "\u4e24\u79cd\u56db\u8c61\u9650\u56fe\u4ec5\u4f7f\u7528\u5b8c\u6574\u914d\u5bf9\u6837\u672c\uff0c\u6309\u7ec4\u6bd4\u8f83\uff0c\u4e0d\u505a\u914d\u5bf9\u8c03\u6574\u3002CC \u6bd4\u8f83\u5b8c\u6574\u914d\u5bf9\u6837\u672c\u7684\u4e24\u7ec4\u5747\u503c\u3002"
  ),
  skipped = c("Skipped %s: %s", "\u5df2\u8df3\u8fc7 %s\uff0c\u539f\u56e0\u662f %s"),
  no_plot = c("No eligible plot for these data.", "\u8fd9\u4e9b\u6570\u636e\u4e0d\u6ee1\u8db3\u8be5\u56fe\u7684\u7ed8\u5236\u6761\u4ef6\u3002"),
  requested = c("Selected: %s", "\u5df2\u9009\u62e9\uff1a%s"),
  saved = c("Files saved: %s", "\u5df2\u4fdd\u5b58\uff1a%s"),
  target = c("Pathway: %s", "\u76ee\u6807\u901a\u8def\uff1a%s"),
  exporting = c("Creating %s", "\u6b63\u5728\u751f\u6210 %s"),
  expression_title = c("Expression file", "\u9009\u62e9\u8868\u8fbe\u77e9\u9635"),
  metadata_title = c("Metadata file", "\u9009\u62e9\u6837\u672c\u4fe1\u606f\u8868"),
  sample_title = c("Sample ID column", "\u6837\u672c ID \u5217"),
  group_title = c("Group column", "\u5206\u7ec4\u5217"),
  split_source = c("How should samples be grouped?", "\u5982\u4f55\u5206\u7ec4\uff1f"),
  split_group = c("Existing group labels", "\u6309\u6837\u672c\u8868\u4e2d\u5df2\u6709\u7684\u5206\u7ec4"),
  split_gene = c("Gene expression", "\u6309\u57fa\u56e0\u8868\u8fbe\u91cf"),
  split_bad_column = c("phenotype must name one metadata column.", "\u627e\u4e0d\u5230\u6307\u5b9a\u7684\u8868\u578b\u5217\u3002"),
  split_id_column = c("Choose a phenotype other than the sample ID.", "\u4e0d\u80fd\u7528\u6837\u672c\u7f16\u53f7\u4f5c\u4e3a\u8868\u578b\u3002"),
  split_nonnumeric = c("Phenotype values must be finite numbers or missing.",
                       "\u8868\u578b\u5217\u53ea\u80fd\u5305\u542b\u6709\u9650\u6570\u503c\u6216\u7f3a\u5931\u503c\u3002"),
  split_retry_column = c("Click OK to choose a numeric phenotype column.",
                         "\u70b9\u201c\u786e\u5b9a\u201d\u91cd\u65b0\u9009\u62e9\u6570\u503c\u578b\u8868\u578b\u5217\u3002"),
  split_too_few = c("At least four observed fitted samples are required.",
                    "\u81f3\u5c11\u9700\u8981 4 \u4e2a\u6709\u5206\u7ec4\u6570\u503c\u7684\u62df\u5408\u6837\u672c\u3002"),
  split_tertile_ties = c(
    "Tertile breaks coincide with each other or the minimum or maximum. Choose another split method.",
    "\u4e09\u5206\u4f4d\u5207\u70b9\u91cd\u5408\u6216\u843d\u5728\u6700\u5c0f\u503c\u6216\u6700\u5927\u503c\u4e0a\u3002\u8bf7\u6362\u4e00\u79cd\u5206\u7ec4\u65b9\u6cd5\u3002"
  ),
  split_quartile_ties = c("Quartile breaks coincide. Choose another split method.",
                          "\u4e24\u4e2a\u56db\u5206\u4f4d\u5207\u70b9\u76f8\u540c\u3002\u8bf7\u6362\u4e00\u79cd\u5206\u7ec4\u65b9\u6cd5\u3002"),
  split_small_group = c(
    "Need at least two fitted samples per group (Low = %d, High = %d). Choose another split method or threshold.",
    "\u6bcf\u7ec4\u81f3\u5c11\u9700\u8981 2 \u4e2a\u6837\u672c\u3002\u5f53\u524d\u4f4e\u7ec4 %d \u4e2a\uff0c\u9ad8\u7ec4 %d \u4e2a\u3002\u8bf7\u66f4\u6362\u5206\u7ec4\u65b9\u6cd5\u6216\u9608\u503c\u3002"
  ),
  split_variance = c(
    "Cannot compute mean_z for genes with zero or non-finite variance: %s.",
    "\u4ee5\u4e0b\u57fa\u56e0\u7684\u65b9\u5dee\u4e3a\u96f6\u6216\u975e\u6709\u9650\u503c\uff0c\u65e0\u6cd5\u8ba1\u7b97\u5e73\u5747 Z \u5206\u6570\uff1a%s\u3002"
  ),
  split_phenotype = c("Continuous phenotype", "\u6309\u8fde\u7eed\u8868\u578b"),
  split_column = c("Numeric phenotype column", "\u9009\u62e9\u6570\u503c\u578b\u8868\u578b\u5217"),
  split_ids = c(
    paste("Enter one or more exact gene IDs, including case and version suffixes.",
          "Separate IDs with commas (English or Chinese), spaces or tabs.",
          "For multiple genes, choose a scoring method next."),
    "\u8bf7\u8f93\u5165\u4e00\u4e2a\u6216\u591a\u4e2a\u57fa\u56e0 ID\uff0c\u4fdd\u7559\u5927\u5c0f\u5199\u548c\u7248\u672c\u540e\u7f00\u3002\u53ef\u6df7\u7528\u4e2d\u82f1\u6587\u9017\u53f7\u3001\u7a7a\u683c\u548c\u5236\u8868\u7b26\u5206\u9694\u3002\u8f93\u5165\u591a\u4e2a\u57fa\u56e0\u540e\uff0c\u4e0b\u4e00\u6b65\u9009\u62e9\u8bc4\u5206\u65b9\u6cd5\u3002"
  ),
  split_score = c("How should genes be scored together?", "\u5982\u4f55\u8ba1\u7b97\u591a\u57fa\u56e0\u8bc4\u5206\uff1f"),
  mean_z = c("Mean Z-score (standardize each gene across samples first)",
             "Mean Z-score\uff08\u5404\u57fa\u56e0\u5148\u5728\u6837\u672c\u95f4\u6807\u51c6\u5316\uff0c\u518d\u53d6\u5747\u503c\uff09"),
  mean_expression = c("Mean expression (average log2 expression)",
                      "Mean expression\uff08\u5bf9\u5404\u57fa\u56e0\u7684 log2 \u8868\u8fbe\u503c\u53d6\u5747\u503c\uff09"),
  split_bad_ids = c("Check for empty or repeated IDs.", "\u8bf7\u68c0\u67e5\u662f\u5426\u6709\u7a7a\u767d\u6216\u91cd\u590d\u7684\u57fa\u56e0 ID\u3002"),
  split_method = c("How should values be split?", "\u5982\u4f55\u5212\u5206\u9ad8\u4f4e\u7ec4\uff1f"),
  tertiles = c("Lower and upper thirds (recommended)",
               "\u4e09\u7b49\u5206\uff0c\u6bd4\u8f83\u6700\u9ad8\u548c\u6700\u4f4e\u4e24\u7ec4\uff08\u63a8\u8350\uff09"),
  median = c("Median: Low <= median, High > median", "\u4e2d\u4f4d\u6570\uff1a\u4f4e\u7ec4 <= \u4e2d\u4f4d\u6570\uff0c\u9ad8\u7ec4 > \u4e2d\u4f4d\u6570"),
  quartiles = c("Quartiles: Low <= P25, High >= P75",
                "\u56db\u5206\u4f4d\u6570\uff1a\u4f4e\u7ec4 <= P25\uff0c\u9ad8\u7ec4 >= P75"),
  cutoff = c("Custom cutoff: Low <= cutoff, High > cutoff",
             "\u81ea\u5b9a\u9608\u503c\uff1a\u4f4e\u7ec4 <= \u9608\u503c\uff0c\u9ad8\u7ec4 > \u9608\u503c"),
  detected = c("Detection: > 0 vs 0", "\u662f\u5426\u68c0\u51fa\uff1a> 0 \u4e0e 0"),
  split_log_value = c(
    "Enter a cutoff on the fitted log2(CPM + 1) or log2(TPM + 1) scale.",
    "\u8bf7\u6309\u62df\u5408\u65f6\u7684 log2(CPM + 1) \u6216 log2(TPM + 1) \u5c3a\u5ea6\u8f93\u5165\u9608\u503c\u3002"
  ),
  split_mean_z_value = c("Enter a cutoff for the mean Z-score.", "\u8bf7\u8f93\u5165\u5404\u57fa\u56e0 Z \u5206\u6570\u5747\u503c\u7684\u9608\u503c\u3002"),
  split_mean_expression_value = c(
    "Enter a cutoff for the mean of the log2(CPM + 1) or log2(TPM + 1) values.",
    "\u8bf7\u8f93\u5165\u5404\u57fa\u56e0 log2(CPM + 1) \u6216 log2(TPM + 1) \u8868\u8fbe\u503c\u5747\u503c\u7684\u9608\u503c\u3002"
  ),
  split_value = c("Enter a cutoff in the phenotype column's units.", "\u8bf7\u6309\u8868\u578b\u5217\u7684\u539f\u59cb\u5355\u4f4d\u8f93\u5165\u9608\u503c\u3002"),
  split_bad_value = c("Enter one finite number.", "\u8bf7\u8f93\u5165\u4e00\u4e2a\u6709\u9650\u6570\u503c\u3002"),
  split_prompt = c("Enter a value or press Enter to cancel: ", "\u8bf7\u8f93\u5165\uff0c\u76f4\u63a5\u56de\u8f66\u53d6\u6d88\uff1a"),
  split_confirm = c("Use these groups?", "\u786e\u8ba4\u4f7f\u7528\u6b64\u5206\u7ec4\uff1f"),
  reference_title = c("Reference group", "\u5bf9\u7167\u7ec4"),
  comparison_title = c("Comparison group", "\u6bd4\u8f83\u7ec4"),
  paired_title = c("Paired samples?", "\u6837\u672c\u662f\u5426\u914d\u5bf9\uff1f"),
  no_pair_columns = c(
    "No pairing column is available. The comparison will use independent groups.",
    "\u6837\u672c\u8868\u65e0\u53ef\u7528\u7684\u914d\u5bf9\u5217\uff0c\u5c06\u6309\u72ec\u7acb\u7ec4\u6bd4\u8f83\u3002"
  ),
  pair_title = c("Pair ID column", "\u914d\u5bf9\u6807\u8bc6\u5217"),
  units_title = c("Expression units", "\u8868\u8fbe\u503c\u5355\u4f4d"),
  large_log2 = c(
    "Values exceed 20. Check the log2 scale.",
    "\u6709\u503c\u8d85\u8fc7 20\uff0c\u8bf7\u786e\u8ba4\u662f\u5426\u5df2\u53d6 log2\u3002"
  ),
  integer_cpm = c(
    "All values are integers. Check that these are CPM or TPM.",
    "\u6240\u6709\u503c\u90fd\u662f\u6574\u6570\uff0c\u8bf7\u786e\u8ba4\u662f\u5426\u4e3a CPM \u6216 TPM\u3002"
  ),
  keep_units = c("Keep the selected units", "\u4fdd\u7559\u5f53\u524d\u5355\u4f4d"),
  change_units = c("Choose units again", "\u91cd\u9009\u8868\u8fbe\u503c\u5355\u4f4d"),
  retry_dictionary = c(
    "Gene IDs did not match well. What would you like to change?",
    "\u57fa\u56e0 ID \u5339\u914d\u4e0d\u4f73\uff0c\u8bf7\u9009\u62e9\u8981\u4fee\u6539\u7684\u9879\u76ee\u3002"
  ),
  fractional_title = c("Allow fractional counts?", "\u5141\u8bb8\u5c0f\u6570\u8ba1\u6570\uff1f"),
  species_title = c("Species", "\u7269\u79cd"),
  id_title = c("Gene ID type", "\u57fa\u56e0 ID \u7c7b\u578b"),
  sets_title = c("Gene sets", "\u57fa\u56e0\u96c6"),
  no = c("No", "\u5426"),
  yes = c("Yes", "\u662f"),
  counts = c("Raw counts", "\u539f\u59cb counts"),
  cpm_tpm = c("Linear CPM or TPM", "\u7ebf\u6027 CPM \u6216 TPM"),
  log2 = c("Already log2-transformed", "\u5df2\u505a log2 \u53d8\u6362"),
  human = c("Human", "\u4eba"),
  mouse = c("Mouse", "\u5c0f\u9f20"),
  symbol = c("Gene symbols", "\u57fa\u56e0\u7b26\u53f7"),
  ensembl = c("Ensembl IDs", "Ensembl ID"),
  hallmark = c("Hallmark", "Hallmark \u57fa\u56e0\u96c6"),
  kegg = c("KEGG", "KEGG \u57fa\u56e0\u96c6"),
  ok = c("OK", "\u786e\u5b9a"),
  cancel = c("Cancel", "\u53d6\u6d88"),
  cancelled = c("Selection canceled.", "\u5df2\u53d6\u6d88\u9009\u62e9\u3002"),
  file_cancelled = c(
    "File selection canceled.",
    "\u5df2\u53d6\u6d88\u9009\u62e9\u6587\u4ef6\u3002"
  ),
  file_prompt = c(
    "Enter the file path, or press Enter to cancel: ",
    "\u8bf7\u8f93\u5165\u6587\u4ef6\u8def\u5f84\uff0c\u76f4\u63a5\u6309\u56de\u8f66\u53d6\u6d88\uff1a"
  ),
  choose_number = c(
    "Enter a number, or 0 to cancel: ",
    "\u8bf7\u8f93\u5165\u9009\u9879\u7f16\u53f7\uff0c\u8f93\u5165 0 \u53d6\u6d88\uff1a"
  ),
  choose_number_default = c(
    "Enter a number, press Enter for %s or enter 0 to cancel: ",
    "\u8bf7\u8f93\u5165\u9009\u9879\u7f16\u53f7\uff0c\u76f4\u63a5\u6309\u56de\u8f66\u9009\u62e9 %s\uff0c\u8f93\u5165 0 \u53d6\u6d88\uff1a"
  ),
  invalid_number = c(
    "Choose one of the listed numbers.",
    "\u8bf7\u8f93\u5165\u5217\u8868\u4e2d\u7684\u9009\u9879\u7f16\u53f7\u3002"
  ),
  no_choices = c(
    "No eligible columns for %s.",
    "%s\uff1a\u6ca1\u6709\u53ef\u7528\u7684\u5217\u3002"
  ),
  expression = c("expression", "\u8868\u8fbe\u77e9\u9635"),
  metadata = c("metadata", "\u6837\u672c\u4fe1\u606f\u8868"),
  missing_args = c(
    "Pass these arguments when running without dialogs: %s.",
    "\u975e\u4ea4\u4e92\u8fd0\u884c\u8bf7\u63d0\u4f9b\u8fd9\u4e9b\u53c2\u6570\uff1a%s\u3002"
  ),
  expression_columns = c(
    "The expression file needs a gene ID column and sample columns.",
    "\u8868\u8fbe\u77e9\u9635\u987b\u5305\u542b\u4e00\u5217\u57fa\u56e0 ID \u548c\u81f3\u5c11\u4e00\u5217\u6837\u672c\u8868\u8fbe\u503c\u3002"
  ),
  gene_ids = c(
    "Gene IDs in the expression file",
    "\u8868\u8fbe\u77e9\u9635\u4e2d\u7684\u57fa\u56e0 ID"
  ),
  expression_headers = c(
    "Sample headers in the expression file",
    "\u8868\u8fbe\u77e9\u9635\u4e2d\u7684\u6837\u672c\u5217\u540d"
  ),
  metadata_headers = c(
    "Column headers in the metadata file",
    "\u6837\u672c\u4fe1\u606f\u8868\u7684\u5217\u540d"
  ),
  metadata_ids = c(
    "Sample IDs in the metadata file",
    "\u6837\u672c\u4fe1\u606f\u8868\u4e2d\u7684\u6837\u672c ID"
  ),
  id_blank = c("%s cannot be blank.", "%s\u4e0d\u5f97\u4e3a\u7a7a\u3002"),
  id_examples = c("%d in total, including %s", "\u5171 %d \u4e2a\uff0c\u5982 %s"),
  ids_console = c("See the R console for the full list.", "\u5b8c\u6574\u540d\u5355\u89c1 R \u63a7\u5236\u53f0\u3002"),
  id_duplicate = c(
    "%s must be unique. Repeated values: %s.",
    "%s\u5fc5\u987b\u552f\u4e00\u3002\u91cd\u590d\u503c\uff1a%s\u3002"
  ),
  choice_invalid = c(
    "%s must be one of: %s.",
    "\u53c2\u6570 %s \u5fc5\u987b\u4ece\u4ee5\u4e0b\u503c\u4e2d\u9009\u62e9\uff1a%s\u3002"
  ),
  groups_small = c(
    "The grouping column needs at least two groups.",
    "\u5206\u7ec4\u5217\u81f3\u5c11\u9700\u8981\u4e24\u4e2a\u7ec4\u3002"
  ),
  missing_sample = c(
    "Sample IDs do not match.",
    "\u4e24\u4efd\u6587\u4ef6\u7684\u6837\u672c ID \u4e0d\u4e00\u81f4\u3002"
  ),
  missing_from_metadata = c(
    " Missing from metadata: %s.",
    " \u6837\u672c\u4fe1\u606f\u8868\u7f3a\u5c11\uff1a%s\u3002"
  ),
  missing_from_expression = c(
    " Missing from expression: %s.",
    " \u8868\u8fbe\u77e9\u9635\u7f3a\u5c11\uff1a%s\u3002"
  ),
  other_samples = c("Samples outside this comparison: %s.", "\u672c\u6b21\u6bd4\u8f83\u4e0d\u542b\u5176\u4ed6\u7ec4\u7684 %s \u4e2a\u6837\u672c\u3002"),
  independent_small = c(
    "Each group needs at least two independent samples.",
    "\u6bcf\u7ec4\u81f3\u5c11\u9700\u8981\u4e24\u4e2a\u72ec\u7acb\u6837\u672c\u3002"
  ),
  patient_repeated = c(
    "Repeated patient_id values require pairing or one sample per patient.",
    "patient_id \u6709\u91cd\u590d\u503c\u3002\u8bf7\u9009\u62e9\u914d\u5bf9\u5206\u6790\uff0c\u6216\u6bcf\u4f4d\u60a3\u8005\u4ec5\u4fdd\u7559\u4e00\u4e2a\u6837\u672c\u3002"
  ),
  pair_whitespace = c(
    "Pair IDs differ only by leading or trailing whitespace.",
    "\u90e8\u5206\u914d\u5bf9\u7f16\u53f7\u53ea\u5728\u9996\u5c3e\u7a7a\u683c\u4e0a\u6709\u533a\u522b\uff0c\u8bf7\u6838\u5bf9\u7f16\u53f7\u3002"
  ),
  pair_repeated = c(
    "Use one sample per pair and group. Repeated pairs: %s.",
    "\u6bcf\u4e2a\u914d\u5bf9\u5728\u6bcf\u7ec4\u4e2d\u53ea\u80fd\u6709\u4e00\u4e2a\u6837\u672c\u3002\u91cd\u590d\u7684\u914d\u5bf9\u6807\u8bc6\uff1a%s\u3002"
  ),
  pairs_small = c(
    "Paired comparisons need at least two complete pairs.",
    "\u914d\u5bf9\u6bd4\u8f83\u81f3\u5c11\u9700\u8981\u4e24\u5bf9\u5b8c\u6574\u914d\u5bf9\u6837\u672c\u3002"
  ),
  incomplete_samples = c(
    "Samples without a complete pair in this comparison: %s.",
    "\u672c\u6b21\u6bd4\u8f83\u8df3\u8fc7\u672a\u5b8c\u6574\u914d\u5bf9\u7684\u6837\u672c\uff1a%s\u3002"
  ),
  expression_invalid = c(
    "Expression must contain finite, non-negative numbers. Check gene '%s' in sample '%s'.",
    "\u8868\u8fbe\u503c\u5fc5\u987b\u4e3a\u6709\u9650\u7684\u975e\u8d1f\u6570\u3002\u8bf7\u68c0\u67e5\u6837\u672c\u300c%2$s\u300d\u7684\u57fa\u56e0\u300c%1$s\u300d\u3002"
  ),
  fractional_argument = c(
    "Set allow_fractional_counts to TRUE or FALSE.",
    "\u8bf7\u5c06 allow_fractional_counts \u8bbe\u4e3a TRUE \u6216 FALSE\u3002"
  ),
  fractional_detected = c(
    "The expression file contains fractional counts. Confirm they are raw counts.",
    "\u8868\u8fbe\u77e9\u9635\u542b\u5c0f\u6570\u3002\u8bf7\u786e\u8ba4\u8fd9\u4e9b\u503c\u786e\u5b9e\u662f\u539f\u59cb counts\u3002"
  ),
  fractional_declined = c(
    "Fractional counts found. Check the units, or set allow_fractional_counts = TRUE.",
    "\u53d1\u73b0\u5c0f\u6570\u8ba1\u6570\u3002\u8bf7\u68c0\u67e5\u6570\u636e\u5355\u4f4d\uff0c\u6216\u786e\u8ba4\u540e\u8bbe\u7f6e allow_fractional_counts = TRUE\u3002"
  ),
  path_required = c(
    "Supply one path for the %s file.",
    "\u8bf7\u63d0\u4f9b\u4e00\u4e2a%s\u6587\u4ef6\u8def\u5f84\u3002"
  ),
  excel_csv = c(
    "Save the %s sheet as CSV. See tutorial chapter 19: %s",
    "\u8bf7\u5c06%s\u53e6\u5b58\u4e3a CSV\u3002\u53c2\u89c1\u6559\u7a0b\u7b2c 19 \u7ae0\uff1a%s"
  ),
  file_type = c(
    "Choose a CSV, TSV or tab-delimited TXT file for %s.",
    "\u8bf7\u9009\u62e9 CSV\u3001TSV \u6216\u5236\u8868\u7b26\u5206\u9694\u7684 TXT \u4f5c\u4e3a%s\u6587\u4ef6\u3002"
  ),
  file_missing = c("Cannot find the %s file: %s", "\u627e\u4e0d\u5230%s\u6587\u4ef6\uff1a%s"),
  unmatched_quote = c("Check for an unmatched double quote.",
                      "\u8bf7\u68c0\u67e5\u53cc\u5f15\u53f7\u662f\u5426\u6210\u5bf9\u3002"),
  file_unreadable = c(
    "Could not read the %s file. %s",
    "\u65e0\u6cd5\u8bfb\u53d6%s\u6587\u4ef6\u3002\u8be6\u7ec6\u4fe1\u606f\uff1a%s"
  ),
  file_encoding = c(
    "The %s file contains invalid UTF-8. Save it as CSV UTF-8 and try again. See chapter 19 at %s",
    "%s\u6587\u4ef6\u542b\u6709\u65e0\u6548\u7684 UTF-8 \u5b57\u7b26\u3002\u8bf7\u53e6\u5b58\u4e3a CSV UTF-8 \u540e\u91cd\u8bd5\u3002\u53c2\u89c1\u7b2c 19 \u7ae0 %s"
  ),
  file_empty = c(
    "The %s file contains no data rows. If you saved the CSV in Excel, follow tutorial chapter 19 to save it as CSV UTF-8: %s",
    "%s\u6587\u4ef6\u6ca1\u6709\u6570\u636e\u884c\u3002\u5982\u679c\u662f\u7528 Excel \u4fdd\u5b58\u7684 CSV\uff0c\u8bf7\u6309\u7b2c 19 \u7ae0\u53e6\u5b58\u4e3a CSV UTF-8\uff1a%s"
  ),
  edgeR_required = c(
    "Install edgeR with BiocManager::install('edgeR') to process raw counts.",
    "\u5904\u7406\u539f\u59cb counts \u9700\u8981\u5b89\u88c5 edgeR\u3002\u8bf7\u8fd0\u884c BiocManager::install('edgeR')\u3002"
  ),
  empty_library = c(
    "Each sample needs a positive count total.",
    "\u6bcf\u4e2a\u6837\u672c\u7684 counts \u603b\u548c\u5fc5\u987b\u5927\u4e8e\u96f6\u3002"
  ),
  all_genes_filtered = c(
    "No genes passed low-expression filtering.",
    "\u6ca1\u6709\u57fa\u56e0\u901a\u8fc7\u4f4e\u8868\u8fbe\u8fc7\u6ee4\u3002"
  ),
  empty_after_filter = c(
    "A sample has no counts after gene filtering. Check the input file.",
    "\u8fc7\u6ee4\u57fa\u56e0\u540e\uff0c\u81f3\u5c11\u4e00\u4e2a\u6837\u672c\u7684 counts \u603b\u548c\u4e3a\u96f6\u3002\u8bf7\u68c0\u67e5\u8f93\u5165\u6587\u4ef6\u3002"
  ),
  output_required = c(
    "Supply one output directory path.",
    "\u8bf7\u63d0\u4f9b\u4e00\u4e2a\u8f93\u51fa\u76ee\u5f55\u8def\u5f84\u3002"
  ),
  output_exists = c(
    "The output directory already exists: %s. Choose a new one.",
    "\u8f93\u51fa\u76ee\u5f55\u5df2\u5b58\u5728\uff1a%s\u3002\u8bf7\u6307\u5b9a\u4e00\u4e2a\u65b0\u76ee\u5f55\u3002"
  ),
  output_parent_failed = c(
    "Could not create the parent directory for the output: %s",
    "\u65e0\u6cd5\u521b\u5efa\u8f93\u51fa\u7684\u4e0a\u7ea7\u76ee\u5f55\uff1a%s"
  ),
  output_stage_failed = c(
    "Could not create an output folder beside %s.",
    "\u65e0\u6cd5\u5728 %s \u65c1\u521b\u5efa\u7ed3\u679c\u76ee\u5f55\u3002"
  ),
  output_save_failed = c(
    "Could not save results to %s. Choose a new, writable directory.",
    "\u65e0\u6cd5\u5c06\u7ed3\u679c\u4fdd\u5b58\u5230 %s\u3002\u8bf7\u6307\u5b9a\u4e00\u4e2a\u65b0\u7684\u53ef\u5199\u76ee\u5f55\u3002"
  ),
  processing = c(
    "Preparing the expression matrix.",
    "\u6b63\u5728\u51c6\u5907\u8868\u8fbe\u77e9\u9635\u3002"
  ),
  fitting = c("Fitting pathways.", "\u6b63\u5728\u62df\u5408\u901a\u8def\u3002"),
  rendering = c(
    "Creating plots and saving results.",
    "\u6b63\u5728\u51fa\u56fe\u5e76\u4fdd\u5b58\u7ed3\u679c\u3002"
  ),
  export_optional = c(
    "Install export to also save PPTX files.",
    "\u5b89\u88c5 export \u540e\u4f1a\u540c\u65f6\u8f93\u51fa PPTX\u3002"
  ),
  fit_failed = c(
    "Could not fit the pathways. %s",
    "\u65e0\u6cd5\u62df\u5408\u901a\u8def\u3002\u8bf7\u68c0\u67e5\u8868\u8fbe\u503c\u5355\u4f4d\u3001\u7269\u79cd\u548c\u57fa\u56e0 ID \u7c7b\u578b\u3002\u8be6\u7ec6\u4fe1\u606f\uff1a%s"
  ),
  results = c("Results: %s", "\u7ed3\u679c\u76ee\u5f55\uff1a%s"),
  comparison_summary = c(
    "Comparison: %s minus %s. %s: %s samples. %s: %s samples.",
    "\u6bd4\u8f83\u65b9\u5411\uff1a%s \u51cf %s\u3002%s\uff1a%s \u4e2a\u6837\u672c\u3002%s\uff1a%s \u4e2a\u6837\u672c\u3002"
  ),
  pair_summary = c(
    " %s complete pairs.",
    " \u5171\u6709 %s \u5bf9\u5b8c\u6574\u914d\u5bf9\u6837\u672c\u3002"
  ),
  genes_summary = c(
    "Genes retained after input filtering: %s. Genes used in the fit: %s.",
    "\u8f93\u5165\u8fc7\u6ee4\u540e\u4fdd\u7559 %s \u4e2a\u57fa\u56e0\u3002\u5b9e\u9645\u53c2\u4e0e\u62df\u5408\u7684\u57fa\u56e0\u4e3a %s \u4e2a\u3002"
  ),
  rerun = c(
    "Run run_record.R to repeat these choices without dialogs.",
    "\u8fd0\u884c run_record.R \u53ef\u6cbf\u7528\u8fd9\u4e9b\u9009\u9879\uff0c\u65e0\u9700\u518d\u6b21\u70b9\u51fb\u5f39\u7a97\u3002"
  ),
  record_title = c(
    "# Repeat the bulk analysis with the original input files.",
    "# \u6cbf\u7528\u539f\u59cb\u8f93\u5165\u6587\u4ef6\u91cd\u8dd1 bulk \u5206\u6790\u3002"
  ),
  record_output = c(
    "# A fresh output directory is created beside the expression file.",
    "# \u4f1a\u5728\u8868\u8fbe\u77e9\u9635\u6587\u4ef6\u65c1\u521b\u5efa\u65b0\u7684\u7ed3\u679c\u76ee\u5f55\u3002"
  ),
  record_seed = c(
    "# The fit uses seed 1. See sessionInfo.txt for package versions.",
    "# \u968f\u673a\u79cd\u5b50\u4e3a 1\u3002\u8f6f\u4ef6\u5305\u7248\u672c\u89c1 sessionInfo.txt\u3002"
  ),
  record_sets = c("# Original gene-set source: %s. Replay uses gene_sets_used.rds.",
                  "# \u539f\u59cb\u57fa\u56e0\u96c6\u6765\u6e90\uff1a%s\u3002\u91cd\u8dd1\u4f7f\u7528 gene_sets_used.rds\u3002")
)
