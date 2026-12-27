test_that("single Share previews replay selected groups and exclude other samples", {
  activity <- rbind(s1 = c(A = 4, B = 1), s2 = c(1, 1), s3 = c(3, 2))
  psobj <- list(fit = list(raw_activity_matrix = activity))
  meta <- data.frame("Arm ID" = c("A / 1", "B", NA), row.names = rownames(activity), check.names = FALSE)
  contrast <- list(group.by = "Arm ID", group.2 = "B", group.1 = "A / 1")
  tr <- .ps_qb_text("en")
  for (kind in c("stack", "ledger")) {
    palette <- if (kind == "ledger") "color4"
    view <- .ps_qb_single_plot(psobj, meta, contrast, kind, NULL, 2L, palette, tr)
    replay <- new.env()
    eval(parse(text = view$lines), envir = replay)
    expect_identical(levels(view$p$data$Group), c("B", "A / 1"))
    expect_identical(view$p$data, replay$p$data)
    expect_equal(ggplot2::ggplot_build(view$p)$data, ggplot2::ggplot_build(replay$p)$data)
  }
})

test_that("single-plot cancellation keeps the comparison and saved statistics replay", {
  run <- quick_bulk_test_inputs("log2")
  ids <- colnames(run$input)
  meta <- data.frame("Study ID" = ids, Group = rep(c("Pre", "Post", "Later"), each = 2L),
                     patient_id = ids, note = c(NA, NA, "3", "4", "5", "6"), check.names = FALSE)
  utils::write.table(meta, run$args$metadata, sep = "\t", na = "", row.names = FALSE)
  run$args$plots <- character()
  run$args$group.1 <- run$args$group.2 <- NULL
  fit <- suppressMessages(do.call(ps_quick_bulk, run$args))
  expect_identical(rownames(fit$psobj$analysis_activity), ids)

  cancel <- c("single_path", "top_title", "style_title", "sample_test_title",
              "palette_title", "preview_title", "next_title")
  menu <- 0L
  preview <- NULL
  save <- .ps_qb_save_single
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, preselect = NULL, allow_cancel = FALSE) {
      if (key == "single_title") {
        menu <<- menu + 1L
        if (menu > length(cancel)) return(character())
        if (cancel[menu] == "top_title") return(choices[1L])
        return(choices[2L])
      }
      if (menu > 0L && key == cancel[menu]) {
        expect_true(allow_cancel)
        return(character())
      }
      switch(key, reference_title = "Pre", comparison_title = "Later",
             sample_test_title = "Wilcoxon rank-sum - BH q", choices[1L])
    },
    .ps_qb_save_single = function(view, ...) {
      preview <<- view
      save(view, ...)
    },
    .package = "PathwaySpectra"
  )

  open_pdf <- if (.ps_qb_quartz()) {
    .ps_qb_quartz_pdf
  } else if (capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    grDevices::pdf
  }
  devices <- grDevices::dev.list()
  open_pdf(tempfile(fileext = ".pdf"))
  preview_device <- grDevices::dev.cur()
  if (preview_device == 1L || preview_device %in% devices) {
    stop("Could not open a PDF device for the plot preview.")
  }
  on.exit(grDevices::dev.off(preview_device), add = TRUE)
  .ps_qb_single(fit$psobj, fit$metadata, "Study ID", "Group",
                fit$fit_rds, .ps_qb_text("en"), "en", pptx = FALSE)
  expect_identical(grDevices::dev.cur(), preview_device)
  expect_equal(menu, length(cancel) + 1L)
  folder <- list.files(fit$output_dir, "^PS_plot_activity_samples_", full.names = TRUE)
  expect_length(folder, 1L)
  expect_setequal(list.files(folder), c("metadata.csv", "plot.png", "plot.pdf",
                                        "replot.R", "statistics.csv"))
  replay <- new.env()
  source(file.path(folder, "replot.R"), local = replay, encoding = "UTF-8")
  expect_equal(replay$p$data, preview$p$data)
  expect_equal(attr(replay$p, "ps_data"), preview$statistics)
  expect_setequal(attr(replay$p, "ps_plot_data")$unit_id, ids[c(1, 2, 5, 6)])
  expect_true(all(is.na(replay$meta$note[1:2])))
  saved <- utils::read.csv(file.path(folder, "statistics.csv"))
  expect_equal(saved$p_value, preview$statistics$p_value)
  expect_equal(saved$q_value, preview$statistics$q_value)
  expect_true(any(is.finite(saved$p_value)))
})

test_that("single plots use the initial comparison and allow a new one", {
  run <- quick_bulk_test_inputs("log2")
  ids <- colnames(run$input)
  meta <- data.frame(
    "Study ID" = ids, Group = rep(c("Pre", "Post"), each = 3L),
    Subject = c(1, 2, 3, 1, 2, 4), check.names = FALSE
  )
  utils::write.table(meta, run$args$metadata, sep = "\t", row.names = FALSE)
  run$args$plots <- character()
  fit <- suppressMessages(do.call(ps_quick_bulk, run$args))

  quick_bulk <- ps_quick_bulk
  environment(quick_bulk) <- list2env(
    list(interactive = function() TRUE), parent = environment(quick_bulk)
  )
  call <- list(
    fit_rds = fit$fit_rds, metadata = run$args$metadata, group.2 = "Post",
    group.1 = "Pre", paired_by = "Subject", pathway = "B", language = "en"
  )
  menus <- character()
  previews <- list()
  preselected <- character()
  draw <- .ps_qb_single_plot
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, preselect = NULL, allow_cancel = FALSE) {
      menus <<- c(menus, key)
      if (key == "single_path") preselected <<- c(preselected, preselect)
      switch(key,
        group_title = "Group",
        reference_title = "Pre",
        comparison_title = "Post",
        single_title = if (sum(menus == "single_title") <= 2L) choices[2L] else character(),
        single_path = if (length(previews) || is.null(preselect)) "A" else preselect,
        preview_title = if (length(previews) == 1L) tr("save_plot") else tr("exit"),
        next_title = tr("new_groups"),
        choices[1L]
      )
    },
    .ps_qb_single_plot = function(psobj, meta, contrast, kind, path, ...) {
      view <- draw(psobj, meta, contrast, kind, path, ...)
      previews[[length(previews) + 1L]] <<- list(
        contrast = contrast, path = path, samples = rownames(meta), view = view
      )
      view
    },
    .package = "PathwaySpectra"
  )

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  suppressMessages(do.call(quick_bulk, call))
  expect_length(previews, 2L)
  expect_identical(
    menus[menus %in% c("group_title", "reference_title", "comparison_title", "paired_title")],
    c("group_title", "group_title", "reference_title", "comparison_title", "paired_title")
  )
  expect_identical(preselected, c("B", "B"))
  expect_identical(previews[[1L]]$contrast, list(
    group.by = "Group", group.2 = "Post", group.1 = "Pre", paired_by = "Subject"
  ))
  expect_identical(previews[[1L]]$path, "B")
  expect_identical(previews[[1L]]$samples, ids[c(1, 2, 4, 5)])
  expect_identical(previews[[2L]]$contrast, list(
    group.by = "Group", group.2 = "Pre", group.1 = "Post", paired_by = NULL
  ))
  expect_identical(previews[[2L]]$path, "A")
  expect_identical(previews[[2L]]$samples, ids)

  folder <- list.files(fit$output_dir, "^PS_plot_activity_samples_", full.names = TRUE)
  expect_length(folder, 1L)
  replay <- new.env()
  source(file.path(folder, "replot.R"), local = replay, encoding = "UTF-8")
  expect_equal(replay$p$data, previews[[1L]]$view$p$data)
  expect_equal(attr(replay$p, "ps_data"), attr(previews[[1L]]$view$p, "ps_data"))
})

test_that("single plots remember the test choice after a donor conflict", {
  fit <- fit_small_bulk()
  ids <- rownames(fit$analysis_activity)
  meta <- data.frame(
    id = ids, arm = rep(c("Pre", "Post"), each = 3L),
    donor = rep(letters[1:3], 2L), wrong = c(1:3, 2, 3, 1),
    row.names = ids
  )
  defaults <- tests <- character()
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, preselect = NULL, ...) {
      switch(key,
        single_title = choices[2L],
        paired_title = tr("yes"),
        pair_title = "donor",
        sample_test_title = {
          defaults <<- c(defaults, preselect)
          tr("no_test")
        },
        preview_title = tr(c("new_groups", "same_groups", "exit")[length(tests)]),
        choices[1L]
      )
    },
    .ps_qb_single_plot = function(psobj, meta, contrast, kind, path, top, palette,
                                  tr, style, sample_test, sample_fdr) {
      tests <<- c(tests, sample_test)
      list(p = NULL)
    },
    .package = "PathwaySpectra"
  )
  invisible(capture.output(suppressMessages(
    .ps_qb_single(fit, meta, "id", "arm", NULL, .ps_qb_text("en"), "en",
                  sample_test = "wilcoxon", sample_fdr = TRUE,
                  group.2 = "Pre", group.1 = "Post", paired_by = "wrong")
  )))
  expect_identical(defaults, c("Wilcoxon signed-rank - BH q", "No test"))
  expect_identical(tests, rep("none", 3L))
})

test_that("the reference menu excludes an explicit comparison group", {
  meta <- data.frame(
    Sample = letters[1:6], Group = rep(c("Post", "Other", "Pre"), each = 2L)
  )
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, ...) {
      expect_identical(key, "reference_title")
      expect_identical(choices, c("Other", "Pre"))
      "Pre"
    },
    .package = "PathwaySpectra"
  )
  expect_message(
    comparison <- .ps_qb_contrast(meta, "Sample", "Group", .ps_qb_text("en"), group.1 = "Post"),
    "No pairing column is available"
  )
  expect_identical(comparison$group.1, "Post")
  expect_identical(comparison$group.2, "Pre")
  expect_null(comparison$paired_by)
})

test_that("quadrants require a Known coordinate and explain sparse alpha", {
  coords <- data.frame(role = c("known", "unknown"), dShare = 1, plot_y = c(NA, 1),
                       alpha_status = c("too_sparse", "ok"), sparse_threshold = 10)
  zh <- .ps_qb_text("zh")
  note <- .ps_qb_market_note(coords, TRUE, zh)
  expect_match(note, "Activity.*10.*\u03b4")
  expect_false(grepl("too_sparse", note))
  coords$plot_y[1] <- 0
  expect_length(.ps_qb_market_note(coords, TRUE, zh), 0L)
})

test_that("oversize windows shrink proportionally and explicit dimensions stay validated", {
  tr <- .ps_qb_text("en")
  grDevices::pdf(NULL, width = 30, height = 15)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_message(size <- .ps_qb_resize_plot(tr, function(...) ""), "50 cm")
  expect_equal(size * 2.54, c(50, 25))
  expect_error(.ps_qb_resize_plot(tr, function(...) "60 30"), "1 to 50")
})

test_that("cancelling a new comparison or choosing a constant column keeps the previous contrast", {
  meta <- data.frame(id = letters[1:4], group = rep(c("Pre", "Post"), each = 2), batch = "one")
  rownames(meta) <- meta$id
  previews <- list()
  testthat::local_mocked_bindings(
    ps_pathways = function(...) "A",
    .ps_qb_subset_fit = function(...) list(),
    .ps_qb_mac = function() FALSE,
    .ps_qb_graphics_enabled = function() FALSE,
    .ps_qb_console_choice = function(tr, choices, preselect) {
      i <<- i + 1L
      if (i > length(answers)) stop("Unexpected menu")
      choices[answers[i]]
    },
    .ps_qb_single_plot = function(psobj, meta, contrast, ...) {
      previews[[length(previews) + 1L]] <<- list(contrast, rownames(meta))
      list(p = NULL)
    },
    .package = "PathwaySpectra"
  )
  # Change groups, cancel at the reference menu, then try the constant column.
  answers <- c(1, 1, 1, 4, 1, 1, 0, 1, 1, 1, 4, 1, 2, 1, 1, 1, 5)
  i <- 0L
  invisible(capture.output(suppressMessages(
    .ps_qb_single(list(), meta, "id", "group", NULL, .ps_qb_text("en"), "en",
                  group.2 = "Pre", group.1 = "Post", ask_pair = FALSE)
  )))
  expected <- list(group.by = "group", group.2 = "Pre", group.1 = "Post", paired_by = NULL)
  expect_identical(previews, rep(list(list(expected, meta$id)), 3L))
  expect_equal(i, length(answers))
})

test_that("preview slides use the selected size and preserve the active device", {
  skip_if_not_installed("export")
  grDevices::pdf(NULL)
  active <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(active), add = TRUE)
  file <- tempfile(fileext = ".pptx")
  p <- ggplot2::ggplot(mtcars, ggplot2::aes(mpg, wt)) + ggplot2::geom_point()
  .ps_qb_write_pptx(p, file, c(5, 3))
  expect_identical(grDevices::dev.cur(), active)
  slide <- "ppt/slides/slide1.xml"
  expect_true(slide %in% utils::unzip(file, list = TRUE)$Name)
  xml <- paste(readLines(unz(file, slide), warn = FALSE), collapse = "")
  expect_match(xml, "<p:sp>")
})

test_that("a missing or failed slide export keeps the other preview files", {
  save <- .ps_qb_save_single
  available <- FALSE
  environment(save) <- list2env(list(
    requireNamespace = function(...) available,
    .ps_qb_write_pptx = function(plot, file, size) {
      writeLines("partial", file)
      stop("test export failure")
    }
  ), parent = environment(save))
  dir <- tempfile()
  dir.create(dir)
  fit <- file.path(dir, "fit.rds")
  saveRDS(NULL, fit)
  view <- list(p = ggplot2::ggplot(), size = c(4, 3))
  tr <- .ps_qb_text("en")
  meta <- data.frame(id = "s1")
  expect_message(save(view, fit, meta, "id", "missing", tr), "PowerPoint requires export")
  available <- TRUE
  expect_message(save(view, fit, meta, "id", "failed", tr, TRUE), "test export failure")
  for (folder in list.dirs(dir, recursive = FALSE)) {
    expect_setequal(list.files(folder), c("plot.png", "plot.pdf", "metadata.csv", "replot.R"))
    replay <- readLines(file.path(folder, "replot.R"), encoding = "UTF-8")
    expect_true(any(grepl("width = 4, height = 3", replay, fixed = TRUE)))
  }
})
