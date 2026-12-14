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

  grDevices::cairo_pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  .ps_qb_single(fit$psobj, fit$metadata, "Study ID", "Group",
                fit$fit_rds, .ps_qb_text("en"), "en")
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
