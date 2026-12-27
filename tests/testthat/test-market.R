test_that("market labels wrap without shortening their underlying IDs", {
  name <- "REACTOME_ANTIGEN_PRESENTATION_FOLDING_ASSEMBLY_AND_PEPTIDE_LOADING_OF_CLASS_I_MHC"
  d <- data.frame(id = c(name, "HALLMARK_DNA_REPAIR"), x = c(.2, -.4), y = c(.3, -.2))
  p <- ps_render_market(d, x = "x", y = "y", item = "id", highlight = name)
  layer <- Filter(function(x) inherits(x$geom, "GeomTextRepel"), p$layers)[[1L]]
  label <- rlang::eval_tidy(layer$mapping$label, data = p$data)[[1L]]
  expect_identical(p$data$.ps_market_label[1L], name)
  expect_lte(max(nchar(strsplit(label, "\n")[[1L]])), 35L)
  expect_identical(gsub("\n", " ", label), unname(.ps_ph_short_component_names(name)))
})

test_that("quadrants preserve boundaries and missing coordinates", {
  x <- c(q1 = 0.1, q2 = -0.1, q3 = -0.1, q4 = 0.1,
         x_edge = 0.01, y_edge = 1, zero = 0, infinite = Inf,
         missing = NA_real_, nan = NaN)
  y <- c(1, 1, -1, -1, -1, -0.01, 1, 1, 1, 1)

  expect_identical(
    .ps_aq_label_quadrants(x, y),
    c("Q1", "Q2", "Q3", "Q4", rep("boundary", 3L), rep(NA_character_, 3L))
  )
  expect_identical(.ps_aq_label_quadrants(numeric(), numeric()), character())
  error <- tryCatch(.ps_aq_label_quadrants(1, 1, x_tol = -1), error = identity)
  expect_identical(class(error), c("simpleError", "error", "condition"))
  expect_identical(conditionMessage(error), "`x_tol` must be one non-negative finite number.")
})

test_that("market targets distinguish omitted, empty and fixed exclusions", {
  coords <- data.frame(target = LETTERS[1:5], dShare = c(-2, -1, 0, 1, 2),
                       dStrength = c(-0.5, -0.3, 0.1, 0.25, 0.7))
  targets <- c("D", "B", "D")
  weights <- c(E = 5, B = 2, D = 4, A = 1, C = 3)
  separate <- .ps_mr_market_residual(coords, targets, reference_weights = weights)
  shared <- .ps_mr_market_residual(coords, targets, exclude = character(),
                                   reference_weights = weights)
  fixed <- .ps_mr_market_residual(coords, targets, exclude = targets,
                                  reference_weights = weights)

  expect_identical(separate$target, targets)
  expect_identical(separate$excluded, targets)
  expect_identical(separate$n_market, rep(4L, 3L))
  expect_identical(shared$excluded, rep("", 3L))
  expect_identical(shared$n_market, rep(5L, 3L))
  expect_identical(fixed$excluded, rep("D;B;D", 3L))
  expect_identical(fixed$n_market, rep(3L, 3L))
  expect_identical(shared$weight, c(4, 2, 4))
  expect_identical(shared$weight_source, rep("provided", 3L))
  expect_identical(shared$alpha, shared$dStrength - shared$market_expected)

  error <- tryCatch(
    .ps_mr_market_residual(coords, "A", exclude = coords$target[1:4]),
    error = identity
  )
  expect_identical(class(error), c("simpleError", "error", "condition"))
  expect_identical(conditionMessage(error),
                   "Need >= 2 pathways left after exclusion to fit the market; got 1.")
})

test_that("alpha matches the reference value", {
  expect_equal(small_alpha()$table$alpha[2], -0.0666666666666667, tolerance = 1e-10)
})

test_that("saved coordinates use the standard quadrant boundary band", {
  points <- data.frame(dx = c(0.005, 0.03, -0.04), alpha = c(0.2, 0.01, 0.2))
  plot <- ps_render_market(points, "dx", "alpha", view = "quadrant")

  expect_identical(plot$data$.ps_market_quadrant, c("Boundary band", "Boundary band", "Clean Cut"))
  expect_identical(plot$data$dx, points$dx)
  expect_identical(plot$data$alpha, points$alpha)
  labels <- Filter(function(layer) inherits(layer$geom, "GeomText"), plot$layers)
  expect_length(labels, 1L)
  expect_identical(labels[[1L]]$aes_params$label,
    c("Double Down", "Clean Cut", "Cash Drag", "Value Trap"))
})

test_that("quadrant highlights override automatic colors and yield to explicit colors", {
  points <- data.frame(
    name = c("A", "B", "C"), category = c("focus", "other", "other"),
    dx = c(0.2, 0.3, 0.4), alpha = c(0.4, 0.6, 0.8)
  )
  render <- function(...) {
    ps_render_market(points, "dx", "alpha", item = "name", view = "quadrant", ...)
  }
  focus <- yting_palette("accent")[["focus"]]
  quadrant <- yting_palette("quadrant")[["Double Down"]]
  grey <- yting_palette("grey")[[3]]
  highlighted <- render(highlight = "A")
  point_layer <- which(vapply(highlighted$layers,
    function(layer) inherits(layer$geom, "GeomPoint"), logical(1)))
  drawn <- ggplot2::ggplot_build(highlighted)$data[[point_layer]]

  expect_identical(drawn$colour, c(focus, quadrant, quadrant))
  expect_identical(highlighted$data$.ps_market_label, c("A", NA_character_, NA_character_))
  expect_identical(render(highlight = "A", colors = c(A = "#123456"))$data$.ps_market_color,
    c("#123456", grey, grey))
  grouped <- render(highlight = "A", color_by = "category",
    colors = c(focus = "#123456", A = "#ABCDEF"))
  expect_identical(grouped$data$.ps_market_color, c("#123456", grey, grey))
  expect_identical(render(highlight = "A", color_by = "category")$data$.ps_market_color,
    c(focus, grey, grey))
})

test_that("quadrant tolerances set both classification and shaded boundaries", {
  points <- data.frame(dx = c(-0.2, 0, 0.3, -0.3, 0.3, Inf),
    alpha = c(0.7, 0.3, 0, 0.7, 0.05, 0.2))
  custom <- ps_render_market(points, "dx", "alpha", view = "quadrant",
    x_tolerance = 0.2, y_tolerance = 0)
  expect_identical(custom$data$.ps_market_quadrant,
    c(rep("Boundary band", 3L), "Clean Cut", "Double Down"))
  expect_identical(custom$data$.ps_market_x, points$dx[1:5])
  expect_identical(custom$data$.ps_market_y, points$alpha[1:5])

  rect_layers <- which(vapply(custom$layers,
    function(layer) inherits(layer$geom, "GeomRect"), logical(1)))
  bands <- tail(ggplot2::ggplot_build(custom)$data[rect_layers], 2L)
  expect_identical(c(bands[[1L]]$xmin, bands[[1L]]$xmax), c(-0.2, 0.2))
  expect_identical(c(bands[[2L]]$ymin, bands[[2L]]$ymax), c(0, 0))

  error <- tryCatch(ps_render_market(points, "dx", "alpha", view = "quadrant",
    y_tolerance = Inf), error = identity)
  expect_s3_class(error, "simpleError")
  expect_match(conditionMessage(error), "must be one non-negative finite number", fixed = TRUE)
})


test_that("changing sparse support reevaluates sparse market coordinates", {
  points <- data.frame(
    target = LETTERS[1:6], dShare = c(-0.4, -0.2, -0.1, 0.1, 0.2, 0.4),
    dStrength = c(-0.5, -0.2, -0.15, 0.1, 0.3, 0.5),
    n_nonzero = c(4, 4, 12, 12, 12, 12), n_units = 20,
    status = c("too_sparse", "too_sparse", "ok", "ok", "ok",
               "not_evaluable_constant_raw_activity")
  )
  ordinary <- ps_alpha_from_coordinates(points)
  relaxed <- ps_alpha_from_coordinates(points, sparse_min_nonzero = 4)
  expect_named(relaxed, c("table", "settings"))
  expect_identical(ordinary$table$status[1:2], rep("too_sparse", 2L))
  expect_identical(ordinary$table$alpha[1:2], c(NA_real_, NA_real_))
  expect_equal(ordinary$table$n_market, rep(3, 6L))
  expect_identical(relaxed$table$status[1:2], c("ok", "ok"))
  expect_true(all(is.finite(relaxed$table$alpha[1:2])))
  expect_identical(relaxed$table$status[6L], "not_evaluable_constant_raw_activity")
  expect_equal(relaxed$table$n_market, rep(5, 6L))

  saved <- points
  saved$status[2L] <- "not_evaluable_sparse"
  expect_identical(ps_alpha_from_coordinates(saved), ordinary)
  expect_identical(ps_alpha_from_coordinates(saved, sparse_min_nonzero = 4), relaxed)
})

test_that("a new reference reevaluates market plot failures", {
  retry <- rep(c("too_few_reference_points", "reference_fit_failed"), each = 2L)
  blocked <- c("not_evaluable_insufficient_finite_activity", "not_evaluable_constant_raw_activity",
                "too_few_market_points", "market_fit_failed")
  points <- data.frame(
    target = LETTERS[1:8], dShare = seq(-0.4, 0.3, by = 0.1),
    dStrength = c(-0.5, -0.2, -0.15, 0.1, 0.3, 0.5, 0.6, 0.7),
    n_nonzero = 12, n_units = 20, status = c(retry, blocked)
  )
  result <- ps_alpha_from_coordinates(points)$table
  expect_identical(result$status, c(rep("ok", 4L), blocked))
  expect_true(all(is.finite(result$alpha[1:4])))
  expect_identical(result$alpha[5:8], rep(NA_real_, 4L))
  expect_equal(result$n_market, rep(4, 8L))
})

test_that("an alpha near an axis and a strength at the limit have distinct statuses", {
  ids <- paste0("s", seq_len(20L))
  t <- c(rep(0, 10L), rep(1, 10L))
  activity <- cbind(A = 1 + t, B = 2 + rep(c(0, 1), 10L),
                    C = 1 + seq_along(t) %% 5 / 10, D = 3 + rev(t))
  rownames(activity) <- ids
  metadata <- data.frame(group = ifelse(t, "treat", "ctrl"), row.names = ids)
  fit <- structure(list(analysis_activity = activity, analysis_metadata = metadata,
    fit = list(component_roles = data.frame(component = colnames(activity), role = "known"))),
    class = c("psobj", "list"))
  table <- ps_market_plot(fit, metadata, group.by = "group", group.1 = "treat",
    group.2 = "ctrl", control_total_load = FALSE, alpha = TRUE, output = "table",
    market_model = "lm", market_weighting = "uniform", x_tolerance = 100)
  status <- setNames(table$status, table$Pathway)
  expect_identical(status[["A"]], "delta_at_limit")
  expect_identical(status[["B"]], "near_axis")
})
