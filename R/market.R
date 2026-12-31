#####################################################
############## Market plots and labels ##############
#####################################################

#' Share and adjusted Activity quadrants
#'
#' @param psobj A `psobj`, a validated [ps_aggregate_units()] result,
#'   or a saved result returned by
#'   `ps_market_plot(..., output = "both")`. For a saved result, omit metadata
#'   and contrast arguments; no coordinates or market model are recalculated.
#' @param metadata Metadata for independent analysis units or their cells.
#' @param group.by Metadata column defining the groups.
#' @param group.1,group.2 Explicit single comparison and reference levels.
#'   Supply both levels. Differences are `group.1 - group.2`.
#' @param alpha If `FALSE`, plot Share difference (percentage
#'   points) against Cliff's delta of adjusted Activity without fitting a market.
#'   If `TRUE`, fit one common market including each eligible target and report
#'   point-only excess return alpha, the observed adjusted Activity contrast minus
#'   market expectation E. [ps_alpha_exclude_target()] is an optional diagnostic only.
#' @param palette Optional Q1-Q4 named or positional color vector.
#'   Categorical catalog selectors (`"color1"` through `"color10"`) cannot
#'   be used for directional quadrants. `NULL` uses PathwaySpectra's
#'   directional quadrant colors.
#' @param output Return the plot, its complete pathway table, or both.
#' @param control_total_load If `TRUE` (default), calculate `dStrength` (Cliff's
#'   delta of adjusted Activity)
#'   from residuals of `asinh(rawActivity) ~ log1p(sum(explicit Known
#'   rawActivity))` within the requested two-group contrast. Equal Activity
#'   and Known load give equal residuals. `dShare` remains the unadjusted
#'   difference in mean allocation relative to total Known
#'   Activity, in percentage points.
#'   Constant Known load needs no correction and is recorded as
#'   `not_needed_constant_load`. If `FALSE`, use Cliff's delta of raw Activity.
#' @param ... Named controls. See Sparse support for `sparse_min_nonzero`
#'   and `sparse_min_fraction`. Other controls include `market_model`,
#'   `market_weighting` (`"theil_sen"` allows only `"uniform"`),
#'   `top_per_quadrant` (or `top_per_quad`), `label_unknown_top_n`,
#'   `label_size = 2.7`, `point_size = 2.2`, `x_tolerance`, `y_tolerance`, and `title`.
#'   Visual controls also include `size_by = "none"` or `"abs_alpha"`,
#'   `point_size_range = c(1.8, 6)`, `show_residual_segments = FALSE`, and
#'   `label_format = "id"` or `"pretty"`. Pretty labels (the default) abbreviate standard
#'   Hallmark names without changing pathway IDs.
#'   The rendering device supplies the text extents and panel dimensions for label placement.
#'   Lines connect the labels to their points. When point size encodes absolute alpha,
#'   the largest plotted size determines the clearance. Redraws use the current
#'   default sizes when the saved result has no custom sizes. An explicit size takes precedence.
#'   Additional exact IDs in `label_pathways` are labeled wherever their coordinates are finite, including points in the boundary band.
#'   Saved-result redraw accepts only visual controls, not model or tolerance
#'   changes. Stored alpha and boundary states remain unchanged.
#' @section Sparse support:
#' Alpha support defaults to at least `max(10, 0.05 * n)` strictly positive
#' raw coefficients (`H > 0`) before transformation or load adjustment.
#' Here `n` is the total number of units across both selected groups. With
#' fewer than 10 units, the default cutoffs leave no market expectation E or
#' excess return alpha. The two-group comparison requires at least two units
#' in each group.
#' Sparse Known programs retain `dShare` and `dStrength`. They are excluded
#' from the market fit and have missing market expectations and alpha. Constant
#' or non-finite Activity can take precedence in the status fields. The support
#' columns report the count rule independently. Too few eligible programs for
#' the market fit yield missing alpha with a recorded reason.
#' Override the defaults through `...` with `sparse_min_nonzero` (default
#' `10`) and `sparse_min_fraction` (default `0.05`). A program meeting the
#' cutoff passes the support check. Set both cutoffs to zero to skip this check.
#' Redraws use saved support counts and alpha values.
#' @details Point colors follow the stored quadrant classifications. Corner names
#'   are displayed only when `alpha = TRUE`. The shaded boundary band around
#'   the axes uses the recorded tolerances (0.01 by default).
#'   With `alpha = FALSE`, the plot shows Share and Activity coordinates
#'   without fitting a market. Unevaluable points remain in the returned table.
#'   The default bounded market rescales Cliff's delta to `(delta + 1) / 2`
#'   and limits the result to `[1e-6, 1 - 1e-6]` before the logit transformation.
#' @return A plot, table, or a classed `list(plot, table)` according to `output`.
#'   The latter can be saved with `saveRDS()` and passed back to `ps_market_plot()`.
#'   The table always has explicit `dShare`, `dStrength`, `market_expected`,
#'   `alpha`, status and quadrant columns. The `dShare` column gives the Share difference in percentage
#'   points, and `dStrength` gives Cliff's delta (adjusted Activity by default).
#'   The `market_expected` column gives market expectation E and `alpha` gives
#'   excess return alpha. When `alpha = FALSE`, market and
#'   alpha fields are `NA` with `alpha_status = "not_requested"`, because no
#'   market fitter is called. For projections, the table retains
#'   `projection_known_coverage_fraction`, `projection_known_coverage_status`,
#'   `projection_known_estimable` and `projection_known_eligible`;
#'   low-coverage Known coordinates remain descriptive. An alpha or target-LOO
#'   request is rejected if any Known market component has ineligible or
#'   unavailable projection coverage; use `alpha = FALSE` for the descriptive
#'   coordinates.
#' @examples
#' x <- outer(1:48, 1:6, function(i, j) 10 + (i * (j + 1L)) %% 19)
#' dimnames(x) <- list(paste0("g", 1:48), paste0("s", 1:6))
#' sets <- list(A = paste0("g", 1:8), B = paste0("g", 9:16), C = paste0("g", 17:24))
#' fit <- ps_fit_bulk(x, gene_sets = sets, k = 2L)
#' meta <- data.frame(group = rep(c("control", "treated"), each = 3),
#'   row.names = colnames(x))
#' ps_market_plot(fit, meta, group.by = "group", group.1 = "treated",
#'   group.2 = "control", output = "table")
#' @export
ps_market_plot <- function(psobj, metadata,
                           alpha = FALSE, palette = NULL,
                           output = c("plot", "table", "both"),
                           control_total_load = TRUE, ...,
                           group.by = NULL, group.1 = NULL, group.2 = NULL) {
  if (inherits(psobj, "ps_market_result")) {
    if (!missing(metadata) || !missing(group.by) || !missing(group.1) || !missing(group.2)) {
      stop("Saved ps_market_plot() results already contain their contrast. Omit metadata, group.by, group.1, and group.2.",
        call. = FALSE)
    }
    return(.ps_rmar_redraw_market(
      psobj, alpha = if (missing(alpha)) NULL else alpha,
      palette = palette, output = output,
      control_total_load = if (missing(control_total_load)) NULL else control_total_load,
      ...
    ))
  }
  .ps_cg_validate_contrast(group.by, group.1, group.2)
  .ps_pm_build_market_plot(
    psobj = psobj, metadata = metadata, group = group.by, reference = group.2,
    comparison = group.1, alpha = alpha, palette = palette,
    output = output, control_total_load = control_total_load, .target = NULL, ...
  )
}

# Redrawing reuses the saved estimates and only updates the display.
.ps_rmar_redraw_market <- function(result, alpha = NULL, palette = NULL,
                                   output = c("plot", "table", "both"),
                                   control_total_load = NULL, ...) {
  output <- match.arg(output)
  spec <- attr(result, "ps_market_spec", exact = TRUE)
  if (!is.list(spec) || !is.data.frame(result$table)) {
    stop("Invalid saved ps_market_plot() result; create it with ps_market_plot(..., output = 'both').",
      call. = FALSE)
  }
  .ps_cg_check_columns(result$table, "saved market table")
  if (!is.null(alpha) && !identical(alpha, spec$alpha)) {
    stop("Saved-result redraw cannot change the alpha estimand.", call. = FALSE)
  }
  saved_load_setting <- spec$settings$control_total_load_requested
  if (!is.null(control_total_load)) {
    if (!is.logical(control_total_load) || length(control_total_load) != 1L ||
      is.na(control_total_load)) {
      stop("control_total_load must be TRUE or FALSE.", call. = FALSE)
    }
    if (!identical(control_total_load, saved_load_setting)) {
      stop("Saved-result redraw cannot change control_total_load; recompute from a psobj.",
        call. = FALSE)
    }
  }
  dots <- .ps_fap_check_extra_options(
    list(...), c("top_per_quadrant", "top_per_quad", "label_unknown_top_n",
      "label_size", "point_size", "size_by", "point_size_range",
      "show_residual_segments", "label_format", "label_pathways", "title"), "ps_market_plot saved-result redraw"
  )
  controls <- .ps_rmar_market_plot_options(dots, spec$alpha, spec$controls)
  settings <- spec$settings
  settings$x_tolerance <- settings$x_tolerance %||% 0
  settings$y_tolerance <- settings$y_tolerance %||% 0
  out <- .ps_pm_draw_market_plot(
    result$table, alpha = spec$alpha,
    palette = palette %||% spec$palette,
    reference = settings$reference, comparison = settings$comparison,
    market_model = spec$market_model,
    title = dots$title %||% spec$title,
    controls = controls, output = output, settings = settings
  )
  out
}

# Physical dimensions and font metrics are available only in a panel viewport.
#' @exportS3Method grid::makeContent
makeContent.ps_market_labels <- function(x) {
  d <- x$points
  d <- d[is.finite(d$x) & is.finite(d$y) & d$x >= 0 & d$x <= 1 & d$y >= 0 & d$y <= 1, , drop = FALSE]
  index <- which(nzchar(d$label) & !is.na(d$label))
  if (!length(index)) return(x)
  w <- grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
  h <- grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
  px <- d$x * w
  py <- d$y * h
  point_radius <- max(d$point.size, na.rm = TRUE) / 2 + .4
  text <- lapply(index, function(i) grid::textGrob(
    d$label[i], name = paste0("textrepelgrob", i),
    gp = grid::gpar(fontsize = d$size[i] * 72.27 / 25.4, fontfamily = d$family[i],
      fontface = d$fontface[i], lineheight = d$lineheight[i], col = d$colour[i])
  ))
  hw <- vapply(text, function(g) grid::convertWidth(grid::grobWidth(g), "mm", TRUE), numeric(1)) / 2
  hh <- vapply(text, function(g) grid::convertHeight(grid::grobHeight(g), "mm", TRUE), numeric(1)) / 2
  # Keep both the visible ink and the exported editable text boxes clear of data.
  # The added margin accommodates different ascent/descent and XML text insets.
  hw <- hw + 1.3
  hh <- hh + 1.05
  # Use the same anchors, justification, physical type size and face as geom_text.
  corners <- x$corners
  obstacles <- if (is.null(corners)) matrix(numeric(), nrow = 0L, ncol = 4L) else t(vapply(seq_len(nrow(corners)), function(i) {
    label <- grid::textGrob(corners$label[i], gp = grid::gpar(
      fontsize = x$corner_size * 72.27 / 25.4, fontface = "bold"))
    width <- grid::convertWidth(grid::grobWidth(label), "mm", TRUE)
    height <- grid::convertHeight(grid::grobHeight(label), "mm", TRUE)
    c(corners$x[i] * w + (.5 - corners$hj[i]) * width,
      corners$y[i] * h + (.5 - corners$vj[i]) * height,
      width / 2 + 1.7, height / 2 + 1.7)
  }, numeric(4)))
  centers <- .ps_ml_place_market_labels(px, py, point_radius, index, hw, hh, w, h,
    x$origin$x * w, x$origin$y * h, obstacles)
  cx <- centers[, 1L]
  cy <- centers[, 2L]
  for (j in seq_along(text)) {
    text[[j]]$x <- grid::unit(cx[j], "mm")
    text[[j]]$y <- grid::unit(cy[j], "mm")
  }
  dx <- px[index] - cx
  dy <- py[index] - cy
  edge <- pmin(hw / pmax(abs(dx), 1e-9), hh / pmax(abs(dy), 1e-9), 1)
  line <- grid::segmentsGrob(
    x0 = grid::unit(cx + edge * dx, "mm"), y0 = grid::unit(cy + edge * dy, "mm"),
    x1 = grid::unit(px[index], "mm"), y1 = grid::unit(py[index], "mm"),
    gp = grid::gpar(col = "#707070", lwd = .30 * 72.27 / 25.4, lineend = "round"),
    name = "market_leaders"
  )
  grid::setChildren(x, do.call(grid::gList, c(list(line), text)))
}

.ps_ml_place_market_labels <- function(x, y, radius, index, hw, hh, w, h, zero_x, zero_y, obstacles) {
  centers <- matrix(0, length(index), 2L)
  leaders <- matrix(numeric(), 0L, 4L)
  candidates <- expand.grid(angle = (0:31) * pi / 16, gap = c(3, 5, 8, 12, 18, 26, 38))
  ux <- cos(candidates$angle)
  uy <- sin(candidates$angle)
  # Place wide labels first, with a stable key to resolve equal widths.
  for (j in order(hw * hh, decreasing = TRUE, method = "radix")) {
    i <- index[j]
    cx <- x[i] + ux * (hw[j] + radius + candidates$gap)
    cy <- y[i] + uy * (hh[j] + radius + candidates$gap)
    # Clamp to the panel; when a label exceeds its dimension center it there.
    cx <- if (w <= 2 * hw[j]) rep(w / 2, length(cx)) else pmin(w - hw[j], pmax(hw[j], cx))
    cy <- if (h <= 2 * hh[j]) rep(h / 2, length(cy)) else pmin(h - hh[j], pmax(hh[j], cy))
    score <- vapply(seq_along(cx), function(k) {
      dx <- cx[k] - x[i]
      dy <- cy[k] - y[i]
      distance <- sqrt(dx^2 + dy^2)
      px <- pmax(abs(x - cx[k]) - hw[j], 0)
      py <- pmax(abs(y - cy[k]) - hh[j], 0)
      gaps <- sqrt(px^2 + py^2) - radius
      # Straight leaders should identify one target even when another point is nearby.
      t <- pmax(0, pmin(1, ((x - x[i]) * dx + (y - y[i]) * dy) / max(distance^2, 1e-9)))
      miss <- sqrt((x - x[i] - t * dx)^2 + (y - y[i] - t * dy)^2)
      line_cost <- sum(pmax(radius + .6 - miss[-i], 0)^2)
      overlap <- pmax(hw[j] + obstacles[, 3L] - abs(cx[k] - obstacles[, 1L]), 0) *
        pmax(hh[j] + obstacles[, 4L] - abs(cy[k] - obstacles[, 2L]), 0)
      edge <- min(hw[j] / max(abs(dx), 1e-9), hh[j] / max(abs(dy), 1e-9), 1)
      ex <- cx[k] - edge * dx
      ey <- cy[k] - edge * dy
      crossed <- .ps_ml_segment_in_label(x[i], y[i], ex, ey,
        obstacles[, 1L], obstacles[, 2L], obstacles[, 3L] + .7, obstacles[, 4L] + .7)
      if (nrow(leaders)) crossed <- c(crossed, .ps_ml_segment_in_label(
        leaders[, 1L], leaders[, 2L], leaders[, 3L], leaders[, 4L],
        cx[k], cy[k], hw[j] + .7, hh[j] + .7))
      leader_length <- distance * (1 - edge) - radius
      axis_cost <- as.numeric((is.finite(zero_x) && abs(cx[k] - zero_x) <= hw[j]) ||
        (is.finite(zero_y) && abs(cy[k] - zero_y) <= hh[j]))
      300 * sum(pmax(1.1 - gaps, 0)^2) + 200 * sum(overlap) +
        120 * pmax(3.2 - leader_length, 0)^2 + 160 * sum(crossed) +
        8 * line_cost + axis_cost * .8 + distance * .08
    }, numeric(1))
    chosen <- which.min(score)
    centers[j, ] <- c(cx[chosen], cy[chosen])
    dx <- cx[chosen] - x[i]
    dy <- cy[chosen] - y[i]
    edge <- min(hw[j] / max(abs(dx), 1e-9), hh[j] / max(abs(dy), 1e-9), 1)
    leaders <- rbind(leaders, c(x[i], y[i], cx[chosen] - edge * dx, cy[chosen] - edge * dy))
    obstacles <- rbind(obstacles, c(centers[j, ], hw[j], hh[j]))
  }
  centers
}


.ps_ml_segment_in_label <- function(x0, y0, x1, y1, cx, cy, hw, hh) {
  # Clip t in [0,1] along the segment against both sides of both axes.
  interval <- function(start, delta, mid, half) {
    parallel <- abs(delta + 0 * mid) < 1e-9
    divisor <- ifelse(parallel, 1, delta)
    a <- (mid - half - start) / divisor
    b <- (mid + half - start) / divisor
    inside <- abs(start - mid) <= half
    list(lo = ifelse(parallel & inside, -Inf, ifelse(parallel, Inf, pmin(a, b))),
      hi = ifelse(parallel & inside, Inf, ifelse(parallel, -Inf, pmax(a, b))))
  }
  dx <- x1 - x0
  dy <- y1 - y0
  ix <- interval(x0, dx, cx, hw)
  iy <- interval(y0, dy, cy, hh)
  pmax(pmin(ix$hi, iy$hi, 1) - pmax(ix$lo, iy$lo, 0), 0) * sqrt(dx^2 + dy^2)
}

#########################################################
############## Target and coordinate alpha ##############
#########################################################

#' Diagnostic target-specific leave-one-out alpha
#'
#' The paper uses the common-market alpha from [ps_market_plot()] with
#' `alpha = TRUE`. This diagnostic computes point-only excess return alpha
#' only for explicitly selected pathways. Each selected
#' target is excluded from its own market; selecting several targets does not
#' exclude them together. Other finite Known pathways remain market peers.
#'
#' @inheritParams ps_market_plot
#' @param psobj A `psobj` or validated [ps_aggregate_units()] result.
#'   Redraw a saved result with [ps_market_plot()].
#' @param target Required character vector of one or more pathway IDs. There is
#'   no default that loops over all pathways. IDs absent from the object produce an error.
#' @param palette Optional vector of four quadrant colors in Q1-Q4 order or
#'   named by quadrant, passed to [ps_market_plot()]. Categorical palette
#'   selectors such as `"color1"` are rejected.
#' @return As for [ps_market_plot()]. The complete coordinate table is retained;
#'   unselected pathways have `alpha_estimand = "not_requested"`, missing alpha,
#'   and are not drawn on the alpha plot. Selected Unknown modules retain their
#'   unsupported status. Selected Known pathways have `alpha_estimand = "target_loo"`.
#' @details The coordinates, requested market settings, clipping, contrast,
#'   support rules and quadrant tolerances are the same as [ps_market_plot()].
#'   For a projected object, a Known component below its recorded per-Known
#'   coverage minimum (or with unavailable coverage status) rejects the whole
#'   alpha request before any market fit; descriptive coordinates remain
#'   available through `ps_market_plot(alpha = FALSE)`.
#'   `"theil_sen"` requires `market_weighting="uniform"`.
#'   Only exclusion from the market differs. Save `output = "both"` with
#'   `saveRDS()` and redraw it using `ps_market_plot(saved)`; the stored target-LOO
#'   estimand and values are preserved without fitting again. Each evaluable target is labeled, and the displayed alpha axis spans at least -0.1 to 0.1.
#' @section Sparse support:
#' Alpha support defaults to at least `max(10, 0.05 * n)` strictly positive
#' original raw coefficients (`H > 0`) on the actual selected comparison set,
#' before transformation or load adjustment. `n` is the total number of units
#' in both selected groups, not ten units per group. `n < 10` reports no
#' default market expectation E or excess return alpha. The public two-group
#' coordinate design separately needs at least two units in each selected group.
#' Sparse Known programs retain `dShare` and `dStrength`. Their expected value
#' and alpha are missing, and the programs are excluded from the reference.
#' Constant or non-finite states take precedence over sparse support. Support
#' counts remain available in those states. If too few eligible programs remain
#' to fit the reference, alpha is missing. The returned table records the
#' reason in `market_evaluability_reason`.
#' Change the support thresholds through `...` with `sparse_min_nonzero`
#' (default 10) and `sparse_min_fraction` (default 0.05). A count equal to
#' the threshold passes. Setting both arguments to zero skips the check.
#' Redraws use the saved support counts and alpha values.
#' @export
#' @examples
#' # Simulated expression for fitting the reference.
#' x <- outer(1:96, 1:16, function(i, j) {
#'   100 + (i * (j + 3L)) %% 37L + (i + j)^2 %% 31L
#' })
#' dimnames(x) <- list(paste0("g", 1:96), paste0("s", 1:16))
#' sets <- split(rownames(x)[1:72], rep(paste0("program", 1:12), each = 6L))
#' metadata <- data.frame(group = rep(c("control", "treated"), each = 8L),
#'   row.names = colnames(x))
#' fit <- ps_fit_bulk(x, gene_sets = sets, k = 2L)
#' target <- "program1"
#' result <- ps_alpha_exclude_target(fit, metadata, target = target,
#'   group.by = "group", group.1 = "treated", group.2 = "control",
#'   output = "table")
#' result[result$Pathway == target, c("Pathway", "alpha", "alpha_status")]
ps_alpha_exclude_target <- function(psobj, metadata,
                                    target, palette = NULL,
                                    output = c("plot", "table", "both"),
                                    control_total_load = TRUE, ...,
                                    group.by = NULL, group.1 = NULL, group.2 = NULL) {
  .ps_cg_validate_contrast(group.by, group.1, group.2)
  if (missing(target) || !is.character(target) || !length(target) ||
    anyNA(target) || any(!nzchar(target))) {
    stop("`target` must explicitly contain one or more non-empty pathway IDs.",
      call. = FALSE)
  }
  .ps_pm_build_market_plot(
    psobj = psobj, metadata = metadata, group = group.by, reference = group.2,
    comparison = group.1, alpha = TRUE, palette = palette, output = output,
    control_total_load = control_total_load, .target = unique(target), ...
  )
}

#' Point-only excess return alpha from declared query and reference coordinates
#'
#' Fits market expectations using the supplied Share and Strength differences.
#' Query and reference may contain the same target with different coordinates.
#' No pruning, resampling, expression fitting or drawing is performed.
#' @param query,reference Data frames with unique target, dShare, dStrength,
#'   n_nonzero and n_units. The support counts must be measured from raw
#'   coefficients on each market's actual comparison set, before transformation
#'   or load correction. Reference defaults to query. Coordinates alone cannot
#'   establish support. Sparse status is evaluated with the current thresholds.
#'   A [ps_market_plot()] table can use `Pathway` in place of `target`.
#'   Keep the role and projection columns in both tables. Only Known rows
#'   can be scored or enter the reference. Ineligible or unavailable Known
#'   projection coverage prevents scoring the entire market. Coordinates
#'   can be evaluated against a new reference after a market plot reference
#'   fit failure. Other coordinate failures are retained.
#' @param reference_mode Use `"common"` to fit one market using all eligible
#'   reference targets, or `"target_loo"` to remove each query target from its
#'   own reference.
#' @param market_model Model used to fit market expectations.
#' @param market_weighting Energy or uniform weights on reference coordinates.
#' @param reference_weights Optional fixed weights named by the corresponding reference
#'   targets. Values are matched by name.
#' @param sparse_min_nonzero,sparse_min_fraction Default support rule: exclude
#'   programs with n_nonzero < max(10, 0.05 * n_units). Equality passes.
#'   With n_units < 10, default market expectation E and excess return alpha
#'   are unavailable. Sparse queries retain their declared coordinates but have missing expected/alpha; sparse reference
#'   rows cannot enter the fit. Set both parameters to zero to skip the support
#'   check. Unreported counts remain missing.
#' @section Coordinate definitions:
#' The fit uses the supplied definitions and units of `dShare` and `dStrength`.
#' For two groups, [ps_market_plot()] defaults to the Share difference in percentage
#' points and Cliff's delta of adjusted Activity. Continuous protocols use the
#' specified correlations. This API neither converts correlations to Cliff's
#' delta nor infers support counts from coordinates. Common-market alpha is the
#' default; target-LOO is a separate diagnostic. The bounded model requires
#' `dStrength` in `[-1, 1]`. A reference needs at least two eligible rows, varying
#' `dShare`, positive weight and finite coefficients. A common reference
#' from a market plot requires three eligible rows, as in [ps_market_plot()].
#' No Known denominator is recalculated here.
#' @return A list with query results (`table`) and settings (`settings`).
#'   With too few reference targets, the
#'   expected and alpha values are missing and the status is `too_few_market_points`.
#'   When the support check is enabled, a missing count with status `support_unavailable_nonfinite`
#'   remains missing and excludes its target. An invalid or saturated prediction
#'   assigns its query the status `not_evaluable_market_prediction`. Other
#'   estimable targets remain in the declared market.
#' @examples
#' \dontrun{
#' # co must contain coordinates for the same named coefficient programs.
#' used <- c("sample_1", "sample_2") # replace with the IDs of the actual comparison set
#' co$n_units <- length(used)
#' co$n_nonzero <- colSums(H_raw[used, co$target, drop = FALSE] > 0)
#' ans <- ps_alpha_from_coordinates(co)
#' # Coordinates from an external measurement or simulation:
#' without_sparse_gate <- ps_alpha_from_coordinates(
#'   co, sparse_min_nonzero = 0, sparse_min_fraction = 0
#' )
#' }
#' @export
ps_alpha_from_coordinates <- function(
    query, reference = query, reference_mode = c("common", "target_loo"),
    market_model = "bounded_logit_lm", market_weighting = "energy",
    reference_weights = NULL, sparse_min_nonzero = 10,
    sparse_min_fraction = 0.05) {
  reference_mode <- match.arg(reference_mode)
  market_model <- .ps_mf_match_market_model(market_model)
  market_weighting <- .ps_mf_check_market_weights(
    market_model, market_weighting, reference_weights)
  check <- function(x, label) {
    .ps_cg_check_columns(x, label)
    if (is.data.frame(x) && !"target" %in% names(x) && "Pathway" %in% names(x)) {
      x$target <- x$Pathway
    }
    if (!is.data.frame(x) || !all(c("target", "dShare", "dStrength") %in% names(x)) ||
      !nrow(x) || !is.character(x$target) || anyNA(x$target) ||
      any(!nzchar(x$target)) || anyDuplicated(x$target) ||
      !is.numeric(x$dShare) || !is.numeric(x$dStrength))
      stop("Coordinates require unique non-empty character target IDs and numeric dShare/dStrength.", call. = FALSE)
    if (market_model == "bounded_logit_lm" &&
      any(is.finite(x$dStrength) & abs(x$dStrength) > 1))
      stop("Bounded market requires dStrength within [-1,1].", call. = FALSE)
    x <- .ps_ms_coordinate_support(x, sparse_min_nonzero, sparse_min_fraction)
    x$coordinate_status <- .ps_ms_coordinate_status(x)
    x$market_eligible <- x$coordinate_status == "ok"
    x
  }
  query <- check(query, "query")
  reference <- check(reference, "reference")
  from_plot <- any(c("alpha_estimand", "projection_known_eligible") %in% names(reference))
  minimum <- if (from_plot && reference_mode == "common") 3L else 2L
  if (reference_mode == "target_loo" && any(!query$target %in% reference$target))
    stop("target_loo requires every query target in reference.", call. = FALSE)
  weights <- .ps_mr_align_weights(reference_weights, reference, market_weighting)
  weight_source <- if (is.null(reference_weights)) "computed" else "provided"
  fit_ids <- if (reference_mode == "common") "common" else query$target
  tab <- data.frame(target = query$target, dShare = query$dShare,
    dStrength = query$dStrength, market_expected = NA_real_, alpha = NA_real_,
    n_market = NA_integer_, reference_mode = reference_mode,
    fit_id = fit_ids,
    status = query$coordinate_status, within_reference_xrange = NA,
    market_evaluability_reason = NA_character_, stringsAsFactors = FALSE)
  support_fields <- c("n_units", "n_nonzero", "nonzero_fraction", "sparse_threshold",
    "sparse_pass", "sparse_status")
  tab[support_fields] <- query[support_fields]
  identity_fields <- intersect(c(
    "role", "projection_known_coverage_fraction", "projection_known_coverage_status",
    "projection_known_estimable", "projection_known_eligible"
  ), names(query))
  tab[identity_fields] <- query[identity_fields]
  for (i in seq_along(fit_ids)) {
    id <- fit_ids[i]
    keep <- reference$market_eligible & if (reference_mode == "common") TRUE else reference$target != id
    ref <- reference[keep, , drop = FALSE]
    w <- weights[keep]
    index <- if (reference_mode == "common") seq_len(nrow(query)) else which(query$target == id)
    tab$n_market[index] <- nrow(ref)
    qi <- index[query$market_eligible[index]]
    valid <- nrow(ref) >= minimum && length(unique(ref$dShare)) >= 2L &&
      any(is.finite(w) & w > 0)
    fit_status <- if (valid) "ok" else "too_few_market_points"
    fit <- NULL
    fit_reason <- if (valid) NA_character_ else
      paste0("Reference needs >=", minimum, " eligible rows, varying dShare and positive weight.")
    if (valid && !length(qi)) fit_status <- "not_requested_no_evaluable_query"
    if (valid && length(qi)) {
      fit <- tryCatch(.ps_mf_fit_market(ref$dShare, ref$dStrength, unname(w),
        market_model = market_model, market_weighting = market_weighting,
        weight_source = weight_source), error = identity)
      if (inherits(fit, "error") || !is.finite(fit$intercept) || !is.finite(fit$beta)) {
        fit_reason <- if (inherits(fit, "error")) conditionMessage(fit) else
          "Reference fit has non-finite coefficients."
        fit_status <- "market_fit_failed"
        fit <- NULL
      }
    }
    if (!is.null(fit)) {
      expected <- as.numeric(fit$predict_fun(query$dShare[qi])[, "y"])
      reason <- .ps_mf_prediction_issue(expected, market_model)
      bad <- !is.na(reason)
      expected[bad] <- NA_real_
      tab$status[qi[bad]] <- "not_evaluable_market_prediction"
      tab$market_evaluability_reason[qi[bad]] <- reason[bad]
      tab$market_expected[qi] <- expected
      tab$alpha[qi] <- query$dStrength[qi] - expected
      tab$within_reference_xrange[qi] <- query$dShare[qi] >= min(ref$dShare) &
        query$dShare[qi] <= max(ref$dShare)
    } else if (length(qi)) {
      tab$status[qi] <- fit_status
      tab$market_evaluability_reason[qi] <- fit_reason
    }
  }
  list(table = tab, settings = list(
    reference_mode = reference_mode, market_model = market_model,
    market_weighting = market_weighting, weight_source = weight_source,
    sparse_min_nonzero = sparse_min_nonzero, sparse_min_fraction = sparse_min_fraction
  ))
}

.ps_ms_coordinate_support <- function(coords, sparse_min_nonzero = 10,
                                      sparse_min_fraction = 0.05) {
  ctl <- .ps_ms_check_support_cutoffs(sparse_min_nonzero, sparse_min_fraction)
  if (!all(c("n_nonzero", "n_units") %in% names(coords))) {
    if (ctl$enabled)
      stop("Supply n_nonzero and n_units from the raw coefficients for the samples compared in this market. Set sparse_min_nonzero = 0 and sparse_min_fraction = 0 to skip the support check.", call. = FALSE)
    coords$n_nonzero <- NA_integer_
    coords$n_units <- NA_integer_
  }
  if (ctl$enabled) {
    n <- coords$n_units
    nz <- coords$n_nonzero
    unavailable <- rep(FALSE, nrow(coords))
    if ("sparse_status" %in% names(coords))
      unavailable <- coords$sparse_status %in% "support_unavailable_nonfinite" &
        is.na(nz) & !is.nan(nz)
    if (!is.numeric(n) || !is.numeric(nz) || any(!is.finite(n)) ||
      any(!is.finite(nz[!unavailable])) || any(n <= 0) || any(n != floor(n)) ||
      any((nz < 0 | nz > n | nz != floor(nz))[!unavailable]) || length(unique(n)) != 1L)
      stop("n_units/n_nonzero must be finite integer counts from one comparison set, with 0 <= n_nonzero <= n_units and positive n_units.", call. = FALSE)
  }
  coords$nonzero_fraction <- coords$n_nonzero / coords$n_units
  coords$sparse_threshold <- if (ctl$enabled) pmax(ctl$min_nonzero, ctl$min_fraction * coords$n_units) else 0
  coords$sparse_pass <- if (ctl$enabled) !unavailable & coords$n_nonzero >= coords$sparse_threshold else TRUE
  coords$sparse_status <- if (!ctl$enabled) "disabled" else
    ifelse(unavailable, "support_unavailable_nonfinite",
      ifelse(coords$sparse_pass, "evaluable", "too_sparse"))
  coords
}

.ps_ms_coordinate_status <- function(coords) {
  prior <- if ("status" %in% names(coords)) as.character(coords$status) else rep("ok", nrow(coords))
  prior_bad <- !is.na(prior) &
    (grepl("^not_evaluable|^not_estimable", prior) |
      prior %in% c("too_few_market_points", "market_fit_failed", "partial_coverage",
                   "unknown_program")) &
    !prior %in% c("not_evaluable_sparse", "too_sparse")
  finite <- is.finite(coords$dShare) & is.finite(coords$dStrength)
  status <- ifelse(!finite, "not_evaluable_nonfinite_coordinate", "ok")
  status[!coords$sparse_pass] <- "too_sparse"
  status[prior_bad] <- prior[prior_bad]

  # A descriptive market can label Unknown coordinates as "ok".
  if ("alpha_status" %in% names(coords)) {
    saved <- as.character(coords$alpha_status)
    blocked <- saved %in% c("partial_coverage", "unknown_program")
    status[blocked] <- saved[blocked]
  }
  coverage <- coords[["projection_known_coverage_status"]]
  if ("role" %in% names(coords)) {
    status[!tolower(trimws(coords$role)) %in% "known"] <- "unknown_program"
  } else if (!is.null(coverage)) {
    status[coverage %in% "not_applicable"] <- "unknown_program"
  }

  # Dropping a poorly covered Known row cannot repair the Share denominator.
  has_eligible <- "projection_known_eligible" %in% names(coords)
  if (is.null(coverage) && !has_eligible) return(status)

  bad <- status == "partial_coverage"
  if (!is.null(coverage)) bad <- bad | !coverage %in% c("not_projected", "estimable")
  if (has_eligible) bad <- bad | !coords$projection_known_eligible %in% TRUE
  .ps_pm_require_coverage(coords$target[bad & status != "unknown_program"])
  status
}

.ps_pm_require_coverage <- function(ineligible) {
  n <- length(ineligible)
  if (!n) return(invisible(NULL))
  examples <- paste(utils::head(ineligible, 5L), collapse = ", ")
  stop("Alpha scoring is unavailable. Known projection coverage is below the minimum ",
       "or missing for ", n, if (n == 1L) " pathway" else " pathways",
       ". Use ps_market_plot(alpha = FALSE) for descriptive coordinates. ",
       "Affected pathways: ", examples, if (n > 5L) ", ..." else ".", call. = FALSE)
}

#########################################################
############## Rendering saved coordinates ##############
#########################################################

#' Render a market map from existing coordinates
#'
#' Draws supplied x-y coordinates, an optional market curve, and
#' vertical segments from an expected-value column to each observed value.
#' The renderer does not fit a curve or calculate alpha. Axis labels must
#' describe the coordinates supplied by the caller.
#'
#' @param data A data frame of existing coordinates.
#' @param x,y Numeric column names for the plotted coordinates.
#' @param expected Optional numeric column name for segment starting values in
#'   market view. Quadrant view uses zero as the baseline for existing alpha values.
#' @param curve Optional market curve given as a data frame with numeric `x`
#'   and `y` columns in the same units as the plotted coordinates. Optional
#'   `lower` and `upper` columns give the bounds of the band around the curve.
#' @param item Optional column identifying pathways or modules.
#' @param labels Optional item names to label.
#' @param highlight Optional item names to color and label in the focus color.
#' @param colors Optional named colors matching `color_by`, or item names
#'   when `color_by` is `NULL`. Explicit colors take priority over highlight.
#' @param color_by Optional column identifying the supplied color groups.
#' @param size,shape Optional column names for existing point size and shape.
#' @param show_curve,show_band,show_residuals Logical display switches. They
#'   only control what is displayed. Quadrant view omits segments from zero
#'   unless requested.
#' @param label_size Label size in ggplot2 units.
#' @param plot_theme A ggplot theme. Defaults to `theme_yting()`.
#' @param xlab,ylab Axis labels. Market view formats the supplied column names
#'   as readable labels. Quadrant view labels the y axis as alpha by default.
#' @param title Optional plot title.
#' @param view `"market"` (default) draws the supplied coordinates and market
#'   expectations. `"quadrant"` draws the supplied signed alpha column as
#'   `y`, shades the quadrants and defaults to sizing points by absolute alpha.
#'   Omit `expected` and `curve` in quadrant view. Explicit size and colors
#'   follow the same column and color mapping rules as market view. When
#'   both `colors` and `color_by` are omitted, quadrant colors are used and
#'   `highlight` takes priority over them.
#' @param x_tolerance,y_tolerance Non-negative, finite boundary half-widths
#'   in the units of `x` and `y` for quadrant view. Both default to 0.01.
#'   Points within or on either band are classified as boundary points.
#'   Supply the original tolerances when redrawing custom boundary bands.
#' @return A ggplot. Its data retain supplied columns plus `.ps_market_*`
#'   display columns, restricted to rows with finite x and y.
#' @examples
#' d <- data.frame(program = c("A", "B"), share = c(-1, 2),
#'   strength = c(-0.1, 0.4), expected = c(-0.2, 0.2),
#'   alpha = c(0.1, 0.2))
#' ps_render_market(d, "share", "strength", "expected", item = "program")
#' ps_render_market(d, "share", "alpha", item = "program", view = "quadrant")
#' @export
ps_render_market <- function(data, x, y, expected = NULL, curve = NULL,
                             item = NULL, labels = NULL, highlight = NULL,
                             colors = NULL, color_by = NULL, size = NULL, shape = NULL,
                             show_curve = TRUE, show_band = FALSE, show_residuals = TRUE,
                             label_size = 2.5, plot_theme = theme_yting(),
                             xlab = x, ylab = y, title = NULL,
                             view = c("market", "quadrant"),
                             x_tolerance = 0.01, y_tolerance = 0.01) {
  view <- match.arg(view)
  cols <- c(x, y, expected, item, color_by, size, shape)
  .ps_cg_check_columns(data, "data")
  .ps_cg_check_columns(curve, "curve")
  if (!is.data.frame(data) || !all(cols %in% names(data))) {
    stop("data must contain the specified coordinate and display columns")
  }
  if (!all(vapply(data[c(x, y, expected)], is.numeric, logical(1)))) {
    stop("x, y and expected must identify numeric columns")
  }
  if (!is.null(curve) && (!is.data.frame(curve) || !all(c("x", "y") %in% names(curve)))) {
    stop("curve must contain x and y columns for the market curve")
  }
  if (!is.null(curve) && !all(vapply(curve[intersect(c("x", "y", "lower", "upper"), names(curve))],
    is.numeric, logical(1)))) {
    stop("curve coordinates and band columns must be numeric")
  }
  if (!is.null(colors) && is.null(names(colors))) stop("colors must be a named vector")
  if (missing(xlab)) xlab <- .ps_pbar_format_axis_label(x)
  size_label <- if (is.null(size)) NULL else tools::toTitleCase(gsub("_", " ", size, fixed = TRUE))
  if (view == "quadrant") {
    if (!is.null(expected) || !is.null(curve)) {
      stop("Quadrant view uses zero as its baseline. Omit expected and curve.", call. = FALSE)
    }
    if (is.null(size)) size_label <- "|\u03b1|"
    if (missing(ylab)) ylab <- "Excess return \u03b1"
  } else if (missing(ylab)) {
    ylab <- .ps_pbar_format_axis_label(y)
  }
  d <- data[is.finite(data[[x]]) & is.finite(data[[y]]), , drop = FALSE]
  d$.ps_market_x <- d[[x]]
  d$.ps_market_y <- d[[y]]
  if (view == "quadrant") {
    quadrant_labels <- c(Q1 = "Double Down", Q2 = "Clean Cut", Q3 = "Cash Drag",
      Q4 = "Value Trap", boundary = "Boundary band")
    quadrant <- .ps_aq_label_quadrants(d$.ps_market_x, d$.ps_market_y,
      x_tol = x_tolerance, y_tol = y_tolerance)
    d$.ps_market_quadrant <- unname(quadrant_labels[quadrant])
    quadrant_colors <- yting_palette("quadrant")
  }
  d$.ps_market_color <- rep(yting_palette("grey")[[3]], nrow(d))
  if (view == "quadrant" && is.null(colors) && is.null(color_by)) {
    use_quadrant <- d$.ps_market_quadrant %in% names(quadrant_colors)
    d$.ps_market_color[use_quadrant] <- quadrant_colors[d$.ps_market_quadrant[use_quadrant]]
  }
  if (!is.null(item)) {
    d$.ps_market_color[d[[item]] %in% highlight] <- yting_palette("accent")[["focus"]]
    d$.ps_market_label <- ifelse(d[[item]] %in% c(labels, highlight), as.character(d[[item]]), NA_character_)
  } else d$.ps_market_label <- rep(NA_character_, nrow(d))
  key <- if (!is.null(color_by)) as.character(d[[color_by]]) else
    if (!is.null(item)) as.character(d[[item]]) else character()
  use <- key %in% names(colors)
  d$.ps_market_color[use] <- colors[key[use]]
  d$.ps_market_size <- if (!is.null(size)) d[[size]] else
    if (view == "quadrant") abs(d$.ps_market_y) else rep(1, nrow(d))
  d$.ps_market_shape <- if (is.null(shape)) rep("All", nrow(d)) else as.character(d[[shape]])
  if (!is.null(expected)) d$.ps_market_expected <- d[[expected]]
  if (view == "quadrant") d$.ps_market_expected <- rep(0, nrow(d))
  shape_values <- if (is.null(shape) || is.logical(data[[shape]])) {
    c(`FALSE` = 16, `TRUE` = 21, All = 16)
  } else {
    lv <- unique(as.character(data[[shape]]))
    setNames(rep(c(16, 17, 15, 18, 21), length.out = length(lv)), lv)
  }

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .ps_market_x, y = .ps_market_y)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.25, color = yting_palette("grey")[[4]]) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.25, color = yting_palette("grey")[[4]])
  if (show_band && !is.null(curve) && all(c("lower", "upper") %in% names(curve))) {
    band <- curve[is.finite(curve$lower) & is.finite(curve$upper), , drop = FALSE]
    if (nrow(band)) p <- p + ggplot2::geom_ribbon(data = band,
      ggplot2::aes(x = x, ymin = lower, ymax = upper),
      inherit.aes = FALSE, fill = yting_palette("grey")[[4]], alpha = 0.2)
  }
  if (show_curve && !is.null(curve)) {
    p <- p + ggplot2::geom_line(data = curve, ggplot2::aes(x = x, y = y),
      inherit.aes = FALSE, color = yting_palette("grey")[[2]],
      linewidth = 0.4, linetype = "dashed", na.rm = TRUE)
  }
  if (show_residuals && (!is.null(expected) || (view == "quadrant" && !missing(show_residuals)))) {
    seg <- d[is.finite(d$.ps_market_expected), , drop = FALSE]
    p <- p + ggplot2::geom_segment(data = seg,
      ggplot2::aes(xend = .ps_market_x, y = .ps_market_expected,
        yend = .ps_market_y),
      color = yting_palette("grey")[[3]], linewidth = 0.3, alpha = 0.7)
  }
  p <- p + ggplot2::geom_point(ggplot2::aes(color = .ps_market_color,
    size = .ps_market_size, shape = .ps_market_shape),
  fill = "white", alpha = 0.9, stroke = 0.45) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_size_continuous(range = c(1.8, 5),
      guide = if (is.null(size_label)) "none" else "legend",
      name = size_label) +
    ggplot2::scale_shape_manual(values = shape_values,
      guide = if (is.null(shape)) "none" else "legend",
      name = "Program type", labels = if (is.null(shape) || is.logical(data[[shape]]))
        c(`FALSE` = "Known", `TRUE` = "Unknown module", All = "All") else ggplot2::waiver()) +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = .ps_ph_pathway_labels(.ps_market_label, 35L), color = .ps_market_color),
      size = label_size, lineheight = .9, seed = 1, na.rm = TRUE, max.overlaps = Inf,
      min.segment.length = 0, segment.size = 0.25, show.legend = FALSE) +
    ggplot2::scale_x_continuous(labels = .ps_ph_format_number) +
    ggplot2::scale_y_continuous(labels = .ps_ph_format_number) +
    ggplot2::labs(x = xlab, y = ylab, title = title) + plot_theme
  if (view == "quadrant") {
    corners <- quadrant_labels[c("Q1", "Q2", "Q3", "Q4")]
    palette <- stats::setNames(quadrant_colors[corners], names(corners))
    p$layers <- c(.ps_pm_quadrant_background(palette, x_tolerance, y_tolerance), p$layers)
    p <- p + ggplot2::annotate(
      "text", x = c(Inf, -Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
      label = unname(corners), hjust = c(1.06, -.06, -.06, 1.06),
      vjust = c(1.35, 1.35, -.55, -.55), colour = unname(palette),
      fontface = "bold", size = 2.6
    )
  }
  p
}

.ps_market_text <- ggplot2::ggproto("GeomPsMarketText", ggrepel::GeomTextRepel,
  draw_panel = function(data, panel_params, coord, corners = NULL,
                        corner_size = 3, min.segment.length = 0, na.rm = FALSE) {
    grid::gTree(points = coord$transform(data, panel_params),
      corners = if (is.null(corners)) NULL else coord$transform(corners, panel_params),
      corner_size = corner_size,
      origin = coord$transform(data.frame(x = 0, y = 0), panel_params),
      min.segment.length = min.segment.length, cl = "ps_market_labels")
  }
)

####################################################################
############## Group contrasts and market coordinates ##############
####################################################################

.ps_pm_cliff_delta <- function(x, group, comparison, reference, tolerance = 0) {
  a <- x[group == comparison]
  b <- x[group == reference]
  a <- a[is.finite(a)]
  b <- b[is.finite(b)]
  if (length(a) < 2L || length(b) < 2L ||
    length(unique(c(a, b))) < 2L) return(NA_real_)
  if (tolerance > 0) {
    # The Wilcoxon count gives half a win per tie. Compare each value to
    # the reference distribution without chaining nearly equal ranks.
    b <- sort(b)
    below <- findInterval(a - tolerance, b, left.open = TRUE)
    through <- findInterval(a + tolerance, b)
    return((as.numeric(sum(below)) + sum(through)) / (as.numeric(length(a)) * length(b)) - 1)
  }
  w <- suppressWarnings(stats::wilcox.test(a, b, exact = FALSE))
  as.numeric(2 * unname(w$statistic) / (as.numeric(length(a)) * length(b)) - 1)
}

.ps_pm_check_market_groups <- function(group, reference, comparison) {
  .ps_cg_validate_contrast(group, comparison, reference)
  invisible(NULL)
}

.ps_pm_is_nearly_constant <- function(x, scale_reference = NULL) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(TRUE)
  span <- max(x) - min(x)
  scale <- if (is.null(scale_reference)) x else scale_reference
  scale <- scale[is.finite(scale)]
  if (!length(scale)) return(TRUE)
  tol <- 100 * .Machine$double.eps * max(1, max(abs(scale)))
  is.finite(span) && span <= tol
}

.ps_pm_market_known_coverage <- function(psobj, pathways, roles) {
  known <- roles == "known"
  out <- data.frame(
    projection_known_coverage_fraction = rep(NA_real_, length(pathways)),
    projection_known_coverage_status = ifelse(known, "not_projected", "not_applicable"),
    projection_known_estimable = rep(NA, length(pathways)),
    projection_known_eligible = known,
    stringsAsFactors = FALSE
  )
  if (is.null(psobj$projection)) return(out)
  out$projection_known_coverage_status[known] <- "coverage_unavailable"
  out$projection_known_eligible[known] <- FALSE
  coverage <- psobj$projection$known_projection_coverage
  required <- c("component", "coverage_fraction", "estimable", "status")
  if (!is.data.frame(coverage) || !all(required %in% names(coverage))) {
    return(out)
  }
  key <- as.character(coverage$component)
  valid_key <- !is.na(key) & nzchar(key) & !duplicated(key) &
    !duplicated(key, fromLast = TRUE)
  index <- match(pathways[known], key)
  rows <- which(known)
  valid <- !is.na(index) & valid_key[index]
  valid[is.na(valid)] <- FALSE
  if (!any(valid)) return(out)
  rows <- rows[valid]
  index <- index[valid]
  estimable <- coverage$estimable[index]
  status <- as.character(coverage$status[index])
  fraction <- suppressWarnings(as.numeric(coverage$coverage_fraction[index]))
  coherent <- rep(FALSE, length(index))
  if (is.logical(coverage$estimable)) {
    coherent <- !is.na(estimable) & !is.na(status) &
      is.finite(fraction) & fraction >= 0 & fraction <= 1 &
      status %in% c("estimable", "below_minimum", "inactive_in_fit") &
      ((estimable & status == "estimable") |
        (!estimable & status != "estimable"))
  }
  out$projection_known_coverage_fraction[rows] <- fraction
  out$projection_known_coverage_status[rows[coherent]] <- status[coherent]
  out$projection_known_estimable[rows[coherent]] <- estimable[coherent]
  out$projection_known_eligible[rows[coherent]] <- estimable[coherent]
  out
}

.ps_pm_load_strength <- function(raw, group, reference, comparison, load, control_total_load) {
  if (!control_total_load) {
    value <- .ps_pm_cliff_delta(raw, group, comparison, reference)
    status <- if (is.finite(value)) "not_requested" else if (.ps_pm_is_nearly_constant(raw))
      "not_evaluable_constant_raw_activity" else "not_evaluable_insufficient_finite_activity"
    return(list(value = value, status = status, n = NA_integer_))
  }
  finite <- is.finite(raw)
  if (sum(finite & group == reference) < 2L || sum(finite & group == comparison) < 2L) {
    return(list(value = NA_real_, status = "not_evaluable_insufficient_finite_activity", n = NA_integer_))
  }
  if (.ps_pm_is_nearly_constant(raw[finite])) {
    return(list(value = NA_real_, status = "not_evaluable_constant_raw_activity", n = NA_integer_))
  }
  included <- finite & is.finite(load)
  n <- sum(included)
  if (sum(included & group == reference) < 2L || sum(included & group == comparison) < 2L) {
    return(list(value = NA_real_, status = "not_evaluable_insufficient_finite_load", n = n))
  }
  transformed <- asinh(raw)
  residual <- rep(NA_real_, length(raw))
  if (.ps_pm_is_nearly_constant(load[included])) {
    residual[included] <- transformed[included] - mean(transformed[included])
    value <- .ps_pm_cliff_delta(residual, group, comparison, reference)
    status <- if (is.finite(value)) "not_needed_constant_load" else "not_evaluable_residual_machine_constant"
    return(list(value = value, status = status, n = n))
  }
  x <- load[included]
  if (qr(cbind(1, x))$rank < 2L) {
    return(list(value = NA_real_, status = "not_evaluable_load_design", n = n))
  }
  # Shift before centring so a large baseline cannot round away small
  # differences in either mean and create a spurious OLS slope.
  x <- x - min(x)
  x <- x - mean(x)
  y <- transformed[included]
  y <- y - min(y)
  y <- y - mean(y)
  trend <- x * (sum(x * y) / sum(x^2))
  # Bound rank uncertainty at the scale of the centred regression terms.
  tolerance <- 8 * .Machine$double.eps * max(abs(y), abs(trend))
  if (diff(range(trend)) <= tolerance) {
    trend <- 0
    tolerance <- 0
  }
  residual[included] <- y - trend
  if (.ps_pm_is_nearly_constant(residual[included], transformed[included])) {
    return(list(value = NA_real_, status = "not_evaluable_residual_machine_constant", n = n))
  }
  value <- .ps_pm_cliff_delta(residual, group, comparison, reference, tolerance)
  status <- if (is.finite(value)) "applied" else "not_evaluable_residual_auc"
  list(value = value, status = status, n = n)
}

.ps_pm_market_coordinates <- function(psobj, metadata, group, reference, comparison,
                                      control_total_load = FALSE,
                                      sparse_min_nonzero = 10, sparse_min_fraction = 0.05) {
  activity_all <- as.matrix(psobj$analysis_activity)
  meta <- .ps_ph_metadata_for_units(
    psobj, metadata, rownames(activity_all), group, "ps_market_plot", analysis = TRUE
  )
  g_all <- .ps_iu_as_id(meta[[group]])
  present <- c(
    reference = any(!is.na(g_all) & g_all == reference),
    comparison = any(!is.na(g_all) & g_all == comparison)
  )
  if (!all(present)) {
    stop(
      "reference and comparison must each occur in metadata column '", group,
      "'; missing: ", paste(names(present)[!present], collapse = ", "), ".",
      call. = FALSE
    )
  }
  keep <- !is.na(g_all) & g_all %in% c(reference, comparison)
  activity <- activity_all[keep, , drop = FALSE]
  g <- g_all[keep]
  roles <- .ps_ph_roles_for_matrix(psobj, colnames(activity))
  show <- roles %in% c("known", "unknown")
  activity <- activity[, show, drop = FALSE]
  roles <- roles[colnames(activity)]
  coverage <- .ps_pm_market_known_coverage(psobj, colnames(activity), unname(roles))
  known <- names(roles)[roles == "known"]
  if (!length(known)) stop("No active Known pathways are available.")
  n_reference <- sum(g == reference)
  n_comparison <- sum(g == comparison)
  group_design_ok <- n_reference >= 2L && n_comparison >= 2L
  known_raw_total <- rowSums(activity[, known, drop = FALSE])
  known_raw_total[!is.finite(known_raw_total) | known_raw_total < 0] <- NA_real_
  known_total_load <- log1p(known_raw_total)
  denom <- known_raw_total
  denom[!is.finite(denom) | denom <= 0] <- NA_real_
  share <- sweep(activity, 1, denom, "/") * 100
  dshare <- colMeans(share[g == comparison, , drop = FALSE], na.rm = TRUE) -
    colMeans(share[g == reference, , drop = FALSE], na.rm = TRUE)
  n_pathways <- ncol(activity)
  strength <- rep(NA_real_, n_pathways)
  strength_status <- rep("not_evaluable_insufficient_group_units", n_pathways)
  n_load_fit <- rep(NA_integer_, n_pathways)
  for (j in seq_len(n_pathways)) {
    if (!group_design_ok) next
    raw <- as.numeric(activity[, j])
    result <- .ps_pm_load_strength(raw, g, reference, comparison,
      known_total_load, control_total_load)
    strength[j] <- result$value
    strength_status[j] <- result$status
    n_load_fit[j] <- result$n
  }
  load_applied <- strength_status == "applied"
  out <- data.frame(
    pathway = colnames(activity), role = unname(roles[colnames(activity)]),
    dShare = as.numeric(dshare), dStrength = as.numeric(strength),
    coverage,
    control_total_load_requested = rep(control_total_load, n_pathways),
    load_adjustment_applied = as.logical(load_applied),
    load_adjustment_status = strength_status,
    n_load_fit = as.integer(n_load_fit),
    n_reference = rep(as.integer(n_reference), n_pathways),
    n_comparison = rep(as.integer(n_comparison), n_pathways),
    n_share_reference = as.integer(colSums(is.finite(share[g == reference, , drop = FALSE]))),
    n_share_comparison = as.integer(colSums(is.finite(share[g == comparison, , drop = FALSE]))),
    stringsAsFactors = FALSE
  )
  support <- .ps_ms_count_nonzero_units(activity, rownames(activity), colnames(activity),
    sparse_min_nonzero, sparse_min_fraction)
  out <- cbind(out, support[, setdiff(names(support), "target"), drop = FALSE])
  out
}

######################################################
############## Market plot construction ##############
######################################################

.ps_pm_quadrant_background <- function(palette, x_tol, y_tol) {
  list(
    ggplot2::annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf,
      fill = palette[["Q1"]], alpha = .08),
    ggplot2::annotate("rect", xmin = -Inf, xmax = 0, ymin = 0, ymax = Inf,
      fill = palette[["Q2"]], alpha = .08),
    ggplot2::annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0,
      fill = palette[["Q3"]], alpha = .08),
    ggplot2::annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0,
      fill = palette[["Q4"]], alpha = .08),
    ggplot2::annotate("rect", xmin = -x_tol, xmax = x_tol,
      ymin = -Inf, ymax = Inf, fill = "#FFF2CC"),
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf,
      ymin = -y_tol, ymax = y_tol, fill = "#FFF2CC")
  )
}

.ps_pm_build_market_plot <- function(psobj, metadata, group, reference, comparison,
                                     alpha = FALSE, palette = NULL,
                                     output = c("plot", "table", "both"),
                                     control_total_load = TRUE, .target = NULL, ...) {
  if (inherits(psobj, "ps_analysis_view")) {
    .ps_au_validate_analysis_view(psobj)
  } else if (!inherits(psobj, "psobj")) {
    stop("psobj must be a PathwaySpectra object or a validated ps_analysis_view.")
  }
  if (!is.logical(alpha) || length(alpha) != 1L || is.na(alpha)) {
    stop("alpha must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(control_total_load) || length(control_total_load) != 1L ||
    is.na(control_total_load)) {
    stop("control_total_load must be TRUE or FALSE.", call. = FALSE)
  }
  output <- match.arg(output)
  dots <- .ps_fap_check_extra_options(
    list(...),
    c("market_model", "market_weighting", "top_per_quadrant", "top_per_quad",
      "label_unknown_top_n", "label_size", "point_size", "x_tolerance",
      "y_tolerance", "title", "size_by", "point_size_range",
      "show_residual_segments", "label_format", "label_pathways", "sparse_min_nonzero", "sparse_min_fraction"),
    "ps_market_plot"
  )
  market_model <- .ps_mf_match_market_model(
    dots$market_model %||% "bounded_logit_lm"
  )
  market_weighting <- .ps_mf_check_market_weights(market_model, dots$market_weighting %||% "energy")
  x_tolerance <- as.numeric(dots$x_tolerance %||% 0.01)
  y_tolerance <- as.numeric(dots$y_tolerance %||% 0.01)
  if (length(x_tolerance) != 1L || length(y_tolerance) != 1L ||
    !is.finite(x_tolerance) || !is.finite(y_tolerance) ||
    x_tolerance < 0 || y_tolerance < 0) {
    stop("x_tolerance and y_tolerance must be non-negative finite numbers.",
      call. = FALSE)
  }
  sparse_min_nonzero <- dots$sparse_min_nonzero %||% 10
  sparse_min_fraction <- dots$sparse_min_fraction %||% 0.05
  controls <- .ps_rmar_market_plot_options(dots, alpha = alpha)
  tab <- .ps_pm_market_coordinates(
    psobj, metadata, group, reference, comparison,
    control_total_load = control_total_load,
    sparse_min_nonzero = sparse_min_nonzero, sparse_min_fraction = sparse_min_fraction
  )
  names(tab)[names(tab) == "pathway"] <- "Pathway"
  if (!is.null(.target)) {
    absent <- setdiff(.target, tab$Pathway)
    if (length(absent)) stop("target not found: ", paste(absent, collapse = ", "), call. = FALSE)
  }
  estimand <- if (!alpha) "not_requested" else if (is.null(.target))
    "common_market" else "target_loo"
  tab$alpha_estimand <- estimand
  tab$market_expected <- NA_real_
  tab$alpha <- NA_real_
  tab$n_market <- NA_integer_
  tab$market_intercept <- NA_real_
  tab$market_slope <- NA_real_
  tab$coefficient_scale <- NA_character_
  tab$fit_cor2_original_scale <- NA_real_
  tab$market_model <- NA_character_
  tab$market_model_id <- NA_character_
  tab$weight <- NA_real_
  tab$weight_source <- NA_character_
  tab$excluded <- NA_character_
  tab$error_message <- NA_character_
  tab$normal_quadrant <- .ps_aq_label_quadrants(
    tab$dShare, tab$dStrength, x_tol = x_tolerance, y_tol = y_tolerance
  )
  tab$alpha_quadrant <- NA_character_
  tab$alpha_status <- if (alpha) "not_evaluable" else "not_requested"
  contrast_text <- paste0("Delta = ", comparison, " - ", reference)

  if (!isTRUE(alpha)) {
    tab$plot_y <- tab$dStrength
    tab$quadrant_code <- tab$normal_quadrant
    tab$status <- ifelse(
      !is.finite(tab$dShare) | !is.finite(tab$dStrength),
      ifelse(grepl("^not_evaluable", tab$load_adjustment_status),
        tab$load_adjustment_status, "not_evaluable"),
      ifelse(tab$normal_quadrant == "boundary", "near_axis", "ok")
    )
    partial <- tab$role == "known" & !tab$projection_known_eligible &
      is.finite(tab$dShare) & is.finite(tab$dStrength)
    tab$status[partial] <- "partial_coverage"
    title <- dots$title %||% "Pathway Share and Activity"
  } else {
    ineligible <- tab$role == "known" & !tab$projection_known_eligible
    .ps_pm_require_coverage(tab$Pathway[ineligible])
    tab$status <- ifelse(tab$role == "unknown", "unknown_program",
      ifelse(grepl("^not_evaluable", tab$load_adjustment_status),
        tab$load_adjustment_status, "not_evaluable"))
    sparse_hit <- tab$role == "known" & !tab$sparse_pass &
      !grepl("^not_evaluable", tab$load_adjustment_status)
    tab$status[sparse_hit] <- "too_sparse"
    tab$alpha_status <- tab$status
    finite_known <- tab$role == "known" & is.finite(tab$dShare) &
      is.finite(tab$dStrength) & tab$sparse_pass
    tab$n_market[tab$role == "known"] <- sum(finite_known)
    coords <- data.frame(
      target = tab$Pathway[finite_known], dShare = tab$dShare[finite_known],
      dStrength = tab$dStrength[finite_known], stringsAsFactors = FALSE
    )
    selected <- if (is.null(.target)) coords$target else intersect(.target, coords$target)
    if (!is.null(.target)) {
      unselected <- !tab$Pathway %in% .target
      tab$status[unselected] <- "not_requested"
      tab$alpha_status[unselected] <- "not_requested"
      tab$alpha_estimand[unselected] <- "not_requested"
    }
    if (nrow(coords) >= 3L && length(selected)) {
      residuals <- .ps_aet_score_market_coords(
        coords, selected, estimand, market_model, market_weighting
      )
      for (target in selected) {
        i <- match(target, tab$Pathway)
        residual <- residuals[[target]]
        if (inherits(residual, "error")) {
          tab$status[i] <- "reference_fit_failed"
          tab$alpha_status[i] <- "reference_fit_failed"
          tab$error_message[i] <- conditionMessage(residual)
          next
        }
        fields <- intersect(
          c("market_expected", "alpha", "n_market", "market_intercept",
            "market_slope", "coefficient_scale", "fit_cor2_original_scale",
            "market_model", "market_model_id", "weight",
            "weight_source", "excluded"),
          names(residual)
        )
        for (field in fields) tab[[field]][i] <- residual[[field]][1L]
        if (identical(residual$status[1L], "not_evaluable_market_prediction")) {
          tab$status[i] <- tab$alpha_status[i] <- residual$status[1L]
          tab$error_message[i] <- residual$error_message[1L]
          next
        }
        tab$alpha_status[i] <- if (abs(tab$dStrength[i]) >= 1 - 1e-12) {
          "delta_at_limit"
        } else "ok"
        tab$status[i] <- tab$alpha_status[i]
      }
    } else {
      selected_rows <- tab$Pathway %in% selected
      tab$status[selected_rows] <- "too_few_reference_points"
      tab$alpha_status[selected_rows] <- "too_few_reference_points"
    }
    tab$alpha_quadrant <- .ps_aq_label_quadrants(
      tab$dShare, tab$alpha, x_tol = x_tolerance, y_tol = y_tolerance
    )
    axis_boundary <- tab$alpha_quadrant == "boundary" & is.finite(tab$alpha)
    tab$status[axis_boundary & tab$status == "ok"] <- "near_axis"
    tab$alpha_status[axis_boundary & tab$alpha_status == "ok"] <-
      "near_axis"
    tab$plot_y <- tab$alpha
    tab$quadrant_code <- tab$alpha_quadrant
    title <- dots$title %||% .ps_pm_alpha_plot_title(.target)
  }
  omit <- c("control_total_load_requested", "load_adjustment_applied",
    "n_reference", "n_comparison", "support_source", "n_share_reference",
    "n_share_comparison", "raw_constant")
  tab <- tab[, !names(tab) %in% omit, drop = FALSE]
  tab$market_evaluability_reason <- rep(NA_character_, nrow(tab))
  if (alpha) {
    not_evaluable <- startsWith(tab$alpha_status, "not_evaluable") | tab$alpha_status == "too_sparse"
    tab$market_evaluability_reason[not_evaluable] <- tab$alpha_status[not_evaluable]
    insufficient <- tab$alpha_status == "too_few_reference_points"
    tab$market_evaluability_reason[insufficient] <-
      "insufficient_evaluable_reference_after_support_rules"
    failed_prediction <- tab$alpha_status == "not_evaluable_market_prediction"
    tab$market_evaluability_reason[failed_prediction] <- tab$error_message[failed_prediction]
  }
  .ps_pm_draw_market_plot(
    tab, alpha = alpha, palette = palette, reference = reference,
    comparison = comparison, market_model = market_model,
    title = title, controls = controls, output = output,
    settings = list(
      group = group, reference = reference, comparison = comparison,
      alpha_estimand = estimand, selected_targets = .target,
      x_tolerance = x_tolerance, y_tolerance = y_tolerance,
      control_total_load_requested = control_total_load,
      sparse_min_nonzero = sparse_min_nonzero, sparse_min_fraction = sparse_min_fraction,
      projection_known_partial_count = sum(tab$role == "known" &
        !tab$projection_known_eligible)
    )
  )
}

.ps_pm_alpha_plot_title <- function(targets) {
  if (!length(targets)) return("Pathway excess return")
  if (length(targets) == 1L)
    return(paste0(.ps_rmar_market_labels(targets), ", excess return with the target left out of the market fit"))
  "Excess return with each target left out of its market fit"
}

.ps_pm_draw_market_plot <- function(tab, alpha, palette, reference, comparison,
                                    market_model, title, controls, output,
                                    settings) {
  top_per_quadrant <- controls$top_per_quadrant
  label_unknown_top_n <- controls$label_unknown_top_n
  label_size <- controls$label_size
  point_size <- controls$point_size
  size_by <- controls$size_by
  contrast_text <- paste(comparison, "\u2212", reference)
  target <- settings$selected_targets
  if (isTRUE(alpha) && length(target) == 1L) {
    target_alpha <- tab$alpha[match(target, tab$Pathway)]
    if (is.finite(target_alpha))
      contrast_text <- paste0(contrast_text, ", \u03b1 = ", .ps_ph_format_fixed(target_alpha, 3L))
  }
  corners <- c(Q1 = "Double Down", Q2 = "Clean Cut", Q3 = "Cash Drag", Q4 = "Value Trap")
  default_quadrant_palette <- stats::setNames(yting_palette("quadrant")[corners], names(corners))
  y_label <- if (alpha) "Excess return \u03b1" else if (settings$control_total_load_requested)
    "Cliff's \u03b4 of adjusted Activity" else "Cliff's \u03b4 of raw Activity"

  quadrant_palette <- .ps_ph_map_role_colors(
    c("Q1", "Q2", "Q3", "Q4"), palette, default = default_quadrant_palette
  )
  plot_tab <- tab[is.finite(tab$dShare) & is.finite(tab$plot_y), , drop = FALSE]
  plot_tab$quadrant_code <- factor(
    plot_tab$quadrant_code, levels = c("Q1", "Q2", "Q3", "Q4", "boundary")
  )
  plot_tab$role <- factor(plot_tab$role, levels = c("known", "unknown"))
  plot_tab$radius <- plot_tab$dShare^2 + plot_tab$plot_y^2
  labels <- plot_tab[0, , drop = FALSE]
  if (nrow(plot_tab) && top_per_quadrant > 0L) {
    known_rows <- which(plot_tab$role == "known" &
      as.character(plot_tab$quadrant_code) %in% c("Q1", "Q2", "Q3", "Q4"))
    if (length(known_rows)) {
      picked <- unlist(lapply(split(
        known_rows, as.character(plot_tab$quadrant_code[known_rows])
      ), function(idx) {
        idx[utils::head(order(plot_tab$radius[idx], decreasing = TRUE),
          top_per_quadrant)]
      }), use.names = FALSE)
      labels <- plot_tab[picked, , drop = FALSE]
    }
  }
  if (nrow(plot_tab) && label_unknown_top_n > 0L && any(plot_tab$role == "unknown")) {
    unknown_rows <- which(plot_tab$role == "unknown")
    picked_unknown <- unknown_rows[utils::head(
      order(plot_tab$radius[unknown_rows], decreasing = TRUE),
      label_unknown_top_n
    )]
    labels <- unique(rbind(labels, plot_tab[picked_unknown, , drop = FALSE]))
  }
  absent <- setdiff(controls$label_pathways, tab$Pathway)
  if (length(absent))
    stop("label_pathways IDs not found: ", paste(absent, collapse = ", "), call. = FALSE)
  requested <- union(controls$label_pathways, target)
  labels <- unique(rbind(labels, plot_tab[plot_tab$Pathway %in% requested, , drop = FALSE]))
  colour_values <- c(quadrant_palette, boundary = "#8C8C8C")
  # Include every point in the repel layer so that labels avoid unlabeled points.
  repel_tab <- plot_tab
  repel_tab$.ps_display_label <- rep("", nrow(repel_tab))
  label_id <- match(labels$Pathway, plot_tab$Pathway)
  text <- .ps_rmar_market_labels(labels$Pathway, controls$label_format %||% "pretty")
  repel_tab$.ps_display_label[label_id] <- .ps_ph_wrap_labels(text, 35L)
  corner_tab <- if (isTRUE(alpha)) data.frame(
    code = names(corners), label = unname(corners),
    x = c(Inf, -Inf, -Inf, Inf), y = c(Inf, Inf, -Inf, -Inf),
    hj = c(1.06, -.06, -.06, 1.06), vj = c(1.45, 1.45, -.45, -.45)
  )
  corner_size <- 3
  boundary_present <- any(plot_tab$quadrant_code == "boundary")
  unknown_present <- any(plot_tab$role == "unknown")
  # Keep both sides of zero visible when all points lie on one side of an axis.
  axis_span <- function(x, tol) {
    span <- range(c(x, 0, -tol, tol), finite = TRUE)
    extent <- max(abs(span), .01)
    range(span, c(-.12, .12) * extent)
  }
  x_range <- axis_span(plot_tab$dShare, settings$x_tolerance)
  y_range <- axis_span(plot_tab$plot_y, settings$y_tolerance)
  if (isTRUE(alpha) && length(target)) y_range <- range(y_range, -.1, .1)
  repel_size <- if (identical(size_by, "abs_alpha")) max(controls$point_size_range) else point_size
  p <- ggplot2::ggplot(plot_tab, ggplot2::aes(x = .data$dShare, y = .data$plot_y)) +
    .ps_pm_quadrant_background(quadrant_palette, settings$x_tolerance, settings$y_tolerance) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .35, colour = "#BDBDBD") +
    ggplot2::geom_vline(xintercept = 0, linewidth = .35, colour = "#BDBDBD") +
    {
      if (controls$show_residual_segments && nrow(plot_tab)) ggplot2::geom_segment(
        ggplot2::aes(xend = .data$dShare, y = 0, yend = .data$plot_y),
        colour = "gray50", alpha = .30, linewidth = .3
      )
    } +
    {
      if (length(label_id)) .ps_ml_market_label_layer(repel_tab, label_size, repel_size, corner_tab, corner_size)
    } +
    {
      if (identical(size_by, "abs_alpha")) ggplot2::geom_point(
        ggplot2::aes(colour = .data$quadrant_code, shape = .data$role, size = abs(.data$alpha)),
        stroke = .6, fill = "white", alpha = .9
      ) else ggplot2::geom_point(
        ggplot2::aes(colour = .data$quadrant_code, shape = .data$role),
        size = point_size, stroke = .6, fill = "white", alpha = .9
      )
    } +
    {
      if (identical(size_by, "abs_alpha")) ggplot2::scale_size_continuous(
        name = "|\u03b1|", range = controls$point_size_range, breaks = .ps_ph_size_legend_breaks
      )
    } +
    {
      if (isTRUE(alpha)) ggplot2::geom_text(
        data = corner_tab, inherit.aes = FALSE, show.legend = FALSE,
        ggplot2::aes(x = .data$x, y = .data$y, label = .data$label, colour = .data$code,
          hjust = .data$hj, vjust = .data$vj),
        fontface = "bold", size = corner_size
      )
    } +
    ggplot2::scale_colour_manual(
      values = colour_values, breaks = "boundary", labels = "Boundary band", name = NULL,
      guide = if (boundary_present) ggplot2::guide_legend(order = 2,
        override.aes = list(size = 2.5, alpha = 1)) else "none"
    ) +
    ggplot2::scale_shape_manual(
      values = c(known = 16, unknown = 21), labels = c(known = "Known", unknown = "Unknown module"),
      name = "Program type", guide = if (unknown_present) ggplot2::guide_legend(order = 1,
        override.aes = list(size = 2.5, alpha = 1)) else "none"
    ) +
    ggplot2::expand_limits(x = x_range, y = y_range) +
    ggplot2::scale_x_continuous(labels = .ps_ph_format_number,
      expand = ggplot2::expansion(mult = c(.10, .10))) +
    ggplot2::scale_y_continuous(labels = .ps_ph_format_number,
      expand = ggplot2::expansion(mult = c(.19, .19))) +
    ggplot2::labs(x = "\u0394Share (pp)", y = y_label, title = title,
      subtitle = contrast_text) + .ps_ph_plot_theme() +
    ggplot2::theme(legend.justification = "right")

  attr(p, "ps_data") <- tab
  attr(p, "ps_contrast") <- paste0(comparison, " - ", reference)
  attr(p, "ps_palette") <- quadrant_palette
  .ps_rmar_return_market_plot(p, tab, output, list(
    alpha = alpha, market_model = market_model, title = title, controls = controls,
    palette = quadrant_palette, settings = settings
  ))
}

.ps_rmar_market_plot_options <- function(dots = list(), alpha = TRUE,
                                         defaults = list()) {
  base <- list(
    top_per_quadrant = 3L, label_unknown_top_n = 10L,
    label_size = 2.7, point_size = 2.2, size_by = "none",
    point_size_range = c(1.8, 6), show_residual_segments = FALSE,
    label_format = "pretty", label_pathways = character()
  )
  base <- utils::modifyList(base, defaults)
  if (!is.null(dots[["top_per_quad"]]) && !is.null(dots[["top_per_quadrant"]])) {
    stop("Supply only one of top_per_quad and top_per_quadrant.", call. = FALSE)
  }
  if (!is.null(dots[["top_per_quad"]])) {
    dots$top_per_quadrant <- dots[["top_per_quad"]]
    dots[["top_per_quad"]] <- NULL
  }
  controls <- utils::modifyList(base, dots[intersect(names(dots), names(base))])
  for (name in c("top_per_quadrant", "label_unknown_top_n")) {
    value <- controls[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < 0 || value != as.integer(value)) {
      stop(name, " must be one non-negative integer.", call. = FALSE)
    }
    controls[[name]] <- as.integer(value)
  }
  for (name in c("label_size", "point_size")) {
    value <- controls[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value <= 0) {
      stop(name, " must be one positive number.", call. = FALSE)
    }
  }
  requested <- controls$label_pathways
  if (!is.null(requested) && (!is.character(requested) || anyNA(requested) || any(!nzchar(requested)))) {
    stop("label_pathways must contain non-empty pathway IDs.", call. = FALSE)
  }
  controls$label_pathways <- unique(as.character(requested))
  controls$size_by <- match.arg(controls$size_by, c("none", "abs_alpha"))
  controls$label_format <- match.arg(controls$label_format, c("id", "pretty"))
  if (!isTRUE(alpha) && identical(controls$size_by, "abs_alpha")) {
    stop("size_by = 'abs_alpha' requires an alpha result; plots with alpha = FALSE do not compute alpha.",
      call. = FALSE)
  }
  range <- controls$point_size_range
  if (!is.numeric(range) || length(range) != 2L || any(!is.finite(range)) ||
    any(range <= 0) || range[2L] < range[1L]) {
    stop("point_size_range must contain two increasing positive sizes.", call. = FALSE)
  }
  stems <- controls$show_residual_segments
  if (!is.logical(stems) || length(stems) != 1L || is.na(stems)) {
    stop("show_residual_segments must be TRUE or FALSE.", call. = FALSE)
  }
  controls
}

.ps_rmar_return_market_plot <- function(plot, table, output, spec) {
  if (output == "plot") return(plot)
  if (output == "table") return(table)
  structure(list(plot = plot, table = table),
    class = c("ps_market_result", "list"), ps_market_spec = spec)
}


# Bounded fitting uses lm on the logit scale. Its interval and the linear
# model interval are pointwise fitted-mean limits (estimate +/- 1.96 SE).
# Bounded limits are back-transformed. Robust and Theil-Sen fits omit limits.

#########################################################
############## Market models and residuals ##############
#########################################################

.ps_mf_match_market_model <- function(market_model) {
  match.arg(market_model, c("bounded_logit_lm", "rlm", "lm", "theil_sen"))
}

.ps_mf_check_market_weights <- function(market_model, market_weighting,
                                        reference_weights = NULL) {
  market_model <- .ps_mf_match_market_model(market_model)
  market_weighting <- match.arg(market_weighting, c("energy", "uniform"))
  if (identical(market_model, "theil_sen") &&
    (!identical(market_weighting, "uniform") || !is.null(reference_weights))) {
    stop("theil_sen supports only market_weighting='uniform' with no reference_weights.",
      call. = FALSE)
  }
  market_weighting
}

.ps_mf_fit_bounded_logit <- function(x, y, w = NULL) {
  p  <- pmin(pmax((y + 1) / 2, 1e-6), 1 - 1e-6)
  z  <- stats::qlogis(p)
  df <- data.frame(z = z, x = x, w = if (is.null(w)) 1 else w)
  fit <- stats::lm(z ~ x, data = df, weights = w)
  list(intercept = unname(stats::coef(fit)[1]), beta = unname(stats::coef(fit)[2]),
    method = "bounded_logit_lm", model_id = "bounded_logit_lm_v1",
    coefficient_scale = "logit_transformed_strength",
    R2 = suppressWarnings(stats::cor(y, 2 * stats::plogis(stats::predict(fit)) - 1, use = "pair")^2),
    predict_fun = function(xnew) {
      pr <- stats::predict(fit, newdata = data.frame(x = xnew), se.fit = TRUE)
      cbind(y = 2 * stats::plogis(pr$fit) - 1,
        yl = 2 * stats::plogis(pr$fit - 1.96 * pr$se.fit) - 1,
        yh = 2 * stats::plogis(pr$fit + 1.96 * pr$se.fit) - 1)
    })
}

.ps_mf_fit_linear <- function(x, y, w) {
  fit <- stats::lm(y ~ x, weights = w)
  list(intercept = unname(stats::coef(fit)[1]), beta = unname(stats::coef(fit)[2]),
    method = "lm", model_id = "lm_v1", coefficient_scale = "original_strength", R2 = NA,
    predict_fun = function(xnew) {
      pr <- stats::predict(fit, newdata = data.frame(x = xnew), se.fit = TRUE)
      cbind(y = pr$fit, yl = pr$fit - 1.96 * pr$se.fit, yh = pr$fit + 1.96 * pr$se.fit)
    })
}

.ps_mf_fit_robust_linear <- function(x, y, w) {
  fit <- MASS::rlm(y ~ x, weights = w)
  list(intercept = unname(stats::coef(fit)[1]), beta = unname(stats::coef(fit)[2]),
    method = "rlm", model_id = "rlm_v1", coefficient_scale = "original_strength", R2 = NA,
    predict_fun = function(xnew) {
      pr <- stats::predict(fit, newdata = data.frame(x = xnew))
      cbind(y = as.numeric(pr), yl = NA, yh = NA)
    })
}

.ps_mf_fit_theil_sen <- function(x, y, w) {
  if (!is.numeric(w) || length(w) != length(x) ||
    anyNA(w) || any(!is.finite(w)) || any(w != 1)) {
    stop("theil_sen requires uniform unit weights.", call. = FALSE)
  }
  theil <- function(x, y) {
    n <- length(x)
    s <- c()
    for (i in 1:(n - 1)) {
      dx <- x[(i + 1):n] - x[i]
      dy <- y[(i + 1):n] - y[i]
      k <- dx != 0
      if (any(k)) s <- c(s, dy[k] / dx[k])
    }
    b <- stats::median(s, na.rm = TRUE)
    a <- stats::median(y - b * x, na.rm = TRUE)
    c(a = a, b = b)
  }
  ab <- theil(x, y)
  list(intercept = unname(ab["a"]), beta = unname(ab["b"]), method = "theil_sen",
    model_id = "theil_sen_v1", coefficient_scale = "original_strength", R2 = NA,
    effective_weighting = "uniform",
    predict_fun = function(xnew) {
      cbind(y = ab["a"] + ab["b"] * xnew, yl = NA, yh = NA)
    })
}


.ps_mf_market_weights <- function(x, y, market_weighting = c("energy", "uniform")) {
  w <- switch(market_weighting, energy = sqrt(x^2 + y^2), uniform = rep(1, length(x)))
  w[!is.finite(w)] <- 1
  w
}

.ps_mf_fit_market <- function(x, y, w,
                              market_model = c("bounded_logit_lm", "rlm", "lm", "theil_sen"),
                              market_weighting = NULL,
                              weight_source = c("computed", "provided")) {
  fit <- switch(market_model,
    bounded_logit_lm = .ps_mf_fit_bounded_logit(x, y, w = w),
    rlm       = .ps_mf_fit_robust_linear    (x, y, w = w),
    lm        = .ps_mf_fit_linear     (x, y, w = w),
    theil_sen = .ps_mf_fit_theil_sen     (x, y, w = w))
  fit$effective_weighting <- if (weight_source == "provided")
    "provided_reference_weights" else if (identical(market_model, "theil_sen"))
    "uniform" else market_weighting
  fit
}

.ps_mf_prediction_issue <- function(expected, market_model) {
  reason <- rep(NA_character_, length(expected))
  reason[!is.finite(expected)] <- "Non-finite query prediction."
  if (identical(market_model, "bounded_logit_lm"))
    reason[is.finite(expected) & abs(expected) >= 1] <- "Bounded query prediction fell outside (-1, 1)."
  reason
}



# Fit a single reference market for an explicit exclusion set, or leave each target out in turn.
.ps_mr_market_residual <- function(coords, target, exclude = NULL,
                                   market_model = c("bounded_logit_lm", "rlm", "lm", "theil_sen"),
                                   market_weighting = c("energy", "uniform"),
                                   reference_weights = NULL) {
  market_model <- .ps_mf_match_market_model(market_model)
  market_weighting <- .ps_mf_check_market_weights(
    market_model, match.arg(market_weighting), reference_weights)
  coords <- .ps_mr_check_coordinates(coords, market_model)

  if (!is.character(target) || !length(target) || anyNA(target) || any(!nzchar(target))) {
    stop("`target` must contain one or more non-empty pathway names.")
  }
  missing_target <- setdiff(target, coords$target)
  if (length(missing_target)) {
    stop("target not found in `coords`: ", paste(missing_target, collapse = ", "), call. = FALSE)
  }
  if (!is.null(exclude)) {
    if (!is.character(exclude) || anyNA(exclude) || any(!nzchar(exclude))) {
      stop("`exclude` must be a character vector of non-empty pathway names.")
    }
    missing_exclude <- setdiff(unique(exclude), coords$target)
    if (length(missing_exclude)) {
      stop("exclude pathway(s) not found in `coords`: ",
        paste(missing_exclude, collapse = ", "))
    }
  }

  market_weights <- .ps_mr_align_weights(reference_weights, coords, market_weighting)
  weight_source <- if (is.null(reference_weights)) "computed" else "provided"

  fit_market <- function(excluded_targets) {
    keep <- !coords$target %in% excluded_targets
    reference_coords <- coords[keep, , drop = FALSE]
    fit_weights <- market_weights[keep]
    if (nrow(reference_coords) < 2L) {
      stop(sprintf("Need >= 2 pathways left after exclusion to fit the market; got %d.",
        nrow(reference_coords)))
    }
    if (length(unique(reference_coords$dShare)) < 2L) {
      stop("Cannot fit the market after exclusion: no dShare variation remains.")
    }
    if (!any(is.finite(fit_weights) & fit_weights > 0)) {
      stop("Cannot fit the market after exclusion: all market weights are zero or non-finite.")
    }
    fit <- .ps_mf_fit_market(
      reference_coords$dShare, reference_coords$dStrength, unname(fit_weights),
      market_model = market_model, market_weighting = market_weighting,
      weight_source = weight_source
    )
    if (!is.finite(fit$intercept) || !is.finite(fit$beta)) {
      stop("Market fit returned non-finite coefficients after exclusion.")
    }
    list(fit = fit, n_market = nrow(reference_coords))
  }

  # An explicit exclusion vector fixes the reference for all targets.
  shared_market <- if (!is.null(exclude)) fit_market(exclude) else NULL
  target_results <- lapply(target, function(target_name) {
    if (is.null(exclude)) {
      drop <- target_name
      target_market <- fit_market(drop)
    } else {
      drop <- exclude
      target_market <- shared_market
    }
    fit <- target_market$fit
    target_row <- coords[match(target_name, coords$target), ]
    expected <- as.numeric(fit$predict_fun(target_row$dShare)[, "y"])
    prediction_issue <- .ps_mf_prediction_issue(expected, market_model)
    if (!is.na(prediction_issue)) {
      expected <- NA_real_
    }
    data.frame(
      target           = target_name,
      dShare           = target_row$dShare,
      dStrength        = target_row$dStrength,
      market_expected  = expected,
      alpha            = target_row$dStrength - expected,
      n_market         = target_market$n_market,
      market_intercept = fit$intercept,
      market_slope     = fit$beta,
      coefficient_scale = fit$coefficient_scale,
      fit_cor2_original_scale = as.numeric(fit$R2 %||% NA_real_),
      market_model     = fit$method,
      market_model_id  = fit$model_id,
      market_weighting = market_weighting,
      effective_weighting = fit$effective_weighting,
      weight           = unname(market_weights[match(target_name, coords$target)]),
      weight_source    = weight_source,
      excluded         = paste(drop, collapse = ";"),
      status           = if (is.na(prediction_issue)) "ok" else "not_evaluable_market_prediction",
      error_message    = prediction_issue,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, target_results)
}


.ps_mr_check_coordinates <- function(coords, market_model = NULL) {
  if (!is.data.frame(coords)) stop("`coords` must be a data frame.")
  need <- c("target", "dShare", "dStrength")
  miss <- setdiff(need, names(coords))
  if (length(miss)) {
    stop("`coords` is missing column(s): ", paste(miss, collapse = ", "))
  }
  coords <- coords[, need, drop = FALSE]
  coords$target <- as.character(coords$target)
  if (!nrow(coords)) stop("`coords` has no rows.")
  if (anyNA(coords$target) || any(!nzchar(coords$target))) {
    stop("`coords$target` must be non-empty, non-missing names.")
  }
  if (anyDuplicated(coords$target)) {
    stop("`coords$target` must be unique; duplicated: ",
      paste(unique(coords$target[duplicated(coords$target)]), collapse = ", "))
  }
  for (v in c("dShare", "dStrength")) {
    if (!is.numeric(coords[[v]]) || !all(is.finite(coords[[v]]))) {
      stop(sprintf("`coords$%s` must be finite numeric.", v))
    }
  }
  if (identical(market_model, "bounded_logit_lm") &&
    any(coords$dStrength < -1 | coords$dStrength > 1)) {
    stop("`market_model = \"bounded_logit_lm\"` requires dStrength within [-1, 1].")
  }
  coords
}

.ps_mr_align_weights <- function(reference_weights, coords, market_weighting) {
  if (is.null(reference_weights)) {
    return(stats::setNames(
      .ps_mf_market_weights(coords$dShare, coords$dStrength, market_weighting),
      coords$target))
  }
  if (!is.numeric(reference_weights) || !length(reference_weights)) {
    stop("`reference_weights` must be a non-empty numeric vector.", call. = FALSE)
  }
  nm <- names(reference_weights)
  if (is.null(nm) || anyNA(nm) || any(!nzchar(nm))) {
    stop("Name every entry in `reference_weights` with its reference target.", call. = FALSE)
  }
  if (anyDuplicated(nm)) {
    stop("`reference_weights` names must be unique; duplicated: ",
      paste(unique(nm[duplicated(nm)]), collapse = ", "), call. = FALSE)
  }
  if (!setequal(nm, coords$target)) {
    stop("`reference_weights` names must match `coords$target` exactly (order may differ).",
         call. = FALSE)
  }
  if (!all(is.finite(reference_weights)) || any(reference_weights < 0)) {
    stop("`reference_weights` must be finite and non-negative.", call. = FALSE)
  }
  reference_weights[coords$target]
}


######################################################
############## Labels and alpha support ##############
######################################################

# Draw leaders before points so markers cover the line ends.
.ps_ml_market_label_layer <- function(data, text_size, point_size, corners = NULL, corner_size = 3) {
  ggplot2::layer(
    geom = .ps_market_text, stat = "identity", position = "identity",
    data = data, mapping = ggplot2::aes(label = .data$.ps_display_label),
    show.legend = FALSE, inherit.aes = TRUE,
    params = list(corners = corners, corner_size = corner_size,
      size = text_size, lineheight = .9, point.size = point_size, min.segment.length = 0,
      colour = "black")
  )
}

.ps_aq_label_quadrants <- function(x, y, x_tol = 0.01, y_tol = 0.01) {
  if (!is.numeric(x) || !is.numeric(y) || length(x) != length(y)) {
    stop("`x` and `y` must be numeric vectors of equal length.")
  }
  .ps_aq_check_nonnegative(x_tol, "x_tol")
  .ps_aq_check_nonnegative(y_tol, "y_tol")

  quadrant <- rep(NA_character_, length(x))
  finite_coordinates <- is.finite(x) & is.finite(y)
  boundary <- finite_coordinates & (abs(x) <= x_tol | abs(y) <= y_tol)
  quadrant[boundary] <- "boundary"

  # Either coordinate within tolerance takes precedence over the quadrant.
  assign_quadrant <- finite_coordinates & !boundary
  quadrant[assign_quadrant & x > 0 & y > 0] <- "Q1"
  quadrant[assign_quadrant & x < 0 & y > 0] <- "Q2"
  quadrant[assign_quadrant & x < 0 & y < 0] <- "Q3"
  quadrant[assign_quadrant & x > 0 & y < 0] <- "Q4"
  quadrant
}

.ps_aq_check_nonnegative <- function(x, name, allow_infinite = FALSE) {
  ok_value <- length(x) == 1L && !is.na(x) &&
    (is.finite(x) || (allow_infinite && is.infinite(x) && x > 0)) && x >= 0
  if (!ok_value) {
    suffix <- if (allow_infinite) " or positive infinity" else ""
    stop("`", name, "` must be one non-negative finite number", suffix, ".")
  }
  invisible(TRUE)
}

# Return one residual row or fit error per target. Common-market scores
# reuse one fit; leave-one-out scores fit each target's reference separately.
.ps_aet_score_market_coords <- function(coords, target = coords$target,
                                        alpha_estimand = c("common_market", "target_loo"),
                                        market_model = "bounded_logit_lm",
                                        market_weighting = "energy") {
  alpha_estimand <- match.arg(alpha_estimand)
  score <- function(selected, common) tryCatch(
    {
      if (common) .ps_mr_market_residual(coords, target = selected, exclude = character(),
        market_model = market_model, market_weighting = market_weighting)
      else .ps_mr_market_residual(coords, target = selected,
        market_model = market_model, market_weighting = market_weighting)
    },
    error = function(e) e)
  if (alpha_estimand == "common_market") {
    residual <- score(target, TRUE)
    out <- lapply(seq_along(target), function(i) {
      if (inherits(residual, "error")) residual else residual[i, , drop = FALSE]
    })
  } else out <- lapply(target, score, common = FALSE)
  stats::setNames(out, target)
}

# Check the number of samples supporting each target.
.ps_ms_check_support_cutoffs <- function(sparse_min_nonzero = 10, sparse_min_fraction = 0.05) {
  if (!is.numeric(sparse_min_nonzero) || length(sparse_min_nonzero) != 1L ||
    !is.finite(sparse_min_nonzero) || sparse_min_nonzero < 0 ||
    sparse_min_nonzero != floor(sparse_min_nonzero))
    stop("sparse_min_nonzero must be one non-negative integer.", call. = FALSE)
  if (!is.numeric(sparse_min_fraction) || length(sparse_min_fraction) != 1L ||
    !is.finite(sparse_min_fraction) || sparse_min_fraction < 0 || sparse_min_fraction > 1)
    stop("sparse_min_fraction must be one number in [0,1].", call. = FALSE)
  list(min_nonzero = sparse_min_nonzero, min_fraction = sparse_min_fraction,
    enabled = sparse_min_nonzero > 0 || sparse_min_fraction > 0)
}

.ps_ms_count_nonzero_units <- function(raw_activity, units, targets,
                                       sparse_min_nonzero = 10, sparse_min_fraction = 0.05) {
  ctl <- .ps_ms_check_support_cutoffs(sparse_min_nonzero, sparse_min_fraction)
  raw_activity <- as.matrix(raw_activity)
  if (!is.numeric(raw_activity) || is.complex(raw_activity) ||
    is.null(rownames(raw_activity)) || is.null(colnames(raw_activity)) ||
    anyNA(rownames(raw_activity)) || anyNA(colnames(raw_activity)) ||
    anyDuplicated(rownames(raw_activity)) || anyDuplicated(colnames(raw_activity)) ||
    any(!nzchar(rownames(raw_activity))) || any(!nzchar(colnames(raw_activity))) ||
    !length(units) || anyNA(units) || anyDuplicated(units) ||
    any(!units %in% rownames(raw_activity)) || any(!targets %in% colnames(raw_activity)))
    stop("Sparse support requires raw coefficient activity with unique named axes covering the actual comparison units and targets.", call. = FALSE)
  h <- raw_activity[units, targets, drop = FALSE]
  if (any(h < 0, na.rm = TRUE)) stop("Raw coefficient activity cannot be negative.", call. = FALSE)
  finite <- vapply(seq_len(ncol(h)), function(j) all(is.finite(h[, j])), TRUE)
  nz <- colSums(h > 0)
  nz[!finite] <- NA_real_
  constant <- vapply(seq_len(ncol(h)), function(j)
    finite[j] && length(unique(h[, j])) < 2L, TRUE)
  n <- nrow(h)
  threshold <- max(ctl$min_nonzero, ctl$min_fraction * n)
  pass <- if (ctl$enabled) finite & !is.na(nz) & nz >= threshold else rep(TRUE, ncol(h))
  data.frame(target = targets, n_units = n, n_nonzero = as.integer(nz),
    nonzero_fraction = nz / n, sparse_threshold = threshold, sparse_pass = pass,
    sparse_status = ifelse(!ctl$enabled, "disabled", ifelse(!finite,
      "support_unavailable_nonfinite", ifelse(pass, "evaluable", "too_sparse"))),
    raw_constant = constant, support_source = "raw_coefficient_activity",
    stringsAsFactors = FALSE)
}
