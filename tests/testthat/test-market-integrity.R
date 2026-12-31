test_that("a flat load fit preserves cross-load ties and the common market", {
  ids <- paste0("s", 1:12)
  meta <- data.frame(group = rep(c("A", "B"), each = 6L), row.names = ids)
  activity <- cbind(
    A = rep(c(1, 1, 1, 4, 4, 4), 2),
    B = c(2, 4, 1, 6, 7, 3, 5, 4, 7, 1, 3, 3),
    C = c(2, 5, 1, 6, 3, 4, 5, 4, 5, 1, 1, 4)
  )
  rownames(activity) <- ids
  score <- function(total, index, change = 0, a = activity) {
    a[12, "A"] <- a[12, "A"] + change
    a <- cbind(a, D = total - rowSums(a))
    fit <- structure(list(analysis_activity = a[index, ],
      component_roles = setNames(rep("known", 4), LETTERS[1:4])), class = c("psobj", "list"))
    ps_market_plot(fit, meta, group.by = "group", group.1 = "B", group.2 = "A",
      alpha = TRUE, output = "table")
  }

  # With two load levels the OLS predictions equal the two stratum means.
  # Pairwise signs and a weighted logit fit give the reference values below.
  separate <- rep(c(20, 30), each = 6)
  crossed <- c(20, 20, 30, 20, 20, 30, 20, 30, 30, 20, 30, 30)
  for (index in list(1:12, 12:1)) {
    first <- score(separate, index)
    second <- score(crossed, index)
    expect_equal(first$dStrength, c(0, -4, 4, -4) / 36)
    expect_equal(second$dStrength, c(0, 2, -2, 1) / 36)
    expect_equal(first$alpha[1], 0.0083724243695974, tolerance = 1e-10)
    expect_equal(second$alpha[1], -0.0063014023144958, tolerance = 1e-10)
    expect_identical(c(first$quadrant_code[1], second$quadrant_code[1]), rep("boundary", 2))
    expect_equal(score(separate, index, 1e-7)$dStrength[1], -1 / 3)
    expect_equal(score(separate, index, 1e-12)$dStrength[1], -1 / 3)
  }

  # Both variables vary only slightly around nonzero baselines.
  narrow <- activity
  narrow[, "A"] <- rep(rep(c(1, 1 + 1e-11), each = 3), 2)
  load <- rep(c(20, 20 * (1 + 4e-6)), each = 6)
  for (index in list(1:12, 12:1, c(1, 7, 2, 8, 3, 9, 4, 10, 5, 11, 6, 12))) {
    flat <- score(load, index, a = narrow)
    expect_identical(flat$load_adjustment_status[1], "applied")
    expect_equal(flat$dStrength[1], 0)
    expect_equal(flat$alpha[1], 0.0069066826044641, tolerance = 1e-10)
  }
})

test_that("sloped fits preserve residual ties without losing small differences", {
  x <- rep(3:5, each = 4)
  group <- rep(c("A", "B"), each = 6)
  raw <- sinh(0.5 + 0.25 * x + rep(c(-0.2, 0.2), 6))
  tiny <- 1 + 1e-11 * rep(-1:1, each = 4)
  for (i in list(1:12, 12:1)) {
    adjusted <- function(y, load) {
      .ps_pm_load_strength(y[i], group[i], "A", "B", load[i], TRUE)$value
    }
    expect_equal(adjusted(raw, x), 0)
    expect_equal(adjusted(tiny, rep(3:4, 6)), 8 / 9)
  }
})

test_that("marker joins compare expression by gene and contrast unit", {
  d <- kronecker(diag(4), matrix(1, nrow = 2))
  dimnames(d) <- list(paste0(rep(LETTERS[1:4], each = 2), 1:2), LETTERS[1:4])
  x <- outer(1:8, 1:13, function(i, j) {
    1 + (i * j + i^2 + j^2) %% 17 + (i * 17 + j) / 1000
  })
  dimnames(x) <- list(rownames(d), paste0("s", 1:13))
  activity <- t(crossprod(d, x) / 2)
  meta <- data.frame(group = c(rep(c("A", "B"), each = 6), "other"),
    pair = c(rep(1:6, 2), NA), row.names = colnames(x))
  fit <- structure(list(
    origin_api = "ps_fit_bulk", training_scale = "supplied log-expression", fit_type = "bulk",
    analysis_expression = x, analysis_activity = activity, analysis_metadata = meta,
    component_roles = setNames(rep("known", 4), LETTERS[1:4]),
    fit = list(dictionary_matrix = d, raw_activity_matrix = activity,
      gene_sets = split(rownames(d), rep(LETTERS[1:4], each = 2)))
  ), class = c("psobj", "list"))
  markers <- function(expression, pair = NULL, metadata = meta) {
    fit$analysis_expression <- expression
    ps_find_markers(fit, metadata, group.by = "group", group.1 = "B", group.2 = "A",
      paired_by = pair, method = "welch_t")
  }
  join <- function(saved = NULL, object = fit) {
    ps_alpha_gene_sensitivity(object, meta, "A", markers = saved, group.by = "group",
      group.1 = "B", group.2 = "A")
  }
  reordered <- x
  reordered[1, 13] <- 99
  foreign <- x
  foreign[1, 1:12] <- rev(foreign[1, 1:12])
  for (pair in list(NULL, "pair")) {
    valid <- join(markers(x, pair))
    same <- join(markers(reordered[8:1, 13:1], pair, meta[13:1, ]))
    expect_equal(valid$de_delta[valid$gene == "A1"], -0.994)
    expect_equal(same$de_delta, valid$de_delta)
    expect_identical(same$delta_alpha, valid$delta_alpha)
    other <- fit
    other$gene_markers <- markers(foreign, pair)
    expect_error(join(other$gene_markers), "marker expression values")
    expect_error(join(object = other), "marker expression values")
  }
  meta_missing <- meta
  meta_missing$pair[1] <- NA
  expect_error(join(markers(x, "pair", meta_missing)), "incomplete pairs")
})

test_that("manual market inputs reject ambiguous columns before selection", {
  tab <- data.frame(target = LETTERS[1:5], dShare = c(-5, -3, 0, 2, 4),
    dStrength = c(-0.5, 0.7, 0.3, -0.4, 0.5), n_nonzero = 12, n_units = 12)
  curve <- data.frame(x = -2:2, y = (-2:2) / 10, lower = -0.4, upper = 0.4)
  result <- ps_alpha_from_coordinates(tab)
  expect_identical(ps_alpha_from_coordinates(tab[5:1], tab[5:1]), result)
  expect_error(ps_alpha_from_coordinates(cbind(tab, dStrength = -tab$dStrength)),
    "query column name: dStrength")
  expect_error(ps_alpha_from_coordinates(cbind(tab, n_nonzero = 1)),
    "query column name: n_nonzero")
  expect_error(ps_alpha_from_coordinates(tab, cbind(tab, dStrength = -tab$dStrength)),
    "reference column name: dStrength")
  plot <- ps_render_market(tab[5:1], "dShare", "dStrength", curve = curve[4:1])
  expect_identical(plot$data$.ps_market_y, tab$dStrength)
  expect_error(ps_render_market(cbind(result$table, alpha = 0), "dShare", "alpha",
    view = "quadrant"), "data column name: alpha")
  expect_error(ps_render_market(tab, "dShare", "dStrength", curve = cbind(curve, lower = 0)),
    "curve column name: lower")
})
