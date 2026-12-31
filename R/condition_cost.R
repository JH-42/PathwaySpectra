##############################################
############## Conditional cost ##############
##############################################

#' @title Condition cost with a fixed dictionary
#' @noMd
#' @description Compare residual sums of squares from two non-negative least-squares fits, with and without the target constraint \eqn{a^T H_{target}=b}. Both fits use the same expression and dictionary.
#' @param fit_or_projection A package fit or bulk projection. A list can also
#'   provide \code{complete_component_domain=TRUE}, \code{dictionary_matrix},
#'   \code{solver_expression} and \code{input_scale}. Include the component roles
#'   and original unit metadata when available. If you used
#'   \code{ps_aggregate_units()}, pass the object you supplied to that function.
#' @param target Exactly one fitted component ID.
#' @param contrast_weights Finite numeric vector with exactly one named entry per original profile. Values are aligned by ID without changing the expression matrix. Use NULL with the metadata group interface instead; the two modes are mutually exclusive.
#' @param b Value to set the target contrast to. The default is zero.
#' @param policy NULL uses primal_tol=1e-10, gap_abs=1e-9, gap_rel=1e-10, max_iter=20000L, check_every=25L, zero_delta_abs=1e-9 and roundoff_multiplier=64. Supply all settings to override the defaults.
#' @param max_dense_bytes Estimated memory budget in bytes for dense matrices, including residuals and work arrays for checking bounds. The function checks this estimate before converting to dense matrices. Actual memory use can differ.
#' @param boundary Callback invoked at solver checkpoints to check resources or cancel the fit.
#' @param metadata Group-mode metadata matching every original fitted sample ID exactly once, with no extra or missing IDs. Rows are reordered to the fitted sample axis. Mutually exclusive with explicit \code{contrast_weights}.
#' @param sample_col Optional character metadata column containing sample IDs; otherwise row names are used. IDs must preserve leading zeros.
#' @param group.by One metadata grouping column.
#' @param group.1,group.2 Explicit single comparison and reference levels. Generated weights are +1/n1 for group.1, -1/n2 for group.2 and zero for other or NA groups. Both groups must occur and be different. The constraint is group.1 minus group.2.
#' @param ... No additional arguments are used.
#' @return A \code{ps_condition_cost} list with D, X, both solutions, bounds on the full residual sum of squares, the condition-cost (kappa) estimate and interval, the status and reason, and input and fit details. Possible statuses are \code{ok}, \code{unresolved}, \code{infeasible}, and \code{failed}.
#' @details Both fits use the same expression matrix and dictionary with all fitted Known, Unknown and Background components. With b=0, the specified contrast is zero and the individual target coefficients can be positive. When a patient contributes multiple profiles, retain all original expression profiles and use explicit contrast weights to give each patient equal weight if the design calls for it.
#'
#' In group mode, b=0 requires equal target group means. The fitted coefficients determine the common level. Other and NA group labels have zero weights. The \code{provenance} element records the weights, group counts, excluded and missing counts, and weighting rule. Multiplying all weights by a nonzero constant leaves the b=0 feasible set unchanged. The function uses mean weights to account for unequal group sizes.
#'
#' The numerical check scales the equation and accounts for the change needed
#' to satisfy the non-negative coefficient constraint. Each solution records the
#' residual sum of squares for the supplied fit (\code{rss})
#' and the checked upper bound (\code{rss_upper}). A missing upper bound
#' means the check could not establish feasibility. The point estimate
#' (\code{delta_point}) and signed gene terms use the supplied coefficients. If
#' their residual sum of squares and the checked upper bound differ beyond the
#' numerical tolerance, the status is \code{unresolved}.
#'
#' The bounds describe the accuracy of the numerical optimization. Use
#' \code{ps_condition_gene} for signed contributions from the fit.
#' @seealso \code{\link{ps_condition_gene}}
#' @examples
#' dictionary <- diag(2)
#' dimnames(dictionary) <- list(c("g1", "g2"), c("A", "B"))
#' expression <- matrix(c(2, 3, 4, 5), 2,
#'   dimnames = list(rownames(dictionary), c("s1", "s2")))
#' fit <- list(complete_component_domain = TRUE, dictionary_matrix = dictionary,
#'   solver_expression = expression, input_scale = "example")
#' ps_condition_cost(fit, target = "A", contrast_weights = c(s1 = -1, s2 = 1))
#' @export
ps_condition_cost <- function(fit_or_projection, target, contrast_weights = NULL, b = 0,
                              policy = NULL,
                              max_dense_bytes = 512 * 1024^2,
                              boundary = function() invisible(NULL),
                              metadata = NULL, sample_col = NULL, ...,
                              group.by = NULL, group.1 = NULL, group.2 = NULL) {
  .ps_fap_check_extra_options(list(...), character(), "ps_condition_cost")
  input <- .ps_cc_cost_inputs(fit_or_projection, max_dense_bytes)
  D <- input$D
  X <- input$X
  group_mode <- any(!vapply(list(metadata, sample_col, group.by, group.1, group.2),
    is.null, logical(1)))
  group_provenance <- NULL
  if (!is.null(contrast_weights) && group_mode) {
    stop("Two contrast definitions were supplied. Use contrast_weights or the metadata and group arguments.", call. = FALSE)
  }
  if (is.null(contrast_weights)) {
    .ps_cg_validate_contrast(group.by, group.1, group.2)
    generated <- .ps_cg_contrast_weights(metadata, colnames(X),
      group.by, group.1, group.2, sample_col)
    contrast_weights <- generated$weights
    group_provenance <- generated$provenance
  }
  if (!is.numeric(contrast_weights) ||
    !is.null(dim(contrast_weights)) || is.null(names(contrast_weights)) ||
    anyNA(names(contrast_weights)) || anyDuplicated(names(contrast_weights)) ||
    !setequal(names(contrast_weights), colnames(X)))
    stop("The weights do not match the expression profiles. Supply one weight named for each profile.", call. = FALSE)
  a <- contrast_weights[colnames(X)]
  policy <- .ps_cc_cost_options(policy)
  k <- .ps_cc_check_inputs(D, X, target, a, b)
  if (!is.function(boundary)) stop("boundary must be a function.", call. = FALSE)
  provenance <- list(
    input_scale = input$input_scale, input_kind = input$input_kind,
    original_profile_ids = colnames(X), full_component_ids = colnames(D),
    component_roles = input$component_roles, unit_metadata = input$unit_metadata
  )
  if (!is.null(group_provenance)) provenance$group_contrast <- group_provenance
  infeasibility <- .ps_cc_check_feasibility(a, b)
  if (isTRUE(infeasibility$certified)) {
    result <- .ps_cc_result("infeasible", "", target, a, b, D, X, policy, provenance)
    result$infeasibility <- infeasibility
    return(result)
  }
  solved <- tryCatch(
    {
      rank <- qr(D)$rank
      baseline <- .ps_cc_solve_scaled(D, X, k, a, b, FALSE, policy, boundary, rank)
      constrained <- .ps_cc_solve_scaled(D, X, k, a, b, TRUE, policy, boundary, rank)
      list(baseline = baseline, constrained = constrained)
    },
    ps_condition_solver_error = identity)
  if (inherits(solved, "ps_condition_solver_error")) {
    return(.ps_cc_result("failed", conditionMessage(solved), target, a, b, D, X, policy, provenance))
  }
  baseline <- solved$baseline
  constrained <- solved$constrained
  status <- if (isTRUE(baseline$certified) && isTRUE(constrained$certified)) "ok" else "unresolved"
  reason <- if (status == "unresolved") paste(baseline$status, constrained$status, sep = "; ") else ""
  result <- .ps_cc_result(status, reason, target, a, b, D, X, policy, provenance)
  result$delta_point <- constrained$witness_full_rss - baseline$witness_full_rss
  result$delta_interval <- c(
    lower = constrained$full_rss_lower - baseline$full_rss_upper,
    upper = constrained$full_rss_upper - baseline$full_rss_lower
  )
  result$baseline <- .ps_cc_finish_solution(baseline)
  result$constrained <- .ps_cc_finish_solution(constrained)
  result
}

######################################################
############## Constrained optimization ##############
######################################################

.ps_cc_result <- function(status, reason, target, weights, b, D, X, policy, provenance) {
  structure(list(
    status = status, reason = reason, target = target, contrast_weights = weights, b = b,
    D = D, X = X, baseline = NULL, constrained = NULL, policy = policy, provenance = provenance,
    delta_point = NA_real_, delta_interval = c(lower = NA_real_, upper = NA_real_)
  ), class = c("ps_condition_cost", "list"))
}

.ps_cc_finish_solution <- function(solution) {
  diagnostics <- c("dual_feasible", "minimum_dual_slack", "dual_repair_shifts",
    "dual_margin", "gap", "gap_limit", "stationarity_to_primal_residual",
    "complementarity", "normalized_affine_error", "normalized_affine_scale", "minimum_h")
  retained <- c("status", "certified", "full_rss_lower", "full_rss_upper", "witness_full_rss",
    "primal_feasible", "H", "iterations", "D_rank", "coefficient_uniqueness")
  out <- solution[retained]
  names(out)[2:6] <- c("passed", "rss_lower", "rss_upper", "rss", "feasible")
  out$diagnostics <- solution[diagnostics]
  out
}

.ps_cc_solver_stop <- function(reason) {
  stop(errorCondition(reason, class = "ps_condition_solver_error", call = NULL))
}

# Farkas' lemma rules out c*h=b with h>=0 if nu*c>=0 and nu*b<0.
.ps_cc_check_feasibility <- function(a, b) {
  nu <- if (all(a >= 0) && b < 0) 1 else if (all(a <= 0) && b > 0) -1 else NA_real_
  list(certified = is.finite(nu), nu = nu,
    minimum_slack = if (is.finite(nu)) min(nu * a) else NA_real_,
    nu_b = if (is.finite(nu)) nu * b else NA_real_)
}

# Scale the dictionary columns before solving, then check the result in the original coordinates.
.ps_cc_solve_scaled <- function(D, X, k, a, b, constrained, policy, boundary, rank) {
  # Positive finite scales keep the diagonal scaling invertible.
  scales <- vapply(seq_len(ncol(D)), function(j) {
    m <- max(D[, j])
    m * sqrt(sum((D[, j] / m)^2))
  }, 0.0, USE.NAMES = FALSE)
  names(scales) <- colnames(D)
  if (any(!is.finite(scales)) || any(scales <= 0)) .ps_cc_solver_stop("column_scale_failed")
  A <- sweep(D, 2L, scales, "/")
  a_scaled <- a / scales[k]
  if (any(!is.finite(A)) || any(!is.finite(a_scaled)) ||
    any(a != 0 & a_scaled == 0)) .ps_cc_solver_stop("rescale_failed")
  G <- crossprod(A)
  B <- crossprod(A, X)
  L <- max(eigen(G, symmetric = TRUE, only.values = TRUE)$values)
  if (!is.finite(L) || L <= 0) .ps_cc_solver_stop("step_size_failed")
  L <- L * (1 + policy$roundoff_multiplier * .Machine$double.eps)
  Z <- matrix(0, ncol(D), ncol(X), dimnames = list(colnames(D), colnames(X)))
  if (constrained) Z[k, ] <- .ps_cc_project_row(Z[k, ], a_scaled, b, policy$primal_tol)$z
  cert <- NULL
  for (iter in seq_len(policy$max_iter)) {
    V <- Z - (G %*% Z - B) / L
    Z <- pmax(V, 0)
    projection_nu <- NULL
    if (constrained) {
      projection <- .ps_cc_project_row(V[k, ], a_scaled, b, policy$primal_tol)
      Z[k, ] <- projection$z
      # With constraint (a/s_k)'Z_k=b, nu is already in original constraint units.
      projection_nu <- L * projection$lambda
    }
    if (iter == 1L || iter %% policy$check_every == 0L || iter == policy$max_iter) {
      boundary()
      H <- sweep(Z, 1L, scales, "/")
      if (any(!is.finite(H))) .ps_cc_solver_stop("back_transform_failed")
      cert <- .ps_cc_initial_interval(D, X, H, k, a, b, constrained, policy, projection_nu)
      if (!isTRUE(cert$certified) && !isTRUE(cert$dual_feasible)) {
        cert <- .ps_cc_repair_dual(D, X, cert, k, a, b, constrained, policy)
      }
      if (cert$certified) break
    }
  }
  cert$iterations <- iter
  cert$D_rank <- rank
  cert$coefficient_uniqueness <- if (cert$D_rank == ncol(D))
    "unique" else "may_not_be_unique"
  cert
}


# The affine projection uses a scalar piecewise-linear root.
.ps_cc_project_row <- function(v, a, b, tol) {
  nz <- which(a != 0)
  cuts <- sort(unique(v[nz] / a[nz]))
  bounds <- c(-Inf, cuts, Inf)
  for (ii in seq_len(length(bounds) - 1L)) {
    lo <- bounds[ii]
    hi <- bounds[ii + 1L]
    mid <- if (!is.finite(lo)) hi - max(1, abs(hi)) else
      if (!is.finite(hi)) lo + max(1, abs(lo)) else lo + (hi - lo) / 2
    active <- nz[v[nz] - mid * a[nz] > 0]
    den <- sum(a[active]^2)
    if (!den) {
      if (b != 0) next
      lambda <- mid
    } else lambda <- (sum(a[active] * v[active]) - b) / den
    if (!is.finite(lambda) || lambda < lo || lambda > hi) next
    z <- pmax(v - lambda * a, 0)
    # Increase a coefficient of the required sign to preserve the target b.
    err <- b - sum(a * z)
    if (err != 0) {
      can <- which(sign(a) == sign(err))
      if (length(can)) {
        jj <- can[which.max(abs(a[can]))]
        z[jj] <- z[jj] + err / a[jj]
      }
    }
    if (min(z) >= 0 && abs(sum(a * z) - b) <= tol * max(1, abs(b), sum(abs(a * z))))
      return(list(z = z, lambda = lambda))
  }
  .ps_cc_solver_stop("constraint_failed")
}

.ps_cc_initial_interval <- function(D, X, H, k, a, b = 0, constrained = TRUE,
                                    policy = .ps_cc_defaults(), nu_supplied = NULL) {
  pr <- .ps_cc_primal_bound(D, X, H, k, a, b, constrained, policy)
  u <- pr$residual
  grad <- crossprod(D, u)
  active <- which(H[k, ] > 0 & a != 0)
  nu <- if (!constrained) 0 else
    if (!is.null(nu_supplied)) nu_supplied else
    if (length(active)) -sum(a[active] * grad[k, active]) / sum(a[active]^2) else 0
  if (length(nu) != 1L || !is.finite(nu)) .ps_cc_solver_stop("lower_bound_failed")
  C <- matrix(0, ncol(D), ncol(X), dimnames = dimnames(H))
  if (constrained) C[k, ] <- a
  slack <- grad + nu * C
  dsum <- colSums(D)
  scale <- max(1, abs(grad), abs(nu * C))
  margin <- policy$roundoff_multiplier * .Machine$double.eps * scale
  shifts <- apply(sweep(-slack + margin, 1L, dsum, "/"), 2L, max)
  shifts <- pmax(shifts, 0)
  u <- sweep(u, 2L, shifts, "+")
  slack <- crossprod(D, u) + nu * C
  dual_feasible <- all(is.finite(slack)) && min(slack) >= 0
  lower <- 2 * (-sum(u^2) / 2 - sum(X * u) - if (constrained) nu * b else 0)
  upper <- pr$full_rss_upper
  gap <- upper - lower
  gap_limit <- policy$gap_abs + policy$gap_rel * max(1, abs(upper), abs(lower))
  certified <- pr$feasible && dual_feasible && is.finite(gap) && gap >= 0 &&
    gap <= gap_limit && abs(upper - pr$full_rss) <= gap_limit
  list(status = if (certified) "ok" else "unresolved",
    certified = certified, full_rss_lower = lower, full_rss_upper = upper,
    witness_full_rss = pr$full_rss, normalized_affine_error = pr$normalized_affine_error,
    normalized_affine_scale = pr$normalized_affine_scale,
    gap = gap, gap_limit = gap_limit, primal_feasible = pr$feasible,
    minimum_h = pr$minimum_h, dual_feasible = dual_feasible,
    minimum_dual_slack = min(slack), nu = nu, u = u,
    dual_repair_shifts = shifts, dual_margin = margin,
    stationarity_to_primal_residual = max(abs(u - pr$residual)),
    complementarity = sum(H * slack), H = H)
}

############################################################
############## Condition results and rankings ##############
############################################################

#' Print a condition-cost result
#'
#' Prints the saved fields followed by plain-language explanations of their
#' condition-cost codes.
#'
#' @param x A result from [ps_condition_cost()].
#' @param ... Arguments passed to the default print method.
#' @return `x`, invisibly.
#' @keywords internal
#' @export
print.ps_condition_cost <- function(x, ...) {
  cat("Condition cost for ", x$target, "\n", sep = "")
  cat("Status: ", x$status, "\n", sep = "")
  if (nzchar(x$reason)) cat("Reason: ", x$reason, "\n", sep = "")
  if (is.finite(x$delta_point)) cat("Cost: ", format(x$delta_point), "\n", sep = "")
  if (all(is.finite(x$delta_interval))) {
    cat("Interval: ", paste(format(x$delta_interval), collapse = " to "), "\n", sep = "")
  }
  invisible(x)
}


#' @title Signed gene and profile contributions to condition cost
#' @noMd
#' @description Compute signed gene-by-profile terms \eqn{(X-DH_b)^2-(X-DH_0)^2} using the same expression and dictionary matrices for both solutions. Row, column and total sums describe the condition cost (kappa) evaluated at the supplied coefficients.
#' @param result A result returned by \code{ps_condition_cost}.
#' @param detail Return all results or contributions by gene, by sample, or by
#'   each gene and sample together.
#' @return Signed contributions, a check that they sum to the condition cost,
#'   and the status of the calculation. With \code{detail = "all"} or
#'   \code{"gene"}, \code{signed_rank} gives \code{kappa_g} and
#'   \code{kappa_ratio}, the contribution divided by the total condition cost.
#' @details Each contribution is the change in squared fit error. Negative
#' contributions are retained. The ratio is undefined when the cost is near
#' zero, its interval includes zero, or the numerical checks fail.
#' @seealso \code{\link{ps_condition_cost}}
#' @export
#' @examples
#' if (interactive() && requireNamespace("edgeR", quietly = TRUE)) {
#'   archive <- tempfile(fileext = ".zip")
#'   inputs <- tempfile("pathwayspectra-lps-")
#'   utils::download.file(
#'     "https://jh-42.github.io/PathwaySpectra/data/lps-help.zip",
#'     archive, mode = "wb"
#'   )
#'   utils::unzip(archive, exdir = inputs)
#'   counts <- as.matrix(read.csv(file.path(inputs, "expression.csv"),
#'     row.names = 1, check.names = FALSE))
#'   sets <- readRDS(file.path(inputs, "gene_sets.rds"))
#'   metadata <- read.csv(file.path(inputs, "metadata.csv"),
#'     row.names = 1, check.names = FALSE)
#'   dge <- edgeR::calcNormFactors(edgeR::DGEList(counts))
#'   fit <- ps_fit_bulk(edgeR::cpm(dge), gene_sets = sets,
#'     species = "mouse", k = 2L)
#'   target <- ps_pathways(fit, "known")[[1L]]
#'   cost <- ps_condition_cost(fit, target = target, metadata = metadata,
#'     group.by = "group", group.1 = "d0.5", group.2 = "d0")
#'   genes <- ps_condition_gene(cost, detail = "gene")
#'   head(genes$signed_rank)
#' }
ps_condition_gene <- function(result, detail = c("all", "gene", "sample", "gene_sample")) {
  detail <- match.arg(detail)
  if (!.ps_cc_has_cost_coefficients(result)) {
    return(list(status = "no_coefficients", condition_status = result$status, reason = result$reason))
  }
  baseline <- result$baseline
  constrained <- result$constrained
  point <- result$delta_point
  policy <- result$policy
  D <- result$D
  X <- result$X
  r0 <- X - D %*% baseline$H
  rb <- X - D %*% constrained$H
  delta <- rb^2 - r0^2
  dg <- rowSums(delta)
  ds <- colSums(delta)
  guard <- policy$roundoff_multiplier * .Machine$double.eps *
    max(1, baseline$rss, constrained$rss, sum(abs(delta)))
  errors <- c(gene_sum_error = sum(dg) - point, sample_sum_error = sum(ds) - point,
    cell_sum_error = sum(delta) - point)
  sums_match <- all(abs(errors) <= guard)
  ok <- identical(result$status, "ok") && isTRUE(baseline$passed) && isTRUE(constrained$passed)
  ratio_ok <- ok && result$delta_interval[[1L]] > policy$zero_delta_abs && point > policy$zero_delta_abs
  status <- if (!sums_match) "sum_mismatch" else if (ok) "ok" else "unresolved"
  ratio_status <- if (!sums_match) "sum_mismatch" else if (ratio_ok) "ok" else "undefined"
  out <- c(list(
    status = status, ratio_status = ratio_status, condition_status = result$status,
    sums_match = sums_match, sum_tolerance = guard
  ), as.list(errors))
  if (detail %in% c("all", "gene")) {
    ord <- order(-dg, names(dg), method = "radix")
    out$delta_gene <- dg
    out$signed_rank <- data.frame(
      gene = names(dg)[ord], kappa_g = unname(dg[ord]), rank = seq_along(ord),
      kappa_ratio = if (ratio_status == "ok") unname(dg[ord]) / point else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  if (detail %in% c("all", "sample")) out$delta_sample <- ds
  if (detail %in% c("all", "gene_sample")) out$delta_gene_sample <- delta
  out
}

#' Rank component contrast changes from a condition cost result
#'
#' Read each component's coefficient contrast before and after the constraint.
#' Components other than the target whose contrasts change are candidate
#' backup programs within the fitted model.
#' The effect is the saved contrast applied to constrained minus baseline
#' coefficients. In group mode the contrast is the mean in `group.1` minus
#' the mean in `group.2`. Known, Unknown and Background retain their roles.
#' Values describe the supplied coefficients without establishing a unique
#' solution or biological compensation.
#'
#' @param result A result from [ps_condition_cost()].
#' @param view `"positive"` (default) ranks increases in the contrast,
#'   largest first. `"negative"` ranks decreases, most negative first.
#'   `"absolute"` ranks all effects by magnitude and retains their signs.
#'   When constraining the target contrast to zero, look for effects with
#'   the same sign as the target's baseline contrast. For a target lower
#'   in `group.1`, use `"negative"` or check for negative effects in
#'   `"absolute"`. Magnitude alone cannot establish the direction.
#'   Ties are ordered by component ID.
#' @param exclude_target Remove the constrained target from the table.
#' @param roles Optional fitted roles to retain, one or more of `"known"`,
#'   `"unknown"` and `"background"`. The default retains every role.
#' @param n_top Optional non-negative integer limit applied after filtering.
#' @return A ranked data frame with component, role, baseline and constrained
#'   contrasts, signed effect, target flag and rank. The `condition_status` and
#'   `condition_reason` attributes report the condition-cost result and are
#'   included even when the table is empty.
#' @export
#' @examples
#' if (interactive() && requireNamespace("edgeR", quietly = TRUE)) {
#'   archive <- tempfile(fileext = ".zip")
#'   inputs <- tempfile("pathwayspectra-lps-")
#'   utils::download.file(
#'     "https://jh-42.github.io/PathwaySpectra/data/lps-help.zip",
#'     archive, mode = "wb"
#'   )
#'   utils::unzip(archive, exdir = inputs)
#'   counts <- as.matrix(read.csv(file.path(inputs, "expression.csv"),
#'     row.names = 1, check.names = FALSE))
#'   sets <- readRDS(file.path(inputs, "gene_sets.rds"))
#'   metadata <- read.csv(file.path(inputs, "metadata.csv"),
#'     row.names = 1, check.names = FALSE)
#'   dge <- edgeR::calcNormFactors(edgeR::DGEList(counts))
#'   fit <- ps_fit_bulk(edgeR::cpm(dge), gene_sets = sets,
#'     species = "mouse", k = 2L)
#'   target <- ps_pathways(fit, "known")[[1L]]
#'   cost <- ps_condition_cost(fit, target = target, metadata = metadata,
#'     group.by = "group", group.1 = "d0.5", group.2 = "d0")
#'   ps_condition_pathway(cost, view = "absolute", n_top = 3)
#' }
ps_condition_pathway <- function(result, view = c("positive", "negative", "absolute"),
                                 exclude_target = TRUE, roles = NULL, n_top = NULL) {
  has_coefficients <- .ps_cc_has_cost_coefficients(result)
  view <- match.arg(view)
  if (!is.logical(exclude_target) || length(exclude_target) != 1L || is.na(exclude_target))
    stop("exclude_target must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(roles) && (!is.character(roles) ||
    !all(roles %in% c("known", "unknown", "background"))))
    stop("roles must specify known, unknown or background.", call. = FALSE)
  .ps_pbar_check_n_top(n_top)
  components <- colnames(result$D)
  h0 <- result$baseline$H
  hc <- result$constrained$H
  weights <- result$contrast_weights
  role_table <- .ps_cc_component_roles(result$provenance$component_roles, components)
  component_roles <- if (is.null(role_table)) {
    rep(NA_character_, length(components))
  } else as.vector(role_table$role)
  tab <- data.frame(
    component = components, role = component_roles,
    baseline_contrast = rep(NA_real_, length(components)),
    constrained_contrast = rep(NA_real_, length(components)),
    effect = rep(NA_real_, length(components)),
    is_target = components == result$target, stringsAsFactors = FALSE
  )
  if (!has_coefficients) {
    tab <- tab[FALSE, , drop = FALSE]
  } else {
    profiles <- colnames(result$X)
    if (!identical(names(weights), profiles))
      stop("Contrast weights must follow the coefficient profile axis.", call. = FALSE)
    tab$baseline_contrast <- drop(h0 %*% weights)
    tab$constrained_contrast <- drop(hc %*% weights)
    tab$effect <- drop((hc - h0) %*% weights)
    keep <- is.finite(tab$effect)
    if (exclude_target) keep <- keep & !tab$is_target
    if (!is.null(roles)) keep <- keep & tab$role %in% roles
    if (view == "positive") keep <- keep & tab$effect > 0
    if (view == "negative") keep <- keep & tab$effect < 0
    tab <- tab[keep, , drop = FALSE]
    score <- switch(view, positive = tab$effect, negative = -tab$effect,
      absolute = abs(tab$effect))
    tab <- tab[order(-score, tab$component, method = "radix"), , drop = FALSE]
    if (!is.null(n_top)) tab <- utils::head(tab, n_top)
  }
  rownames(tab) <- NULL
  tab$rank <- seq_len(nrow(tab))
  attr(tab, "condition_status") <- result$status
  attr(tab, "condition_reason") <- result$reason
  tab
}

#########################################################
############## Feasibility and cost bounds ##############
#########################################################

.ps_cc_defaults <- function() list(primal_tol = 1e-10, gap_abs = 1e-9,
  gap_rel = 1e-10, max_iter = 20000L, check_every = 25L,
  zero_delta_abs = 1e-9, roundoff_multiplier = 64)

.ps_cc_check_axis <- function(z, label) {
  if (is.null(z) || !is.character(z) || !length(z) || anyNA(z) ||
    any(!nzchar(z)) || anyDuplicated(z)) {
    stop(label, " must be unique and non-empty.", call. = FALSE)
  }
  invisible(TRUE)
}

.ps_cc_check_inputs <- function(D, X, target, a, b = 0) {
  check_matrix <- function(v, name) {
    if (!is.matrix(v) || !is.numeric(v) ||
      any(dim(v) < 1L) || any(!is.finite(v)) || any(v < 0))
      stop("The ", name, " must be a non-empty numeric matrix with finite, non-negative entries.",
        call. = FALSE)
    .ps_cc_check_axis(rownames(v), paste0("Row names in the ", name))
    .ps_cc_check_axis(colnames(v), paste0("Column names in the ", name))
  }
  check_matrix(D, "dictionary (D)")
  check_matrix(X, "solver expression (X)")
  if (any(colSums(D) <= 0))
    stop("Every dictionary column needs at least one positive entry.", call. = FALSE)
  if (length(target) != 1L || !is.character(target) || is.na(target) ||
    !target %in% colnames(D)) stop("target must name one fitted component.", call. = FALSE)
  if (!is.numeric(a) || !is.null(dim(a)) ||
    !identical(names(a), colnames(X)) || any(!is.finite(a)) || !any(a != 0))
    stop("Give each expression profile its own contrast weight.", call. = FALSE)
  if (!is.numeric(b) || length(b) != 1L || !is.finite(b))
    stop("b must be one finite number.", call. = FALSE)
  match(target, colnames(D))
}

# Allow for roundoff in products, summation, and subtraction of the RHS.
# One pivot must absorb the worst correction for each sign.
.ps_cc_bound_displacement <- function(weights, row, rhs, products, error) {
  nonzero <- weights != 0 & row != 0
  magnitude <- sum(abs(products)) + abs(rhs)
  if (!is.finite(magnitude)) return(Inf)
  # On an exact dyadic grid, bounded integer sums and power-of-two products
  # are exact for the cases below.
  power_two <- function(x) x == 2^floor(log2(x))
  exact_products <- all(power_two(abs(weights[nonzero])) | power_two(row[nonzero]))
  terms <- abs(c(products[nonzero], rhs))
  terms <- terms[terms > 0]
  if (!length(terms)) return(0)
  grid <- 2^min(1023, floor(log2(min(terms))))
  units <- terms / grid
  exact_sum <- all(is.finite(units)) && all(units == floor(units)) &&
    sum(units) < 2^53
  if (exact_products && exact_sum) {
    uncertainty <- 0
  } else {
    operations <- length(products) + 4
    roundoff <- operations * .Machine$double.eps
    uncertainty <- roundoff / (1 - roundoff) * magnitude + operations * .Machine$double.xmin
  }
  if (!is.finite(uncertainty)) return(Inf)
  # sign=+1 increases the affine sum, sign=-1 decreases it. A pivot
  # decreasing its coefficient must retain enough non-negative capacity.
  distance <- function(amount, direction) {
    if (amount <= 0) return(0)
    active <- which(weights != 0)
    delta <- amount / abs(weights[active])
    can <- is.finite(delta) & (direction * weights[active] > 0 | row[active] >= delta)
    if (!any(can)) return(Inf)
    min(delta[can])
  }
  max(distance(uncertainty - error, 1), distance(uncertainty + error, -1))
}

.ps_cc_primal_bound <- function(D, X, H, k, a, b, constrained, policy) {
  if (!is.matrix(H) || !is.numeric(H) ||
    !identical(dim(H), c(ncol(D), ncol(X))) ||
    !identical(rownames(H), colnames(D)) ||
    !identical(colnames(H), colnames(X)) || any(!is.finite(H)))
    stop("The coefficients must match the dictionary and profile names.", call. = FALSE)
  residual <- D %*% H - X
  rss <- sum(residual^2)
  feasible <- min(H) >= 0 && is.finite(rss)
  upper <- rss
  constraint_error <- 0
  constraint_scale <- 1
  if (constrained) {
    # Keep the optimizer and dual in the original affine units.
    # Check that power-of-two rescaling is reversible even for subnormals.
    magnitude <- 2^min(1023, floor(log2(max(abs(a)))))
    weights <- a / magnitude
    rhs <- b / magnitude
    row <- H[k, ]
    products <- weights * row
    constraint_error <- sum(products) - rhs
    constraint_scale <- max(1, abs(rhs), sum(abs(products)))
    feasible <- feasible && is.finite(constraint_error) && is.finite(constraint_scale) &&
      all(weights * magnitude == a) && rhs * magnitude == b &&
      !any(weights != 0 & row != 0 & abs(products) < .Machine$double.xmin) &&
      abs(constraint_error) <= policy$primal_tol * constraint_scale
    if (feasible) {
      # Use a feasible point for the upper bound and retain H for the signed terms.
      if (rhs == 0 && (all(weights >= 0) || all(weights <= 0))) {
        # Set entries with nonzero weights to zero to satisfy this equality exactly.
        changed <- which(weights != 0 & row != 0)
        if (length(changed)) {
          corrected <- H[, changed, drop = FALSE]
          corrected[k, ] <- 0
          upper_residual <- residual
          upper_residual[, changed] <- D %*% corrected - X[, changed, drop = FALSE]
          upper <- sum(upper_residual^2)
        }
      } else {
        displacement <- .ps_cc_bound_displacement(weights, row, rhs, products, constraint_error)
        if (displacement > 0) {
          max_entry <- max(D[, k])
          reconstruction_distance <- displacement * max_entry * sqrt(sum((D[, k] / max_entry)^2))
          upper <- (sqrt(rss) + reconstruction_distance)^2
        }
      }
      feasible <- is.finite(upper)
    }
    if (!feasible) upper <- NA_real_
  }
  list(H = H, residual = residual, full_rss = rss, full_rss_upper = upper,
    feasible = feasible, minimum_h = min(H),
    normalized_affine_error = constraint_error, normalized_affine_scale = constraint_scale)
}

# Repair float64 dual slack by sample-wise shifts with H and nu fixed.
# Positive dictionary column sums make those shifts feasible in real arithmetic.
# The resulting check is numerical and does not establish an interval proof.
.ps_cc_repair_dual <- function(D, X, saved, k, a, b = 0,
    constrained = TRUE, policy = .ps_cc_defaults(), max_repair_passes = 8L) {
  valid_dual <- is.matrix(saved$u) && identical(dim(saved$u), dim(X)) &&
    identical(dimnames(saved$u), dimnames(X)) && all(is.finite(saved$u)) &&
    length(saved$nu) == 1L && is.finite(saved$nu) &&
    (constrained || saved$nu == 0) && max_repair_passes >= 1L
  if (!isTRUE(valid_dual)) {
    .ps_cc_solver_stop("The condition-cost solver could not start the numerical bound check.")
  }
  pr <- .ps_cc_primal_bound(D, X, saved$H, k, a, b, constrained, policy)
  C <- matrix(0, ncol(D), ncol(X), dimnames = dimnames(saved$H))
  if (constrained) C[k, ] <- a
  u <- saved$u
  dsum <- colSums(D)
  extra_shifts <- setNames(numeric(ncol(X)), colnames(X))
  magnitude_margin <- NULL
  for (pass in 0:max_repair_passes) {
    slack <- crossprod(D, u) + saved$nu * C
    lower <- -sum(u^2) - 2 * sum(X * u) - if (constrained) 2 * (saved$nu * b) else 0
    gap <- pr$full_rss_upper - lower
    limit <- policy$gap_abs + policy$gap_rel * max(1, abs(pr$full_rss_upper), abs(lower))
    dual_ok <- all(is.finite(slack)) && min(slack) >= 0
    certified <- pr$feasible && dual_ok && is.finite(gap) && gap >= 0 &&
      gap <= limit && abs(pr$full_rss_upper - pr$full_rss) <= limit
    if (dual_ok || pass == max_repair_passes) break
    # Bound cancellation scale before the signed dot-product reduction.
    # Use the same roundoff allowance for the adjusted coefficients.
    magnitude_margin <- policy$roundoff_multiplier * .Machine$double.eps *
      pmax(1, crossprod(D, abs(u)) + abs(saved$nu * C))
    shift <- pmax(0, apply(sweep(-slack + (2^pass) * magnitude_margin,
      1L, dsum, "/"), 2L, max))
    if (any(!is.finite(shift)) || any(shift < 0)) {
      .ps_cc_solver_stop("The condition-cost solver could not compute a finite adjustment for the numerical bound.")
    }
    u <- sweep(u, 2L, shift, "+")
    extra_shifts <- extra_shifts + shift
  }
  result <- saved
  result$status <- if (certified) "ok" else "unresolved"
  result$certified <- certified
  result$full_rss_lower <- lower
  result$full_rss_upper <- pr$full_rss_upper
  result$witness_full_rss <- pr$full_rss
  result$normalized_affine_error <- pr$normalized_affine_error
  result$normalized_affine_scale <- pr$normalized_affine_scale
  result$gap <- gap
  result$gap_limit <- limit
  result$primal_feasible <- pr$feasible
  result$minimum_h <- pr$minimum_h
  result$dual_feasible <- dual_ok
  result$minimum_dual_slack <- min(slack)
  result$u <- u
  result$complementarity <- sum(saved$H * slack)
  result$stationarity_to_primal_residual <- max(abs(u - pr$residual))
  result$dual_repair_shifts <- (saved$dual_repair_shifts %||% 0) + extra_shifts
  result$dual_margin <- if (is.null(magnitude_margin)) saved$dual_margin else max(magnitude_margin)
  result
}


##########################################################
############## Condition options and inputs ##############
##########################################################

.ps_cc_cost_options <- function(policy) {
  defaults <- .ps_cc_defaults()
  if (is.null(policy)) return(defaults)
  if (!is.list(policy) || !identical(sort(names(policy)), sort(names(defaults)))) {
    stop("Use policy = NULL for the defaults, or supply a list with these named settings: ",
         paste(names(defaults), collapse = ", "), ".", call. = FALSE)
  }
  for (n in names(defaults)) {
    v <- policy[[n]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0)
      stop("policy field must be one positive finite number: ", n, call. = FALSE)
  }
  for (n in c("max_iter", "check_every")) {
    if (policy[[n]] != floor(policy[[n]]) || policy[[n]] > .Machine$integer.max)
      stop("policy iteration fields must be positive integers.", call. = FALSE)
    policy[[n]] <- as.integer(policy[[n]])
  }
  policy[names(defaults)]
}

.ps_cc_cost_inputs <- function(x, max_dense_bytes) {
  if (inherits(x, "ps_analysis_view"))
    stop("Supply the original psobj you passed to ps_aggregate_units().",
         call. = FALSE)
  if (!is.numeric(max_dense_bytes) || length(max_dense_bytes) != 1L ||
    !is.finite(max_dense_bytes) || max_dense_bytes <= 0)
    stop("max_dense_bytes must be one positive finite byte budget.", call. = FALSE)
  if (inherits(x, "ps_bulk_projection")) {
    .ps_pbul_check_bulk_projection(x)
    D <- x$dictionary_matrix
    X <- x$solver_expression
    roles <- x$component_roles
    units <- x$unit_metadata
    scale <- x$input_scale
    if (is.null(scale)) scale <- x$provenance$input_scale
    kind <- "bulk_projection"
    parent <- x$parent
  } else if (inherits(x, "psobj")) {
    if (is.null(x$fit$dictionary_matrix))
      stop("psobj has no complete fitted dictionary.", call. = FALSE)
    D <- x$fit$dictionary_matrix
    X <- x$analysis_expression
    if (is.null(X)) X <- x$fit$training_expression
    roles <- x$fit$component_roles
    units <- x$unit_metadata
    scale <- x$training_scale
    kind <- "fit"
    parent <- x$provenance
  } else if (is.list(x) && isTRUE(x$complete_component_domain)) {
    D <- x$dictionary_matrix
    X <- x$solver_expression
    roles <- x$component_roles
    units <- x$unit_metadata
    scale <- x$input_scale
    kind <- "matrices"
    parent <- x$provenance
  } else {
    stop("Supply a psobj, a ps_bulk_projection, or a list with complete_component_domain=TRUE, dictionary_matrix and solver_expression.", call. = FALSE)
  }
  if (is.null(D) || is.null(X) || length(dim(D)) != 2L || length(dim(X)) != 2L)
    stop("Complete dictionary_matrix and original-profile solver expression are required.", call. = FALSE)
  if (!is.character(scale) || length(scale) != 1L || is.na(scale) || !nzchar(scale))
    stop("An explicit input-scale label is required; no normalization is performed.", call. = FALSE)
  g <- as.double(nrow(D))
  c <- as.double(ncol(D))
  n <- as.double(ncol(X))
  # Include storage for D, X, the residuals and the bound calculations.
  estimate <- 8 * (10 * g * n + 5 * g * c + 10 * c * n + 3 * c * c)
  if (!is.finite(estimate) || estimate > max_dense_bytes)
    stop("Condition-cost dense working-set estimate exceeds max_dense_bytes (", format(estimate),
      " bytes). Raise the explicit budget only after checking resources.", call. = FALSE)
  D <- as.matrix(D)
  X <- as.matrix(X)
  if (!is.numeric(D) || !is.numeric(X)) stop("D and X must be numeric.", call. = FALSE)
  if (!identical(rownames(D), rownames(X)))
    stop("D and X must have identical ordered solver genes; no cropping/padding is performed here.", call. = FALSE)
  roles <- .ps_cc_component_roles(roles, colnames(D))
  list(D = D, X = X, component_roles = roles, unit_metadata = units, input_scale = scale,
    input_kind = kind, parent_provenance = parent, estimated_dense_working_bytes = estimate,
    max_dense_bytes = max_dense_bytes)
}

.ps_cc_component_roles <- function(roles, components) {
  if (is.null(roles)) return(NULL)
  # Keep duplicate headers visible even when users supply a list of columns.
  roles <- as.data.frame(roles, optional = TRUE)
  .ps_cg_check_columns(roles, "component_roles")
  .ps_iu_check_spelling(names(roles), "component_roles column")
  if (!all(c("component", "role") %in% names(roles)))
    stop("component_roles must contain component and role.", call. = FALSE)
  fields <- intersect(c("component", "role", "fitted"), names(roles))
  if (any(lengths(roles[fields]) != nrow(roles)))
    stop("Each component_roles field must have one value per row.", call. = FALSE)
  if (!is.character(roles$component) || anyNA(roles$component) ||
      !is.character(roles$role) || anyNA(roles$role) ||
      ("fitted" %in% names(roles) && !is.logical(roles$fitted)))
    stop("component_roles require character IDs/roles and logical fitted flags.", call. = FALSE)
  if (anyDuplicated(roles$component)) stop("Duplicated component role IDs.", call. = FALSE)
  fitted <- if ("fitted" %in% names(roles)) !is.na(roles$fitted) & roles$fitted else rep(TRUE, nrow(roles))
  if (!setequal(roles$component[fitted], components))
    stop("D must preserve the complete fitted component domain.", call. = FALSE)
  roles <- roles[match(components, roles$component), , drop = FALSE]
  if (any(!roles$role %in% c("known", "unknown", "background")))
    stop("The fitted domain may contain Known, Unknown and Background only.", call. = FALSE)
  roles
}

.ps_cc_has_cost_coefficients <- function(result) {
  if (!inherits(result, "ps_condition_cost") || is.null(result$D) || is.null(result$X))
    stop("Supply a condition-cost result with its dictionary and expression.", call. = FALSE)
  h0 <- result$baseline$H
  hc <- result$constrained$H
  has_coefficients <- !is.null(h0) && !is.null(hc)
  if (!has_coefficients && identical(result$status, "ok"))
    stop("An ok result must include both coefficient matrices.", call. = FALSE)
  if (has_coefficients &&
    (!identical(rownames(result$D), rownames(result$X)) ||
      !identical(rownames(h0), colnames(result$D)) ||
      !identical(colnames(h0), colnames(result$X)) ||
      !identical(rownames(hc), rownames(h0)) || !identical(colnames(hc), colnames(h0))))
    stop("The coefficient matrices must match the dictionary and profile axes.", call. = FALSE)
  has_coefficients
}
