###############################################################
############## Shared checks and group contrasts ##############
###############################################################

# Keep Unknown and noise module naming consistent across fitting and plotting.

#' @noRd
.UNKNOWN_RE <- "^Unknown[_-]Module([_-]|$)"

#' @noRd
.NOISE_RE <- "^Noise([_-]|$)"

`%||%` <- function(a, b) if (is.null(a)) b else a

# write.csv() uses the literal string "NA" for a missing pair ID.
.ps_u_has_pair_id <- function(x) {
  .ps_iu_has_id(.ps_iu_trim_id(x))
}

.ps_u_is_positive_integer <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= 1 && x <= .Machine$integer.max && x == floor(x)
}

.ps_u_stop_error <- function(message, class, ...) {
  stop(errorCondition(message, ..., class = class, call = NULL))
}

.ps_cg_is_label <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
}

.ps_cg_validate_contrast <- function(group.by, group.1, group.2,
                                  labels = NULL, multiple = FALSE) {
  if (!.ps_cg_is_label(group.by) || !.ps_cg_is_label(group.2) || !is.character(group.1) ||
      !length(group.1) || anyNA(group.1) || any(!nzchar(group.1)) ||
      (!multiple && length(group.1) != 1L)) {
    stop("Specify group.by and both group.1 and group.2 explicitly (difference = group.1 - group.2).",
         call. = FALSE)
  }
  if (anyDuplicated(group.1) || group.2 %in% group.1) {
    stop("group.1 and group.2 must differ; group.1 levels must be unique.", call. = FALSE)
  }
  if (!multiple && identical(group.1, "all_others")) {
    stop("group.1 must be one explicit level for a two-group contrast.", call. = FALSE)
  }
  if ("all_others" %in% group.1 && !identical(group.1, "all_others")) {
    stop("Use group.1 = 'all_others' alone, or explicit group levels.", call. = FALSE)
  }
  if (!is.null(labels)) {
    available <- unique(as.character(labels[!is.na(labels)]))
    requested <- c(if (!identical(group.1, "all_others")) group.1, group.2)
    absent <- setdiff(requested, available)
    if (length(absent)) stop("Requested contrast group level(s) absent: ",
                            paste(absent, collapse = ", "), ".", call. = FALSE)
    if (identical(group.1, "all_others")) {
      group.1 <- sort(setdiff(available, group.2))
      if (!length(group.1)) stop("group.1 = 'all_others' selects no groups.", call. = FALSE)
    }
  }
  invisible(list(group.by = group.by, group.1 = group.1, group.2 = group.2))
}

.ps_cg_align_contrast_data <- function(metadata, sample_ids, sample_col = NULL) {
  if (!is.data.frame(metadata)) stop("metadata must be a data frame.", call. = FALSE)
  if (is.null(sample_col)) ids <- rownames(metadata) else {
    if (!is.character(sample_col) || length(sample_col) != 1L ||
        is.na(sample_col) || !sample_col %in% names(metadata)) {
      stop("sample_col must name one metadata column.", call. = FALSE)
    }
    ids <- metadata[[sample_col]]
    if (!is.character(ids))
      stop("sample_col IDs must be character; preserve leading zeros.", call. = FALSE)
  }
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      length(ids) != length(sample_ids) || !setequal(ids, sample_ids)) {
    stop("metadata must match every fitted sample ID exactly once, with no missing or extra IDs.",
         call. = FALSE)
  }
  out <- metadata[match(sample_ids, ids), , drop = FALSE]
  rownames(out) <- sample_ids
  out
}

.ps_cg_contrast_weights <- function(metadata, sample_ids, group.by,
                                       group.1, group.2, sample_col = NULL) {
  meta <- .ps_cg_align_contrast_data(metadata, sample_ids, sample_col)
  if (!group.by %in% names(meta))
    stop("group.by column not found in metadata: ", group.by, call. = FALSE)
  labels <- as.character(meta[[group.by]])
  .ps_cg_validate_contrast(group.by, group.1, group.2, labels)
  one <- !is.na(labels) & labels == group.1
  two <- !is.na(labels) & labels == group.2
  a <- stats::setNames(numeric(length(sample_ids)), sample_ids)
  a[one] <- 1 / sum(one)
  a[two] <- -1 / sum(two)
  list(weights = a, provenance = list(
    contrast_rule = "group.1_mean_minus_group.2_mean",
    group.by = group.by, group.1 = group.1, group.2 = group.2,
    n_group.1 = sum(one), n_group.2 = sum(two),
    n_other = sum(!is.na(labels) & !one & !two), n_na = sum(is.na(labels)),
    sample_col = sample_col, original_profile_ids = sample_ids,
    contrast_weights = a, excluded_rule = "other_and_NA_groups_have_zero_weight"))
}

########################################################
############## Independent analysis units ##############
########################################################

# Compare IDs without surrounding Unicode whitespace, keeping the original labels.
.ps_iu_trim_id <- function(x) {
  trimws(as.character(x), whitespace = "[\\h\\v]")
}

.ps_iu_identity_columns <- function(metadata) {
  columns <- names(metadata)
  keys <- gsub("[._ -]", "", chartr("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz", columns))
  units <- c("animal", "biologicalunit", "donor", "individual", "mouse",
             "participant", "patient", "subject")
  matches <- columns[keys %in% c(units, paste0(c("sample", units), "id"))]
  union(intersect(c("sample_id", "patient_id"), columns), matches)
}

# IDs are already trimmed. Only sample IDs can use "NA" or "NaN" as labels.
.ps_iu_has_id <- function(x, name = NULL) {
  if (!is.null(name) && grepl("^sample[._ -]?id$", name, ignore.case = TRUE)) {
    return(!is.na(x) & nzchar(x))
  }
  !x %in% c(NA_character_, "", "NA", "NaN")
}

.ps_iu_check_pair_ids <- function(x, tr = .ps_qb_text("en")) {
  valid <- .ps_u_has_pair_id(x)
  ids <- unique(as.character(x[valid]))
  if (anyDuplicated(.ps_iu_trim_id(ids))) stop(tr("pair_whitespace"), call. = FALSE)
  valid
}

# Check independent-unit identifiers for pathway and phenotype displays.
.ps_iu_check_inference_units <- function(psobj, meta, group = NULL,
                                       reference = NULL, comparison = NULL,
                                       paired_by = NULL) {
  no <- function(reason) list(eligible = FALSE, reason = reason)
  if (!identical(psobj$fit_type, "bulk") &&
      !identical(psobj$fit_type, "pseudobulk")) {
    return(no("non_independent_fit_type"))
  }
  if (!is.data.frame(meta) || is.null(rownames(meta)) ||
      anyNA(rownames(meta)) || any(!nzchar(rownames(meta))) ||
      anyDuplicated(rownames(meta))) return(no("invalid_analysis_metadata"))
  recorded <- psobj$analysis_metadata
  if (!is.data.frame(recorded) || is.null(rownames(recorded)) ||
      anyNA(rownames(recorded)) || any(!nzchar(rownames(recorded))) ||
      anyDuplicated(rownames(recorded)) ||
      !all(rownames(meta) %in% rownames(recorded))) {
    return(no("unverified_analysis_identity"))
  }
  selected <- rep(TRUE, nrow(meta))
  if (!is.null(reference) || !is.null(comparison)) {
    if (is.null(group) || !group %in% names(meta)) {
      return(no("missing_group"))
    }
    values <- as.character(meta[[group]])
    selected <- !is.na(values) & values %in% c(reference, comparison)
  }
  meta <- meta[selected, , drop = FALSE]
  recorded <- recorded[rownames(meta), , drop = FALSE]
  if (!nrow(meta)) return(no("no_analysis_units"))
  identities <- c("sample_id", "patient_id")
  if (!all(identities %in% names(recorded))) return(no("missing_recorded_identity"))
  # Recorded identifiers and explicitly named caller fields both constrain
  # inference. A bulk column ID copied into patient_id is only a placeholder.
  fields <- function(data) {
    columns <- .ps_iu_identity_columns(data)
    lapply(data[, columns, drop = FALSE], .ps_iu_trim_id)
  }
  declared <- fields(meta)
  identity_sources <- list(fields(recorded), declared)
  bulk_ids <- identical(psobj$fit_type, "bulk") &&
    identical(as.character(recorded$patient_id), rownames(meta))
  if (bulk_ids) identity_sources[[1L]]$patient_id <- NULL
  for (source in identity_sources) {
    for (name in names(source)) {
      if (!is.null(paired_by) && !name %in% identities) next
      value <- source[[name]]
      if (!all(.ps_iu_has_id(value, name))) return(no(paste0("missing_", name)))
      if (is.null(paired_by) && anyDuplicated(value)) return(no(paste0("repeated_", name)))
    }
  }
  if (is.null(paired_by)) {
    bulk_ids <- bulk_ids &&
      (is.null(declared$patient_id) || identical(as.character(declared$patient_id), rownames(meta)))
    return(list(eligible = TRUE, reason = if (bulk_ids) "bulk_independence_assumed_from_input" else
      "independent_analysis_units"))
  }
  if (!is.character(paired_by) || length(paired_by) != 1L ||
      is.na(paired_by) || !nzchar(paired_by) || !paired_by %in% names(meta)) {
    return(no("invalid_pairing_column"))
  }
  pair <- as.character(meta[[paired_by]])
  if (!all(.ps_u_has_pair_id(pair))) return(no("missing_pair_identity"))
  groups <- as.character(meta[[group]])
  if (anyDuplicated(data.frame(pair = pair, group = groups,
                               stringsAsFactors = FALSE))) {
    return(no("repeated_pair_by_group"))
  }
  complete <- split(groups, pair)
  n_complete <- sum(vapply(complete, function(x) {
    setequal(unique(x), c(reference, comparison))
  }, logical(1)))
  if (n_complete < 3L) return(no("fewer_than_three_complete_pairs"))
  for (source in identity_sources) {
    for (name in names(source)) {
      ids <- source[[name]]
      keep <- .ps_iu_has_id(ids, name)
      map <- unique(data.frame(identity = ids[keep], pair = pair[keep]))
      if (anyDuplicated(map$identity)) {
        return(no(paste0(name, "_maps_to_multiple_pairs")))
      }
    }
  }
  list(eligible = TRUE, reason = "independent_paired_analysis_units")
}

#######################################################
############## Standardized effect sizes ##############
#######################################################

.ps_es_standardized_effect <- function(ref, cmp, paired = FALSE, conf_level = .95,
                                    compute_interval = TRUE) {
  if (paired) {
    ok <- is.finite(ref) & is.finite(cmp)
    ref <- ref[ok]
    cmp <- cmp[ok]
    difference <- cmp - ref
    df <- length(difference) - 1L
    denominator <- if (length(difference) >= 2L) stats::sd(difference) else NA_real_
    multiplier <- if (length(difference)) 1 / sqrt(length(difference)) else NA_real_
    numerator <- if (length(difference)) mean(difference) else NA_real_
  } else {
    ref <- ref[is.finite(ref)]
    cmp <- cmp[is.finite(cmp)]
    df <- length(ref) + length(cmp) - 2L
    denominator <- if (length(ref) >= 2L && length(cmp) >= 2L) sqrt(
      ((length(ref) - 1L) * stats::var(ref) + (length(cmp) - 1L) * stats::var(cmp)) / df
    ) else NA_real_
    multiplier <- if (length(ref) && length(cmp)) sqrt(1 / length(ref) + 1 / length(cmp)) else NA_real_
    numerator <- if (length(ref) && length(cmp)) mean(cmp) - mean(ref) else NA_real_
  }
  d <- if (is.finite(denominator) && denominator > 0) numerator / denominator else NA_real_
  correction <- if (df > 1L) exp(lgamma(df / 2) - .5 * log(df / 2) - lgamma((df - 1) / 2)) else NA_real_
  ci <- c(NA_real_, NA_real_)
  cdf_fallback_used <- FALSE
  ci_status <- if (compute_interval) "not_evaluable" else "not_requested"
  if (compute_interval && is.finite(d) && is.finite(multiplier) && df > 0L) {
    statistic <- d / multiplier
    tail <- (1 - conf_level) / 2
    solve_ncp <- function(probability) {
      sign <- if (statistic < 0) -1 else 1
      observed <- abs(statistic)
      target <- if (sign < 0) 1 - probability else probability
      f <- function(ncp) {
        # Warnings can make a finite CDF unreliable. Use the same noncentral-t
        # CDF through its normal/chi-square mixture in that case.
        value <- tryCatch(stats::pt(observed, df = df, ncp = ncp),
                          warning = function(w) NA_real_, error = function(e) NA_real_)
        if (!is.finite(value)) {
          cdf_fallback_used <<- TRUE
          integrated <- tryCatch(stats::integrate(function(u) {
            stats::pnorm(observed * sqrt(stats::qchisq(u, df) / df) - ncp)
          }, 0, 1, rel.tol = 1e-10, abs.tol = 1e-10,
          subdivisions = 1000L, stop.on.error = TRUE),
          warning = function(w) NULL, error = function(e) NULL)
          if (!is.null(integrated) && identical(integrated$message, "OK") &&
              is.finite(integrated$value) && is.finite(integrated$abs.error) &&
              integrated$abs.error < 1e-8) value <- integrated$value
        }
        value - target
      }
      anchor <- observed
      initial <- f(anchor)
      if (!is.finite(initial)) return(NA_real_)
      if (initial == 0) return(sign * anchor)
      direction <- if (initial > 0) 1 else -1
      previous <- anchor
      span <- 1
      for (i in seq_len(60L)) {
        probe <- anchor + direction * span
        value <- f(probe)
        # A remote-tail failure can still leave a computable endpoint.
        # Search from the last finite CDF evaluation.
        if (!is.finite(value)) {
          failed_probe <- probe
          for (j in seq_len(60L)) {
            probe <- (previous + failed_probe) / 2
            value <- f(probe)
            if (is.finite(value)) {
              if (value * initial <= 0) break
              previous <- probe
            } else failed_probe <- probe
            if (abs(failed_probe - previous) < 1e-10) return(NA_real_)
          }
        }
        if (!is.finite(value)) return(NA_real_)
        if (value * initial <= 0) {
          bounds <- sort(c(previous, probe))
          root <- tryCatch(stats::uniroot(f, bounds, tol = 1e-9)$root,
                           warning = function(w) NA_real_, error = function(e) NA_real_)
          residual <- if (is.finite(root)) f(root) else NA_real_
          return(if (is.finite(residual) && abs(residual) < 1e-7) sign * root else NA_real_)
        }
        previous <- probe
        span <- span * 1.5
      }
      NA_real_
    }
    ci <- tryCatch(c(solve_ncp(1 - tail), solve_ncp(tail)) * multiplier,
                   error = function(e) c(NA_real_, NA_real_))
    ci_status <- if (all(is.finite(ci))) "estimable" else "numerical_failure"
    if (ci_status == "numerical_failure") ci[] <- NA_real_
  }
  # Both point estimates target the same population effect.
  # The noncentral-t interval stays on the population scale without J.
  data.frame(cohens_d = d, hedges_g = correction * d,
             effect_status = if (is.finite(d)) "estimable" else "not_evaluable",
             cohens_d_ci_low = ci[1], cohens_d_ci_high = ci[2],
             hedges_g_ci_low = ci[1], hedges_g_ci_high = ci[2],
             effect_ci_low = ci[1], effect_ci_high = ci[2],
             effect_size_df = df, hedges_correction = correction,
             ci_level = conf_level,
             ci_method = "noncentral_t_population_standardized_effect",
             ci_numeric_method = if (cdf_fallback_used) "normal_chisquare_integral_fallback" else "stats_pt",
             ci_status = ci_status, stringsAsFactors = FALSE)
}

.ps_es_choose_display_effect <- function(tab) {
  small_sample <- any(pmin(tab$n_reference, tab$n_comparison) < 6L)
  metric <- if (small_sample) "hedges_g" else "cohens_d"
  tab$display_effect <- tab[[metric]]
  tab$display_effect_metric <- metric
  tab$effect_point_size <- ifelse(is.finite(tab$display_effect), abs(tab$display_effect), 0)
  tab
}
