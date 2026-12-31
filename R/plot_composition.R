########################################################
############## Pathway Share and Activity ##############
########################################################

#' Compare pathway Share across groups
#'
#' Builds six related ggplots from a saved result. By default, the three
#' composition panels use Share over all Known pathways. The remaining plots
#' show saved Unknown proportions, raw Activity with error bars, and group
#' shares within each Activity category. The closed option uses the saved
#' proportions.
#'
#' @param result A fitted result list, such as `psobj$fit`. The default
#'   requires `raw_activity_matrix` coefficients.
#'   The separate Unknown panel and the explicit `denominator = "closed"`
#'   display use `closed_allocation_proportion_matrix` (percentage units),
#'   falling back to `proportion_matrix` for older fits.
#' @param showpathway Number of top Known pathways to keep individually when
#'   supplied explicitly. Calls omitting it display eight pathways unless
#'   `n_top` is supplied.
#' @param meta Sample metadata. Optional. When used for grouping, an explicit
#'   `Sample` column must contain unique sample IDs.
#' @param ... No additional arguments are used.
#' @param group.by Optional grouping column in `meta`. Factors follow their
#'   level order. Samples with missing group labels are omitted.
#' @param group.1,group.2 Supply one comparison and one reference level for
#'   `display = "dumbbell"`. Lines connect the reference to the comparison
#'   group. Other groups are excluded from this display.
#' @param sort_by One of `"mean"`, `"variance"`, `"cv"`, `"alphabetical"`.
#'   The default ranks pathways by the mean of the group means, giving
#'   each group equal weight. With one group, variance and CV fall back to
#'   the mean because between-group variation is undefined.
#' @param group_colors Optional named character vector of group -> color.
#' @param drop_noise Logical. If `TRUE`, drop noise-pattern columns.
#'   Defaults to `FALSE`.
#' @param unknown_palette Optional character vector of colors used for
#'   Unknown modules.
#' @param pathway_colors Optional named pathway colors. Unspecified pathways
#'   use category tints and distinct colors for other pathways in stacks.
#' @param plot_theme A ggplot theme. Defaults to `theme_yting()`.
#' @param n_top Display limit for Known pathways. By default, show eight when
#'   `showpathway` is omitted. An explicit `n_top` overrides the `showpathway` limit. Selection uses
#'   `sort_by`; input matrices are unchanged.
#' @param display With more than 50 fitted Known pathways, Known Share defaults
#'   to grouped bars (`"ledger"`). Smaller dictionaries and closed allocations
#'   default to stacked bars (`"stack"`). Set either explicitly to override.
#'   In the grouped Known Share plots, the bars show the selected pathways
#'   on the original percentage scale. The pooled remainder is retained in
#'   `allpath$data` and shown in the stack. Use `"dumbbell"` for two groups.
#'   Dumbbells connect group means, not paired samples. Known Share uses
#'   the same `sort_by` order in each view. Neither alternative shows SEM.
#' @param highlight Optional pathway or category names to show in the focus
#'   color in alternate displays. Grouped Known Share bars use group colors
#'   and dumbbell endpoints use gray by default. Explicit user
#'   colors take priority.
#' @param label_categories Logical. Add direct category names to the three
#'   composition stacks, supplementing hue and within-category tints. Defaults
#'   to `TRUE`; alternate displays already label items on their axes.
#' @param denominator `"known"` (default) uses each sample's raw coefficient
#'   divided by the sum of ALL Known coefficients before averaging by group.
#'   Top-K is display only; unselected Known components form Other Known.
#'   Unknown and Background are excluded from this denominator. Group means
#'   use only samples with estimable Known Share. Captions report affected
#'   groups and their sample counts. See `ps_structure_coordinate` for each
#'   sample's Share and estimation status. `"closed"` uses the saved allocation;
#'   current fits include Background and Unallocated Residual in Other.
#'   Current closed allocation summaries exclude zero-input samples and
#'   report affected group counts, including in the separate Unknown panel.
#'   With `"known"`, `known_only_100` uses the same composition as `allpath`.
#'   With `"closed"`, `known_only_100` rescales the selected Known pathways to
#'   100% within each group. The Known Share exclusions apply only to the three
#'   Known composition panels. Unknown panels use the saved allocation and
#'   Activity panels retain raw units when available.
#' @details For `allpath_bar_err`, each sample contributes the mean of its
#'   member values in each category. Group means and SEM use these sample-level
#'   means. Missing member values propagate to the category summary.
#' @return Named list of ggplots: `allpath`, `known_only`, `known_only_100`,
#'   `unknown`, `allpath_bar_err`, `allpath_stacked100`.
#' @examples
#' \dontrun{
#' plots <- ps_share_stack_plot(res, meta = meta, group.by = "group")
#' print(plots$allpath)
#' }
#' @export
ps_share_stack_plot <- function(result,
                            showpathway = 20,
                            meta = NULL,
                            sort_by = "mean",
                            drop_noise = FALSE,
                            unknown_palette = NULL,
                            pathway_colors = NULL,
                            plot_theme = theme_yting(),
                            n_top = NULL,
                            display = c("stack", "ledger", "dumbbell"),
                            highlight = NULL,
                            label_categories = TRUE,
                            denominator = c("known", "closed"), ...,
                            group.by = NULL, group.1 = NULL, group.2 = NULL,
                            group_colors = NULL) {

  .ps_fap_check_extra_options(list(...), character(), "ps_share_stack_plot")
  denominator <- match.arg(denominator)
  auto_display <- missing(display)
  display <- match.arg(display)
  if (display == "dumbbell") {
    contrast <- .ps_cg_validate_contrast(group.by, group.1, group.2)
  } else if (!is.null(group.by) && !.ps_cg_is_label(group.by)) {
    stop("group.by must name one metadata column.", call. = FALSE)
  }
  group <- group.by
  if (!is.null(group) && !group %in% names(meta)) {
    stop("group.by column not found in metadata: ", group, call. = FALSE)
  }
  if (!is.logical(label_categories) || length(label_categories) != 1L || is.na(label_categories)) {
    stop("label_categories must be TRUE or FALSE", call. = FALSE)
  }
  user_group_colors <- group_colors
  user_unknown_palette <- unknown_palette

  if (is.null(n_top)) n_top <- if (missing(showpathway)) 8 else showpathway
  if (!is.numeric(n_top) || length(n_top) != 1L || !is.finite(n_top) ||
      n_top < 0 || n_top > .Machine$integer.max || n_top != floor(n_top)) {
    stop("Use a non-negative integer for n_top or showpathway.", call. = FALSE)
  }

  if (inherits(result, "psobj")) {
    stop("Supply the fitted result list as result = psobj$fit.", call. = FALSE)
  }
  if (!is.list(result)) {
    stop("result must be a fitted result list, such as psobj$fit.", call. = FALSE)
  }
  activity <- result$raw_activity_matrix
  saved_pm <- .ps_pcom_saved_proportions(result)
  saved_is_percent <- !is.null(result[["closed_allocation_proportion_matrix"]])
  saved_field <- if (saved_is_percent) "closed_allocation_proportion_matrix" else "proportion_matrix"
  if (denominator == "known" && is.null(activity)) {
    stop("The fitted result needs raw_activity_matrix to plot Known Share. Supply result = psobj$fit.",
         call. = FALSE)
  }
  if (denominator == "closed" && is.null(saved_pm)) {
    stop("The fitted result needs closed_allocation_proportion_matrix or proportion_matrix for denominator = 'closed'.",
         call. = FALSE)
  }
  if (!is.null(saved_pm) && (saved_is_percent || denominator == "known")) {
    saved_pm <- as.matrix(saved_pm)
    sample_ids <- rownames(saved_pm)
    components <- colnames(saved_pm)
    if (!is.numeric(saved_pm) || is.null(sample_ids) || is.null(components) ||
        anyNA(sample_ids) || anyNA(components) ||
        any(!nzchar(sample_ids)) || any(!nzchar(components)) ||
        anyDuplicated(sample_ids) || anyDuplicated(components)) {
      stop("Saved ", saved_field, " must be numeric with unique named sample and component axes.",
           call. = FALSE)
    }
    if (!is.null(activity)) {
      activity_ids <- rownames(activity)
      matched <- if (saved_is_percent) {
        setequal(sample_ids, activity_ids)
      } else {
        all(activity_ids %in% sample_ids)
      }
      if (!matched) {
        requirement <- if (saved_is_percent) "match" else "cover"
        stop("Saved ", saved_field, " sample IDs must ", requirement,
             " the raw Activity sample IDs.", call. = FALSE)
      }
    }
  }
  share_bundle <- NULL
  share_roles <- NULL
  pm <- saved_pm
  if (denominator == "known") {
    activity <- as.matrix(activity)
    share_roles <- .ps_pcom_component_roles(result, colnames(activity))
    known <- names(share_roles)[share_roles == "known"]
    share_bundle <- .ps_ks_compute_known_share(activity, known)
    # The separate Unknown panel uses saved proportions.
    pm <- matrix(NA_real_, nrow(activity), ncol(activity), dimnames = dimnames(activity))
    if (!is.null(saved_pm)) {
      unknown <- intersect(names(share_roles)[share_roles == "unknown"], colnames(saved_pm))
      pm[, unknown] <- saved_pm[rownames(activity), unknown, drop = FALSE]
    }
    pm[, known] <- share_bundle$share_percent / 100
  }
  if (all(grepl("^V\\d+$", colnames(pm))) && !is.null(result$gene_sets_combined)) {
    cn <- names(result$gene_sets_combined)
    if (length(cn) >= ncol(pm)) colnames(pm) <- cn[seq_len(ncol(pm))]
  }
  if (display == "dumbbell") {
    meta <- .ps_cg_align_contrast_data(meta, rownames(pm),
      if (is.data.frame(meta) && "Sample" %in% names(meta)) "Sample" else NULL)
    .ps_cg_validate_contrast(group, contrast$group.1, contrast$group.2, meta[[group]])
  } else if (!is.null(group)) {
    .ps_cg_check_columns(meta)
  }

  df_long <- .ps_pcom_long(pm)
  if (drop_noise) {
    is_noise <- grepl(.NOISE_RE, df_long$Pathway, ignore.case = TRUE)
    # Keep components marked Known even when their names match the pattern.
    if (denominator == "known") {
      is_noise <- is_noise & !df_long$Pathway %in% share_bundle$known_columns
    }
    df_long <- df_long[!is_noise, , drop = FALSE]
  }

  valid_meta <- !is.null(group)
  if (valid_meta) {
    ids <- if ("Sample" %in% names(meta)) meta[["Sample"]] else rownames(meta)
    labels <- meta[[group]]
    if (!is.atomic(labels) || length(labels) != nrow(meta)) {
      stop("The group column must contain one label per sample.", call. = FALSE)
    }
    if (!is.null(dim(labels))) dim(labels) <- NULL
    if (anyDuplicated(ids)) {
      stop("metadata Sample IDs must be unique for grouping.", call. = FALSE)
    }
    missing_samples <- setdiff(unique(df_long$Sample), ids)
    if (length(missing_samples)) {
      stop("metadata must contain every plotted sample. Missing: ",
           paste(utils::head(missing_samples, 8L), collapse = ", "), ".", call. = FALSE)
    }
    groups <- tibble::tibble(Sample = ids, Group = labels)
    df_long <- dplyr::left_join(df_long, groups, by = "Sample")
  } else {
    df_long$Group <- "All"
  }

  df_long <- df_long[!is.na(df_long$Group), , drop = FALSE]
  if (!nrow(df_long)) stop("No samples have a group label.", call. = FALSE)
  group_levels <- if (is.factor(df_long$Group)) {
    levels(droplevels(df_long$Group))
  } else {
    unique(as.character(df_long$Group))
  }
  if (display == "dumbbell") {
    group_levels <- c(contrast$group.2, contrast$group.1)
    df_long <- df_long[df_long$Group %in% group_levels, , drop = FALSE]
  }
  df_long$Group <- factor(df_long$Group, levels = group_levels)

  allocation_support <- NULL
  allocation_long <- df_long
  if (saved_is_percent) {
    estimable <- .ps_pcom_allocation_estimable(saved_pm)
    allocation_support <- .ps_pcom_group_support(df_long, estimable)
    allocation_long$Proportion[!estimable[df_long$Sample]] <- NA_real_
  }
  allocation_caption <- .ps_pcom_support_caption(allocation_support, "Closed allocation")

  if (denominator == "known") {
    unknowns <- names(share_roles)[share_roles == "unknown"]
    known_paths <- share_bundle$known_columns
    if (auto_display) display <- .ps_pcom_default_display(length(known_paths))
  } else if (saved_is_percent) {
    closed_roles <- .ps_pcom_component_roles(result, colnames(pm))
    unknowns <- names(closed_roles)[closed_roles == "unknown"]
    known_paths <- names(closed_roles)[closed_roles == "known"]
  } else {
    unknowns <- grep(.UNKNOWN_RE, unique(df_long$Pathway), value = TRUE)
    known_paths <- setdiff(unique(df_long$Pathway), unknowns)
  }

  composition_long <- if (denominator == "known") df_long else allocation_long
  pathway_stats <- composition_long |>
    dplyr::filter(Pathway %in% known_paths, is.finite(Proportion)) |>
    dplyr::group_by(Group, Pathway) |>
    dplyr::summarise(mu = mean(Proportion, na.rm = TRUE), .groups = "drop") |>
    dplyr::group_by(Pathway) |>
    dplyr::summarise(
      avg = mean(mu, na.rm = TRUE),
      var = stats::var(mu, na.rm = TRUE),
      cv = stats::sd(mu, na.rm = TRUE) / (avg + 1e-10),
      .groups = "drop"
    )

  if (!.ps_cg_is_label(sort_by) || !sort_by %in% c("mean", "variance", "cv", "alphabetical")) {
    stop("sort_by must be one of 'mean','variance','cv','alphabetical'", call. = FALSE)
  }
  if (length(group_levels) < 2L && sort_by %in% c("variance", "cv")) {
    warning("Between-group variation needs at least two groups. Ranking by mean Share.", call. = FALSE)
    sort_by <- "mean"
  }
  pathway_stats <- switch(sort_by,
    mean = dplyr::arrange(pathway_stats, dplyr::desc(avg)),
    variance = dplyr::arrange(pathway_stats, dplyr::desc(var)),
    cv = dplyr::arrange(pathway_stats, dplyr::desc(cv)),
    alphabetical = dplyr::arrange(pathway_stats, Pathway)
  )

  top_known <- pathway_stats |>
    dplyr::slice_head(n = n_top) |>
    dplyr::pull(Pathway)

  pools <- .ps_pcom_pool_labels(c("Other Known", "Other", "Unknown"), known_paths)
  other_known <- if (denominator == "known") pools[["Other Known"]] else pools[["Other"]]
  bucket <- function(pathway) {
    dplyr::case_when(
      pathway %in% top_known ~ pathway,
      pathway %in% unknowns ~ pools[["Unknown"]],
      pathway %in% known_paths ~ other_known,
      TRUE ~ pools[["Other"]]
    )
  }
  df_cat <- df_long |> dplyr::mutate(Category = bucket(Pathway))
  allocation_cat <- df_cat
  allocation_cat$Proportion <- allocation_long$Proportion
  skip_missing <- denominator == "known" || saved_is_percent

  group_support <- NULL
  share_caption <- NULL
  if (denominator == "known") {
    status <- share_bundle$unit_status
    group_support <- .ps_pcom_group_support(df_long, setNames(status$estimable, status$unit_id))
    share_caption <- .ps_pcom_support_caption(group_support, "Known Share")
    # First sum display buckets per sample, then average sample Shares.
    comb <- df_cat |>
      dplyr::filter(Pathway %in% known_paths) |>
      dplyr::group_by(Group, Sample, Category) |>
      dplyr::summarise(P = sum(Proportion), .groups = "drop") |>
      dplyr::group_by(Group, Category) |>
      dplyr::summarise(P = if (all(is.na(P))) NA_real_ else mean(P, na.rm = TRUE),
                       Percentage = P * 100, .groups = "drop")
  } else {
    comb <- allocation_cat |>
      dplyr::group_by(Group, Category) |>
      dplyr::summarise(P = .ps_pcom_allocation_sum(Proportion, saved_is_percent), .groups = "drop") |>
      dplyr::group_by(Group) |>
      dplyr::mutate(Percentage = P / sum(P) * 100) |>
      dplyr::ungroup()
  }

  legend_levels <- unique(c(top_known, other_known, pools[["Other"]], pools[["Unknown"]]))
  comb$Category <- factor(comb$Category, levels = legend_levels)
  if (denominator == "known") comb <- dplyr::arrange(comb, Group, Category)

  stack_ids <- if (display == "stack") top_known
  cols_all <- .ps_pr_program_colors(top_known, stack_ids)
  cols_all[pools] <- .ps_pr_program_colors(names(pools))
  categories <- .ps_pr_program_category(top_known)
  categories[top_known %in% names(pools)] <- "Pathway"
  categories[pools] <- .ps_pr_program_category(names(pools))
  if (!is.null(pathway_colors)) {
    use <- intersect(names(pathway_colors), names(cols_all))
    cols_all[use] <- pathway_colors[use]
  }
  known_cols <- cols_all[top_known]

  p_all <- ggplot2::ggplot(comb, ggplot2::aes(x = Group, y = Percentage, fill = Category)) +
    ggplot2::geom_col(na.rm = skip_missing) +
    ggplot2::scale_fill_manual(values = cols_all, breaks = legend_levels,
      labels = .ps_ph_pathway_labels, name = NULL) +
    plot_theme

  if (display == "stack" && !label_categories) {
    p_all <- p_all + ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1)) +
      ggplot2::scale_x_discrete(labels = function(x) .ps_ph_wrap_labels(x, 18L)) +
      ggplot2::theme(legend.position = "right", legend.direction = "vertical")
  }

  kno2 <- if (denominator == "known") comb else allocation_cat |>
    dplyr::filter(Category %in% top_known) |>
    dplyr::group_by(Group, Category) |>
    dplyr::summarise(P = .ps_pcom_allocation_sum(Proportion, saved_is_percent), .groups = "drop") |>
    dplyr::group_by(Group) |>
    dplyr::mutate(Percentage = P / sum(P) * 100) |>
    dplyr::ungroup()

  p_kno100 <- ggplot2::ggplot(kno2, ggplot2::aes(x = Group, y = Percentage, fill = Category)) +
    ggplot2::geom_col(na.rm = skip_missing) +
    ggplot2::scale_fill_manual(values = if (denominator == "known") cols_all else known_cols,
      labels = .ps_ph_short_component_names, name = NULL) +
    plot_theme

  kno <- comb |> dplyr::filter(Category %in% top_known)
  p_kno <- ggplot2::ggplot(kno, ggplot2::aes(x = Group, y = Percentage, fill = Category)) +
    ggplot2::geom_col(na.rm = skip_missing) +
    ggplot2::scale_fill_manual(values = known_cols, labels = .ps_ph_short_component_names, name = NULL) +
    plot_theme

  scale_factor <- 1
  show_percent <- saved_is_percent
  if (!saved_is_percent) {
    prop_max <- suppressWarnings(max(if (denominator == "known") saved_pm else df_cat$Proportion, na.rm = TRUE))
    show_percent <- is.finite(prop_max) && prop_max <= (1 + sqrt(.Machine$double.eps))
    if (show_percent) scale_factor <- 100
  }
  unknown_axis <- if (show_percent) "Unknown module proportion (%)" else
    "Unknown module proportion (input units)"

  unk <- allocation_cat |>
    dplyr::filter(Pathway %in% unknowns) |>
    dplyr::group_by(Group, Pathway) |>
    dplyr::summarise(Percentage = if (saved_is_percent && all(is.na(Proportion))) NA_real_ else
      mean(Proportion, na.rm = saved_is_percent) * scale_factor, .groups = "drop")

  present_unknown <- unk |>
    dplyr::group_by(Pathway) |>
    dplyr::summarise(total = sum(Percentage, na.rm = TRUE),
                     unavailable = all(is.na(Percentage)), .groups = "drop") |>
    dplyr::filter(total > 0 | (saved_is_percent & .data$unavailable))
  unk <- dplyr::semi_join(unk, present_unknown, by = "Pathway")

  unk_lv <- sort(unique(unk$Pathway))
  if (length(unk_lv) > 0) {
    if (is.null(unknown_palette) || !length(unknown_palette)) {
      pal_unk <- .ps_pr_unknown_colors(unk_lv)
    } else {
      pal_unk <- setNames(rep(unknown_palette, length.out = length(unk_lv)), unk_lv)
    }
    # The Unknown bars are stacked within each group.
    grp_tot <- tapply(unk$Percentage, unk$Group, sum, na.rm = TRUE)
    max_unknown <- suppressWarnings(max(grp_tot, na.rm = TRUE))
    if (!is.finite(max_unknown)) max_unknown <- 0
    y_upper <- max(max_unknown * 1.1, max_unknown + 1)
    y_upper <- min(100, y_upper)
    if (y_upper <= 0) y_upper <- 5
  } else {
    pal_unk <- character(0)
    y_upper <- 100
  }

  p_unk <- ggplot2::ggplot(unk, ggplot2::aes(x = Group, y = Percentage, fill = Pathway)) +
    ggplot2::geom_col(na.rm = saved_is_percent) +
    ggplot2::scale_y_continuous(limits = c(0, y_upper), expand = ggplot2::expansion(mult = c(0, .02))) +
    ggplot2::scale_fill_manual(values = pal_unk, breaks = unk_lv,
      labels = .ps_ph_short_component_names, name = NULL) +
    ggplot2::labs(title = "Unknown Module Proportions (per Group)",
                  x = "Group", y = "Percentage (%)") +
    plot_theme

  # Keep the same pathway buckets when computing group Activity summaries.
  if (!is.null(activity)) {
    df_cat_raw <- .ps_pcom_long(activity) |>
      dplyr::mutate(Category = bucket(Pathway))

    if (valid_meta) {
      group_info <- df_long |>
        dplyr::select(Sample, Group) |>
        dplyr::distinct()

      df_cat_raw <- df_cat_raw |>
        dplyr::inner_join(group_info, by = "Sample")
    } else {
      df_cat_raw$Group <- "All"
    }

    category_members <- df_cat_raw
    activity_scale <- 1
  } else {
    message("No raw_activity_matrix found, using ", saved_field, " for allpath_bar_err")
    category_members <- df_cat
    activity_scale <- scale_factor
  }
  group_pw_cat <- category_members |>
    dplyr::group_by(Category, Group, Sample) |>
    dplyr::summarise(Proportion = mean(Proportion), .groups = "drop_last") |>
    dplyr::summarise(mean_prop = mean(Proportion) * activity_scale,
                     se_prop = stats::sd(Proportion) / sqrt(dplyr::n()) * activity_scale,
                     .groups = "drop")
  group_pw_cat$Category <- factor(group_pw_cat$Category, levels = legend_levels)

  if (is.null(group_colors)) {
    group_colors <- setNames(rep(yting_palette("accent"), length.out = length(group_levels)), group_levels)
  } else {
    miss <- setdiff(group_levels, names(group_colors))
    if (length(miss) > 0) {
      extra <- rep(yting_palette("accent"), length.out = length(miss))
      group_colors <- c(group_colors, setNames(extra, miss))
    }
    group_colors <- group_colors[group_levels]
  }

  allpath_bar_err <- ggplot2::ggplot(group_pw_cat,
                         ggplot2::aes(x = Category, y = mean_prop, fill = Group)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = mean_prop - se_prop,
                                        ymax = mean_prop + se_prop),
                           width = 0.2,
                           position = ggplot2::position_dodge(width = 0.8)) +
    ggplot2::scale_x_discrete(drop = FALSE, labels = .ps_ph_short_component_names) +
    ggplot2::scale_fill_manual(values = group_colors) +
    plot_theme

  # Use the program total across groups as the denominator.
  group_pw_pct_cat <- group_pw_cat |>
    dplyr::group_by(Category) |>
    dplyr::mutate(pct_within_cat = mean_prop / sum(mean_prop) * 100) |>
    dplyr::ungroup()

  allpath_stacked100 <- ggplot2::ggplot(group_pw_pct_cat,
                              ggplot2::aes(x = Category, y = pct_within_cat, fill = Group)) +
    ggplot2::geom_col(position = "fill", width = 0.75) +
    ggplot2::scale_x_discrete(drop = FALSE, labels = .ps_ph_short_component_names) +
    ggplot2::scale_y_continuous(labels = scales::percent_format()) +
    ggplot2::scale_fill_manual(values = group_colors) +
    plot_theme

  out <- list(
    allpath            = p_all,
    known_only         = p_kno,
    known_only_100     = p_kno100,
    unknown            = p_unk,
    allpath_bar_err    = allpath_bar_err,
    allpath_stacked100 = allpath_stacked100
  )
  known_axis <- if (denominator == "known") "Share (%)" else "Allocation share across displayed programs (%)"
  out$allpath <- out$allpath + ggplot2::labs(
    title = if (denominator == "known") "Known pathway composition" else "Program composition", y = known_axis)
  out$known_only <- out$known_only + ggplot2::labs(
    title = paste("Top", n_top, "Known pathways"), y = known_axis
  )
  out$known_only_100 <- out$known_only_100 + ggplot2::labs(
    title = if (denominator == "known") "Known pathway composition" else
      "Composition within selected Known pathways",
    y = if (denominator == "known") known_axis else "Allocation share within selected Known pathways (%)")
  out$unknown <- out$unknown + ggplot2::labs(
    title = if (denominator == "known" && is.null(saved_pm))
      "Unknown allocation unavailable" else
      "Unknown modules",
    y = unknown_axis)
  mean_axis <- if (!is.null(activity)) {
    "Mean Activity"
  } else if (show_percent) {
    "Mean allocation share (%)"
  } else {
    "Mean proportion (input units)"
  }
  out$allpath_bar_err <- out$allpath_bar_err + ggplot2::labs(
    title = "Mean Activity by group", x = NULL, y = mean_axis
  )
  out$allpath_stacked100 <- out$allpath_stacked100 + ggplot2::labs(
    title = "Group composition by program", x = NULL, y = "Group share within each program (%)"
  )
  if (display != "stack") {
    colors <- cols_all[!names(cols_all) %in% highlight]
    unk_colors <- setNames(rep(yting_palette("grey")[[4]], length(unk_lv)), unk_lv)
    unk_colors <- unk_colors[!names(unk_colors) %in% highlight]
    specs <- list(
      allpath = list("Category", "Percentage", known_axis, colors),
      known_only = list("Category", "Percentage", known_axis, colors),
      known_only_100 = list("Category", "Percentage",
        if (denominator == "known") known_axis else "Allocation share within selected Known pathways (%)",
        colors),
      unknown = list("Pathway", "Percentage", unknown_axis, unk_colors),
      allpath_bar_err = list("Category", "mean_prop", mean_axis, colors),
      allpath_stacked100 = list("Category", "pct_within_cat", "Group share within each program (%)", colors)
    )
    gray <- setNames(rep(yting_palette("grey")[[3]], 3), c("positive", "negative", "zero"))
    share_views <- c("allpath", "known_only", "known_only_100")
    grouped_share <- display == "ledger" && denominator == "known" && length(top_known) > 0L
    redraw <- if (auto_display) share_views else names(out)
    if (grouped_share) {
      bars <- .ps_pcom_grouped_share(kno, top_known, user_group_colors,
                                    pathway_colors, highlight, plot_theme, sort_by)
      out$known_only <- .ps_pbar_attach_bar_data(bars, kno)
      out$allpath <- out$known_only_100 <- .ps_pbar_attach_bar_data(bars, comb)
      redraw <- setdiff(redraw, share_views)
    }
    for (nm in redraw) {
      spec <- specs[[nm]]
      src <- out[[nm]]$data
      if (display == "ledger") {
        p <- .ps_pbar_draw_summary_bars(src, spec[[1]], spec[[2]], group = "Group",
                               highlight = highlight, colors = spec[[4]],
                               plot_theme = plot_theme, xlab = spec[[3]])
      } else {
        p <- .ps_pbar_draw_dumbbell(src, spec[[1]], spec[[2]], "Group", gray,
                                 highlight, plot_theme, spec[[3]], groups = group_levels,
                                 item_order = if (denominator == "known" && nm %in% share_views) top_known)
        p <- p + ggplot2::labs(subtitle = paste(contrast$group.1, "\u2212", contrast$group.2))
        attr(p, "ps_contrast") <- paste0(contrast$group.1, " - ", contrast$group.2)
      }
      grp <- as.character(p$data$.ps_group)
      item <- as.character(p$data$.ps_item)
      use <- grp %in% names(user_group_colors)
      p$data$.ps_color[use] <- user_group_colors[grp[use]]
      use <- item %in% names(pathway_colors)
      p$data$.ps_color[use] <- pathway_colors[item[use]]
      if (nm == "unknown" && !is.null(user_unknown_palette)) {
        use <- item %in% names(pal_unk)
        p$data$.ps_color[use] <- pal_unk[item[use]]
      }
      out[[nm]] <- .ps_pbar_attach_bar_data(p, src)
    }
  }
  if (!is.null(allocation_caption)) {
    p <- out$unknown
    if (all(allocation_support$included == 0L)) {
      p <- .ps_pcom_unestimable_plot(p, plot_theme, "Unknown allocation could not be estimated.")
    }
    out$unknown <- p + ggplot2::labs(caption = allocation_caption)
  }
  composition_caption <- if (denominator == "known") share_caption else allocation_caption
  if ((display == "stack" && label_categories) || !is.null(composition_caption)) {
    support <- if (denominator == "known") group_support else allocation_support
    all_unavailable <- !is.null(composition_caption) && all(support$included == 0L)
    quantity <- if (denominator == "known") "Known Share" else "Closed allocation"
    for (nm in c("allpath", "known_only", "known_only_100")) {
      p <- out[[nm]]
      if (all_unavailable) {
        p <- .ps_pcom_unestimable_plot(p, plot_theme, paste(quantity, "could not be estimated."))
      } else if (display == "stack" && label_categories) {
        p <- .ps_pcom_composition_labels(p, cols_all, categories, na.rm = skip_missing)
      }
      if (!is.null(composition_caption)) {
        p <- p + ggplot2::labs(caption = composition_caption)
        if (display == "stack" && !all_unavailable) {
          p <- p + ggplot2::scale_x_discrete(limits = group_levels)
        }
      }
      out[[nm]] <- p
    }
  }
  attr(out, "ps_structure_coordinate") <- list(
    denominator = denominator,
    known_columns = if (denominator == "known") share_bundle$known_columns else NULL,
    role_source = if (denominator == "known") attr(share_roles, "source") else "saved_proportions",
    sample_share_percent = if (denominator == "known") share_bundle$share_percent else NULL,
    unit_status = if (denominator == "known") share_bundle$unit_status else NULL,
    group_support = group_support,
    allocation_group_support = allocation_support)
  out
}

###########################################################
############## Saved allocations and support ##############
###########################################################

# Add unit IDs only after reshaping so every component name remains available.
.ps_pcom_long <- function(x, value = "Proportion") {
  values <- as.data.frame(x, check.names = FALSE)
  tidyr::pivot_longer(values, dplyr::everything(), names_to = "Pathway", values_to = value) |>
    tibble::add_column(Sample = rep(rownames(values), each = ncol(values)), .before = 1L)
}

# Give pooled rows unique labels even when a pathway already uses the suffix.
.ps_pcom_pool_labels <- function(keys, known) {
  labels <- keys
  clash <- keys %in% known
  labels[clash] <- paste0(keys[clash], " (pooled)")
  setNames(make.unique(c(known, labels))[length(known) + seq_along(keys)], keys)
}

.ps_pcom_saved_proportions <- function(result) {
  result[["closed_allocation_proportion_matrix"]] %||% result[["proportion_matrix"]]
}

.ps_pcom_allocation_estimable <- function(proportions) {
  totals <- rowSums(proportions)
  is.finite(totals) & totals > 0
}

.ps_pcom_component_roles <- function(result, columns) {
  roles <- .ps_cr_saved_component_roles(result, columns)
  if (inherits(result, "ps_bulk_projection") && is.null(result$unknown_core)) {
    declared <- result$component_roles
    unknown <- declared$component[which(declared$role == "unknown")]
    roles[names(roles) %in% unknown & roles != "known"] <- "unknown"
  }
  roles
}

.ps_pcom_group_support <- function(data, estimable) {
  support <- dplyr::distinct(data, Group, Sample)
  support$estimable <- estimable[support$Sample]
  support |>
    dplyr::group_by(Group) |>
    dplyr::summarise(included = sum(.data$estimable), total = dplyr::n(), .groups = "drop")
}

.ps_pcom_support_caption <- function(support, quantity) {
  if (is.null(support)) return(NULL)
  affected <- support[support$included < support$total, , drop = FALSE]
  if (!nrow(affected)) return(NULL)
  paste0(quantity, " used only estimable samples (included/total): ",
    paste(sprintf("%s %d/%d", affected$Group, affected$included, affected$total),
          collapse = "; "), ".")
}

.ps_pcom_allocation_sum <- function(values, current) {
  sum(values, na.rm = current && any(!is.na(values)))
}

.ps_cr_saved_component_roles <- function(result, columns) {
  if (is.null(columns) || anyNA(columns) || any(!nzchar(columns)) ||
      anyDuplicated(columns)) stop("Structure requires unique named component columns.", call. = FALSE)
  known <- names(result$known_gene_sets)
  if (length(known)) {
    if (anyNA(known) || any(!nzchar(known)) || anyDuplicated(known) ||
        any(!known %in% columns))
      stop("The names of known_gene_sets must be unique, non-empty, non-missing, and present among the saved coefficient columns.", call. = FALSE)
    roles <- .ps_fap_read_component_roles(result, columns)
    roles[] <- ifelse(columns %in% known, "known",
                      ifelse(roles == "unknown", "unknown", "other"))
    attr(roles, "source") <- "known_gene_sets"
    return(roles)
  }
  roles <- .ps_fap_read_component_roles(result, columns)
  attr(roles, "source") <- if (!is.null(result$component_roles))
    "component_roles_helper" else "column_name_roles_background_excluded"
  roles
}

.ps_pcom_unestimable_plot <- function(p, plot_theme, label) {
  notice <- ggplot2::ggplot(p$data) +
    ggplot2::annotate("text", x = 0, y = 0, label = label) +
    ggplot2::scale_x_continuous(name = NULL, guide = "none") +
    ggplot2::scale_y_continuous(name = NULL, guide = "none") +
    ggplot2::labs(title = p$labels$title, subtitle = p$labels$subtitle) +
    plot_theme
  attr(notice, "ps_contrast") <- attr(p, "ps_contrast")
  notice
}

.ps_pcom_composition_labels <- function(p, colors, categories, na.rm = FALSE) {
  d <- p$data
  d$.ps_category_label <- unname(categories[as.character(d$Category)])
  d$.ps_category_label[!is.finite(d$Percentage) | d$Percentage <= 0] <- ""
  d$.ps_category_ink <- .ps_pr_label_text_color(unname(colors[as.character(d$Category)]))
  p + ggplot2::geom_text(data = d,
                          ggplot2::aes(label = .ps_category_label, color = .ps_category_ink,
                                       group = Category),
                          position = ggplot2::position_stack(vjust = 0.5),
                          size = 5 * 25.4 / 72.27, show.legend = FALSE, na.rm = na.rm) +
    ggplot2::scale_color_identity()
}

########################################################
############## Summary bars and dumbbells ##############
########################################################

.ps_pcom_default_display <- function(n_known) {
  if (n_known > 50L) "ledger" else "stack"
}

.ps_pcom_grouped_share <- function(data, pathways, group_colors, pathway_colors,
                                   highlight, plot_theme, sort_by) {
  groups <- levels(data$Group)
  n <- length(groups)
  # Match the delta plot and omit the near-duplicate rose from the fallback.
  colors <- setdiff(c(
    "#78ABC5", "#B85C7A", "#7566A6", "#76A88F", "#D7AD54", "#008C96",
    .ps_palette_sets$color1
  ), "#B94E78")
  colors <- stats::setNames(rep(colors, length.out = n), groups)
  use <- intersect(groups, names(group_colors))
  colors[use] <- group_colors[use]

  # Fixed offsets keep each group in the same slot even if its Share is missing.
  item <- as.character(data$Category)
  row <- match(item, rev(pathways))
  data$.ps_row <- row + .8 * (.5 - (as.integer(data$Group) - .5) / n)

  # Keep group identities separate, including when two groups share a color.
  fill <- as.integer(data$Group)
  focus <- item %in% highlight & !data$Group %in% names(group_colors)
  fill[focus] <- n + 1L
  use <- item %in% names(pathway_colors)
  fill[use] <- n + 1L + match(item[use], names(pathway_colors))
  values <- c(colors, yting_palette("accent")[["focus"]], pathway_colors)
  names(values) <- seq_along(values)
  data$.ps_fill <- factor(fill, levels = names(values))
  data <- data[is.finite(data$Percentage), , drop = FALSE]
  data$.ps_label <- ifelse(data$Percentage > 0 & data$Percentage < .0005,
                            "<0.001%", sprintf("%.3f%%", data$Percentage))
  title <- if (sort_by == "mean") "Leading pathways by mean Known Share" else "Known pathway Share"

  p <- ggplot2::ggplot(data, ggplot2::aes(x = Percentage, y = .data$.ps_row)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$.ps_fill), width = .72 / n,
                      orientation = "y", show.legend = TRUE) +
    ggplot2::scale_fill_manual(
      values = values, breaks = as.character(seq_len(n)), drop = FALSE,
      labels = .ps_ph_wrap_labels(groups, 40L),
      guide = ggplot2::guide_legend(nrow = if (n == 2L) .ps_ph_legend_rows(groups[1], groups[2]))
    ) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, .28)),
                                 labels = .ps_ph_format_number) +
    ggplot2::scale_y_continuous(
      breaks = seq_along(pathways), labels = rev(.ps_ph_pathway_labels(pathways)),
      limits = c(.5, length(pathways) + .5), expand = c(0, 0)
    ) +
    ggplot2::labs(title = title, x = "Share of total Known Activity (%)", y = NULL, fill = NULL) +
    plot_theme +
    ggplot2::theme(plot.title.position = "plot", legend.location = "plot",
                   legend.justification = "center", plot.margin = ggplot2::margin(5, 14, 5, 5))
  if (n > 2L) return(p)
  p + ggplot2::geom_text(ggplot2::aes(label = .data$.ps_label),
                          hjust = -.12, size = 6 / ggplot2::.pt, show.legend = FALSE)
}

# Order bars by the largest absolute value per item, breaking ties by item name.
# Prefer item colors over group colors, highlights, and sign colors.
.ps_pbar_draw_summary_bars <- function(data, item, value, group = NULL, n_top = NULL,
                             highlight = NULL, colors = NULL,
                             plot_theme = theme_yting(),
                             xlab = .ps_pbar_format_axis_label(value), title = NULL) {
  cols <- c(item, value, group)
  if (!is.data.frame(data) || !all(cols %in% names(data))) {
    stop("data must contain the specified item, value and group columns", call. = FALSE)
  }
  if (!is.numeric(data[[value]])) stop("value must identify a numeric column", call. = FALSE)
  .ps_pbar_check_n_top(n_top)
  if (!is.null(colors) && (is.null(names(colors)) || any(!nzchar(names(colors))))) {
    stop("colors must be a named vector of sign, group or item colors", call. = FALSE)
  }
  d <- data
  d$.ps_item <- as.character(d[[item]])
  keep <- !is.na(d$.ps_item) & is.finite(d[[value]])
  d <- d[keep, , drop = FALSE]
  d$.ps_value <- d[[value]]
  if (!is.null(group)) d$.ps_group <- d[[group]]
  key <- d[c(".ps_item", if (!is.null(group)) ".ps_group")]
  if (anyDuplicated(key)) stop("each item must have one value per group", call. = FALSE)
  ord <- .ps_pbar_order_bar_items(d$.ps_item, d$.ps_value, n_top)
  d <- d[d$.ps_item %in% ord, , drop = FALSE]
  d$.ps_item <- factor(d$.ps_item, levels = rev(ord))
  d$.ps_color <- .ps_pbar_bar_colors(as.character(d$.ps_item), d$.ps_value,
                                   if (!is.null(group)) as.character(d$.ps_group),
                                   highlight, colors)
  d$.ps_alpha <- rep(1, nrow(d))

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .ps_value, y = .ps_item)) +
    ggplot2::geom_vline(xintercept = 0, color = yting_palette("grey")[[3]], linewidth = 0.25) +
    ggplot2::geom_col(ggplot2::aes(fill = .ps_color, alpha = .ps_alpha), width = 0.72) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_alpha_identity() +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.12)),
      labels = .ps_ph_format_number) +
    ggplot2::labs(x = xlab, y = NULL, title = title) +
    plot_theme
  if (nrow(d) && !tolower(item) %in% c("gene", "gene_id", "gene_symbol", "symbol", "entrez", "ensembl")) {
    p <- p + ggplot2::scale_y_discrete(labels = .ps_ph_pathway_labels)
  }
  if (!is.null(group) && nrow(d)) p <- p + ggplot2::facet_wrap(~.ps_group)
  p
}

.ps_pbar_format_axis_label <- function(column) {
  switch(column, dShare = "\u0394Share (pp)", alpha = "Excess return \u03b1",
    tools::toTitleCase(gsub("_", " ", column, fixed = TRUE)))
}

.ps_pbar_check_n_top <- function(n_top) {
  if (!is.null(n_top) && (!is.numeric(n_top) || length(n_top) != 1L ||
                         !is.finite(n_top) || n_top < 0 || n_top != floor(n_top))) {
    stop("n_top must be NULL or a non-negative integer", call. = FALSE)
  }
}

.ps_pbar_order_bar_items <- function(item, value, n_top = NULL) {
  if (!length(item)) return(character())
  score <- tapply(abs(value), item, max)
  ord <- names(score)[order(-score, names(score))]
  if (!is.null(n_top)) ord <- head(ord, n_top)
  ord
}

.ps_pbar_bar_colors <- function(item, value, group = NULL, highlight = NULL, colors = NULL) {
  pal <- c(positive = yting_palette("diverging")[[5]], negative = yting_palette("diverging")[[1]],
           zero = yting_palette("grey")[[3]])
  sign <- ifelse(value > 0, "positive", ifelse(value < 0, "negative", "zero"))
  use <- intersect(names(pal), names(colors))
  pal[use] <- colors[use]
  out <- unname(pal[sign])
  out[item %in% highlight] <- yting_palette("accent")[["focus"]]
  if (!is.null(group)) {
    use <- group %in% names(colors)
    out[use] <- colors[group[use]]
  }
  use <- item %in% names(colors)
  out[use] <- colors[item[use]]
  out
}

.ps_pbar_draw_dumbbell <- function(data, item, value, group, colors, highlight,
                                plot_theme, xlab, title = NULL, groups = NULL, item_order = NULL) {
  lv <- if (is.null(groups)) unique(as.character(data[[group]])) else as.character(groups)
  lv <- lv[!is.na(lv)]
  if (length(lv) != 2L) stop("display = 'dumbbell' requires exactly two groups", call. = FALSE)
  d <- data
  d$.ps_item <- as.character(d[[item]])
  d$.ps_value <- d[[value]]
  d$.ps_group <- factor(d[[group]], levels = lv)
  d <- d[is.finite(d$.ps_value) & !is.na(d$.ps_item), , drop = FALSE]
  a <- d[d$.ps_group == lv[1], , drop = FALSE]
  b <- d[d$.ps_group == lv[2], , drop = FALSE]
  j <- match(as.character(a$.ps_item), as.character(b$.ps_item))
  seg <- data.frame(.ps_item = a$.ps_item, .ps_from = a$.ps_value,
                     .ps_to = b$.ps_value[j])
  ord <- item_order
  if (is.null(ord)) {
    ord <- as.character(seg$.ps_item)[order(-abs(seg$.ps_to - seg$.ps_from),
                                           as.character(seg$.ps_item), na.last = TRUE)]
  }
  ord <- c(ord, sort(setdiff(d$.ps_item, ord)))
  d$.ps_item <- factor(d$.ps_item, levels = rev(ord))
  seg$.ps_item <- factor(seg$.ps_item, levels = rev(ord))
  d$.ps_color <- .ps_pbar_bar_colors(as.character(d$.ps_item), d$.ps_value,
                                   as.character(d$.ps_group), highlight, colors)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .ps_value, y = .ps_item)) +
    ggplot2::geom_segment(data = seg,
                         ggplot2::aes(x = .ps_from, xend = .ps_to, yend = .ps_item),
                         color = yting_palette("grey")[[4]], linewidth = 0.4, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(color = .ps_color, shape = .ps_group), size = 1.8) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_shape_manual(values = setNames(c(16, 17), lv), name = NULL) +
    ggplot2::scale_x_continuous(labels = .ps_ph_format_number) +
    ggplot2::guides(shape = ggplot2::guide_legend(
      nrow = .ps_ph_legend_rows(lv[1L], lv[2L]), byrow = TRUE, title = NULL)) +
    ggplot2::labs(x = xlab, y = NULL, title = title) +
    plot_theme
  if (nrow(d)) p <- p + ggplot2::scale_y_discrete(
    expand = ggplot2::expansion(add = c(0.6, 1.5)), labels = .ps_ph_pathway_labels
  )
  p
}

.ps_pbar_attach_bar_data <- function(p, data) {
  shown <- p$data
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$data, "waiver")) p$layers[[i]]$data <- shown
  }
  p$data <- data
  p
}

##################################################
############## Pathway correlations ##############
##################################################

#' Display pathway pair correlations
#'
#' Supply sample-by-pathway observations to compute correlations or a
#' previously computed pair correlation matrix to display its values.
#' Undefined correlations remain missing.
#' @param proportion_matrix Optional sample-by-pathway matrix.
#' @param method Correlation method for sample input.
#' @param pair_display Use "ecdf" for absolute correlations or "matrix" for signed correlations.
#' @param pair_matrix Named symmetric matrix of previously computed correlations.
#' @param pair_use Missing-value rule for sample input.
#' @param pair_pathways Optional pathway names to display.
#' @param pair_min_n Minimum finite sample count for sample input.
#' @param heatmap_colors Optional matrix colors.
#' @param plot_theme Theme applied to the plot.
#' @return A list with plot, pair_correlation_matrix, pair_data, pair_input,
#'   pair_filter and pair_summary.
#' @export
#' @examples
#' values <- cbind(A = c(1, 2, 3, 4), B = c(4, 1, 2, 3), C = c(4, 3, 2, 1))
#' result <- ps_pathway_corr_plot(values, pair_display = "matrix")
#' result$plot
ps_pathway_corr_plot <- function(proportion_matrix, method = "pearson",
                           pair_display = c("ecdf", "matrix"), pair_matrix = NULL,
                           pair_use = c("pairwise.complete.obs", "complete.obs"),
                           pair_pathways = NULL, pair_min_n = 3L,
                           heatmap_colors = NULL, plot_theme = theme_yting()) {
  if (!is.null(pair_matrix) && !missing(proportion_matrix))
    stop("Supply either proportion_matrix or pair_matrix, not both.", call. = FALSE)
  if (is.null(pair_matrix) && missing(proportion_matrix))
    stop("Pair mode requires a sample matrix or a saved pair_matrix.", call. = FALSE)
  input <- .ps_pcor_correlation_input(
    if (is.null(pair_matrix)) proportion_matrix else NULL, pair_matrix,
    pair_pathways, method, match.arg(pair_use, c("pairwise.complete.obs", "complete.obs")), pair_min_n
  )
  values <- .ps_pcor_pathway_correlations(input, pair_min_n)
  mat <- values$matrix
  pairs <- values$pairs
  display <- match.arg(pair_display)
  plot <- .ps_pcor_draw_pathway_corr(mat, pairs, display, heatmap_colors, plot_theme)
  list(plot = plot, pair_correlation_matrix = mat, pair_data = pairs,
         pair_input = input[c("source", "n_samples", "sample_ids", "sample_indices", "original_dim",
                               "original_pathways", "method", "use", "min_n_applied")],
         pair_filter = list(pathways = input$filter, min_pair_n = pair_min_n,
                              pairs_excluded_from_ecdf = pairs[!is.finite(pairs$r), , drop = FALSE],
                              diagonal_excluded_from_ecdf = TRUE, mirrored_pairs_excluded_from_ecdf = TRUE),
         pair_summary = list(n_pathways = ncol(mat), n_unique_pairs = nrow(pairs),
                               n_finite_pairs = sum(is.finite(pairs$r)),
                               symmetric = isTRUE(all.equal(mat, t(mat), check.attributes = FALSE)),
                               display = display, estimation_target = "pathway_by_pathway_correlation"))
}

.ps_pcor_correlation_input <- function(x, pair_matrix, pathways, method, use, min_n) {
  provided <- !is.null(pair_matrix)
  input <- if (provided) pair_matrix else x
  if (!is.matrix(input) || !is.numeric(input))
    stop("pair input must be a numeric matrix", call. = FALSE)
  ids <- colnames(input)
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("pair input must have unique, non-missing pathway column names", call. = FALSE)
  }
  if (!is.null(pathways) && (!is.character(pathways) || anyNA(pathways) ||
                            anyDuplicated(pathways) || !all(pathways %in% ids))) {
    stop("pair_pathways must be unique pathway names present in the input", call. = FALSE)
  }
  selected <- if (is.null(pathways)) ids else pathways
  if (!is.numeric(min_n) || length(min_n) != 1L || !is.finite(min_n) ||
      min_n < 2 || min_n != floor(min_n)) stop("pair_min_n must be an integer of at least two", call. = FALSE)
  filter <- data.frame(pathway = ids, kept = ids %in% selected,
                        reason = ifelse(ids %in% selected, "retained", "not_selected"),
                        n_finite = rep(NA_integer_, length(ids)), stringsAsFactors = FALSE)
  if (provided) {
    if (nrow(input) != ncol(input) || !identical(rownames(input), ids)) {
      stop("pair_matrix must be square with identical row and column pathway names", call. = FALSE)
    }
    if (any(is.infinite(input)) || any(abs(input[is.finite(input)]) > 1)) {
      stop("pair_matrix values must be correlations between -1 and 1 or NA", call. = FALSE)
    }
    if (!isTRUE(all.equal(input, t(input), tolerance = 1e-10, check.attributes = FALSE))) {
      stop("pair_matrix must be symmetric, including its missing-value pattern", call. = FALSE)
    }
    diagonal <- diag(input)
    if (any(is.finite(diagonal) & abs(diagonal - 1) > 1e-10))
      stop("pair_matrix diagonal must be one or NA", call. = FALSE)
    input <- input[selected, selected, drop = FALSE]
    return(list(matrix = input, filter = filter, source = "provided_matrix",
                  n_samples = NA_integer_, sample_ids = NULL, sample_indices = NULL,
                  original_dim = dim(pair_matrix), original_pathways = ids,
                  method = NA_character_, use = NA_character_, min_n_applied = FALSE))
  }
  method <- match.arg(method, c("pearson", "spearman", "kendall"))
  d <- input[, selected, drop = FALSE]
  d[!is.finite(d)] <- NA_real_
  samples <- seq_len(nrow(d))
  if (use == "complete.obs" && ncol(d)) {
    samples <- which(stats::complete.cases(d))
    d <- d[samples, , drop = FALSE]
  }
  n <- colSums(is.finite(d))
  variable <- vapply(seq_len(ncol(d)), function(j) {
    vals <- d[, j][is.finite(d[, j])]
    length(vals) >= 2L && length(unique(vals)) > 1L
  }, logical(1))
  keep <- n >= min_n & variable
  idx <- match(selected, filter$pathway)
  filter$n_finite[idx] <- as.integer(n)
  filter$kept[idx] <- keep
  filter$reason[idx] <- ifelse(n < min_n, "insufficient_finite_samples",
                               ifelse(!variable, "constant_pathway", "retained"))
  d <- d[, keep, drop = FALSE]
  list(data = d, filter = filter, source = "sample_pathway_matrix",
         n_samples = nrow(d), sample_ids = rownames(input)[samples], sample_indices = samples,
         original_dim = dim(input), original_pathways = ids,
         method = method, use = use, min_n_applied = TRUE)
}

.ps_pcor_pathway_correlations <- function(input, min_n) {
  provided <- input$source == "provided_matrix"
  if (provided) {
    mat <- input$matrix
  } else {
    x <- input$data
    complete <- colSums(is.na(x)) == 0L
    if (ncol(x) >= 2L && all(complete)) {
      mat <- stats::cor(x, method = input$method)
    } else {
      mat <- diag(1, ncol(x))
      if (sum(complete) >= 2L) {
        mat[complete, complete] <- stats::cor(x[, complete, drop = FALSE], method = input$method)
      }
    }
    dimnames(mat) <- list(colnames(x), colnames(x))
  }

  ij <- which(upper.tri(mat), arr.ind = TRUE)
  n <- rep(if (provided) NA_integer_ else nrow(x), nrow(ij))
  status <- rep(if (provided) "provided" else "computed", nrow(ij))

  # Incomplete pairs need their own sample set, ranks and constant check.
  if (!provided && !all(complete)) {
    for (k in which(!complete[ij[, 1]] | !complete[ij[, 2]])) {
      i <- ij[k, 1]
      j <- ij[k, 2]
      keep <- !is.na(x[, i]) & !is.na(x[, j])
      a <- x[keep, i]
      b <- x[keep, j]
      n[k] <- length(a)
      value <- NA_real_
      if (n[k] < min_n) {
        status[k] <- "insufficient_pair_samples"
      } else if (length(unique(a)) < 2L || length(unique(b)) < 2L) {
        status[k] <- "constant_within_pair"
      } else {
        value <- stats::cor(a, b, method = input$method)
      }
      mat[i, j] <- mat[j, i] <- value
    }
  }
  r <- as.numeric(mat[ij])
  status[!is.finite(r) & status == "computed"] <- "undefined_correlation"
  status[!is.finite(r) & status == "provided"] <- "nonfinite_provided_correlation"
  ids <- as.character(colnames(mat))
  pairs <- data.frame(
    pathway1 = ids[ij[, 1]], pathway2 = ids[ij[, 2]],
    r = r, abs_r = abs(r), n_complete = n, status = status,
    stringsAsFactors = FALSE
  )
  list(matrix = mat, pairs = pairs)
}

.ps_pcor_draw_pathway_corr <- function(mat, pairs, display, colors, plot_theme) {
  finite <- pairs[is.finite(pairs$r), , drop = FALSE]
  if (display == "ecdf") {
    curve <- data.frame(abs_r = sort(unique(c(0, finite$abs_r, 1))))
    curve$cumulative <- if (nrow(finite)) stats::ecdf(finite$abs_r)(curve$abs_r) else NA_real_
    p <- ggplot2::ggplot(finite, ggplot2::aes(x = abs_r)) +
      ggplot2::geom_step(data = curve, ggplot2::aes(y = cumulative), linewidth = 0.4,
                         color = yting_palette("accent")[["method"]]) +
      ggplot2::scale_x_continuous(limits = c(0, 1)) +
      ggplot2::scale_y_continuous(limits = c(0, 1)) +
      ggplot2::labs(x = "Absolute correlation between pathways", y = "Cumulative fraction") + plot_theme
    if (!nrow(finite)) {
      p <- ggplot2::ggplot(finite, ggplot2::aes(x = abs_r)) +
        ggplot2::annotate("text", x = 0.5, y = 0.5, label = "No finite pathway-pair correlations", size = 2.1,
                           color = "#333333") +
        ggplot2::scale_x_continuous(limits = c(0, 1)) +
        ggplot2::scale_y_continuous(limits = c(0, 1)) +
        ggplot2::labs(x = "Absolute correlation between pathways", y = "Cumulative fraction") + plot_theme
    }
    return(p)
  }
  ids <- as.character(colnames(mat))
  cells <- expand.grid(pathway1 = ids, pathway2 = ids, stringsAsFactors = FALSE)
  cells$r <- as.vector(mat)
  cells$pathway1 <- factor(cells$pathway1, levels = ids)
  cells$pathway2 <- factor(cells$pathway2, levels = rev(ids))
  p <- ggplot2::ggplot(cells, ggplot2::aes(x = pathway1, y = pathway2, fill = r)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradientn(colors = if (is.null(colors)) yting_palette("diverging") else colors,
                                   limits = c(-1, 1), na.value = yting_palette("grey")[[5]], name = "Correlation", labels = .ps_ph_format_number) +
    ggplot2::labs(x = NULL, y = NULL) + plot_theme +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  if (length(ids)) {
    labels <- .ps_ph_pathway_labels(ids)
    p <- p + ggplot2::scale_x_discrete(labels = labels) +
      ggplot2::scale_y_discrete(labels = labels)
    if (any(grepl("\n", labels, fixed = TRUE))) {
      p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = .5))
    }
  } else {
    p <- p + ggplot2::labs(caption = "No pathways available")
  }
  p
}

##################################################################
############## Differences from the reference group ##############
##################################################################

#' Delta-vs-control box / violin facets
#'
#' For each kept pathway, subtracts the control-group mean and plots the
#' resulting deltas as a boxplot or violin plot faceted by pathway.
#' To plot Share differences, the function first expresses each coefficient
#' as a percentage of the total Known Activity in its unit.
#' Pathways are either user-supplied or auto-picked by `sum(|delta|)`.
#'
#' @param result A unified `psobj` or a saved result list with
#'   `raw_activity_matrix`, `closed_allocation_proportion_matrix`, or the
#'   legacy `proportion_matrix`.
#' @param meta Sample metadata data frame.
#' @param group.by Grouping column in `meta`.
#' @param reference.group Required single reference level. All other groups are
#'   shown separately, each minus this reference; groups are never pooled.
#' @param ... No additional arguments are used.
#' @param use Raw fitted Activity on the analysis units (`"raw_activity"`) is the default. `use = "proportion"` selects Share, the percentage of the total raw Activity of all Known pathways in that unit. The denominator is computed before pathway selection.
#' @param within_known For a saved result list with `use = "proportion"`, the
#'   default `TRUE` selects Share from raw coefficients. `FALSE` uses the saved
#'   closed allocation in percentage units or the legacy `proportion_matrix`
#'   in its original units. Zero-input samples have missing closed allocation
#'   differences. Unified objects always use the full Known
#'   denominator for `use = "proportion"`.
#' @param pathways Optional character vector of pathway names to keep.
#' @param top_n If `pathways` is `NULL`, keep top-N by sum of `|delta|`.
#'   Defaults to `25`.
#' @param drop_unknown Logical. Keep only Known components for unified input,
#'   or drop Unknown, Other, and Noise for a saved result list. Defaults to `TRUE`.
#'   Unified Share contains only Known components.
#' @param order_groups Optional complete display order of the observed groups,
#'   including the reference. Must contain each observed group exactly once.
#' @param plot_type `"boxplot"` (default) or `"violin"`.
#' @param point_alpha Jittered-point alpha. Defaults to `0.5`.
#' @param group_colors Optional named colors for groups.
#' @param plot_theme A ggplot theme. Defaults to `theme_yting()`.
#' @param display `"distribution"` (default) shows the boxplot or violin selected
#'   by `plot_type`. `"ledger"` displays the group-mean deltas as
#'   horizontal bars; it adds no tests or uncertainty intervals.
#' @param highlight Optional pathway names to show in the focus color in a ledger.
#' @param n_top Optional ledger display limit, ranked by the maximum absolute
#'   group-mean delta per pathway. `top_n` still controls the original pathway
#'   selection and all returned tables.
#' @param show_points Logical. In a ledger, overlay the existing sample deltas
#'   using `point_alpha`. Defaults to `FALSE` in the ledger.
#' @param show_control Logical. Include the control group in ledger displays.
#'   Defaults to `FALSE`; all groups remain in the returned `data` and `raw`
#'   tables.
#' @return Invisibly, a list with `plot`, `data` (per-group stats), `raw`
#'   (long table), and `contrast`. For unified inputs, the standard error uses
#'   the number of non-missing deltas for each pathway and group.
#'   The contrast records `group.by`, `reference.group`, and
#'   `comparison.levels`. It also records the comparison levels and reference
#'   as `group.1` and `group.2`, respectively.
#' @examples
#' \dontrun{
#' x <- ps_diff_plot(res, meta, group.by = "group", reference.group = "Ctrl")
#' print(x$plot)
#' }
#' @noRd
ps_diff_plot <- function(
  result,
  meta,
  use = c("raw_activity", "proportion"),
  within_known = TRUE,
  pathways = NULL,
  top_n = 25,
  drop_unknown = TRUE,
  order_groups = NULL,
  plot_type = c("boxplot", "violin"),
  point_alpha = 0.5,
  plot_theme = theme_yting(),
  display = c("distribution", "ledger"),
  highlight = NULL,
  n_top = NULL,
  show_points = FALSE,
  show_control = FALSE,
  ..., group.by = NULL, reference.group = NULL, group_colors = NULL
) {
  .ps_fap_check_extra_options(list(...), character(), "ps_diff_plot")
  if (!.ps_cg_is_label(group.by) || !.ps_cg_is_label(reference.group)) {
    stop("ps_diff_plot requires group.by and one reference.group; all other groups are shown separately, without pooling.", call. = FALSE)
  }
  contrast <- list(group.by = group.by, group.1 = "all_others",
                   group.2 = reference.group)
  group <- group.by
  control_label <- reference.group
  display <- match.arg(display)
  if (!is.data.frame(meta)) {
    stop("meta must be a sample metadata data frame.", call. = FALSE)
  }
  use <- match.arg(use)
  unified <- inherits(result, "psobj")
  saved_closed <- !unified && use == "proportion" && !within_known &&
    !is.null(result[["closed_allocation_proportion_matrix"]])
  mat <- if (unified) {
    if (use == "proportion") ps_known_coefficient_share(result) else result$analysis_activity
  } else {
    if (use == "proportion" && !within_known)
      .ps_pcom_saved_proportions(result) else result$raw_activity_matrix
  }
  if (is.null(mat)) {
    if (!unified && use == "proportion" && within_known)
      stop("Share requires saved raw_activity_matrix coefficients. Set within_known = FALSE to use the saved allocation proportions directly.", call. = FALSE)
    stop("result has no ", use, " matrix", call. = FALSE)
  }

  ids <- rownames(mat)
  .ps_gb_check_ids(ids, "Matrix sample IDs")
  if (.row_names_info(meta) < 0L) {
    stop("Supply sample IDs as row names in meta.", call. = FALSE)
  }
  .ps_gb_check_ids(rownames(meta), "Metadata sample IDs")
  rows <- match(ids, rownames(meta))
  if (anyNA(rows)) {
    stop("Missing sample IDs in meta: ", paste(ids[is.na(rows)], collapse = ", "), ".",
         call. = FALSE)
  }
  if (anyDuplicated(names(meta))) {
    stop("Use unique column names in meta.", call. = FALSE)
  }
  if (is.null(colnames(mat))) {
    cn <- names(result$gene_sets_combined)
    if (!is.null(cn) && ncol(mat) == length(cn)) colnames(mat) <- cn
  }
  if (saved_closed) mat[!.ps_pcom_allocation_estimable(mat), ] <- NA_real_

  if (!unified && use == "proportion" && within_known) {
    roles <- .ps_cr_saved_component_roles(result, colnames(mat))
    mat <- .ps_ks_compute_known_share(as.matrix(mat), names(roles)[roles == "known"])$share_percent
  }
  meta2 <- meta[rows, , drop = FALSE]
  if (!group %in% colnames(meta2)) {
    stop("group column not found in meta: '", group,
         "'. Available: ", paste(colnames(meta2), collapse = ", "), call. = FALSE)
  }
  grp <- meta2[[group]]
  if (!is.atomic(grp) || !is.null(dim(grp))) {
    stop("The group column must contain one label per sample.", call. = FALSE)
  }
  selection <- .ps_cg_validate_contrast(group, contrast$group.1, control_label,
                                      labels = grp, multiple = TRUE)
  contrast$group.1 <- selection$group.1
  contrast$reference.group <- control_label
  contrast$comparison.levels <- selection$group.1
  selected <- !is.na(grp) & as.character(grp) %in% c(control_label, contrast$group.1)
  meta2 <- meta2[selected, , drop = FALSE]
  mat <- mat[selected, , drop = FALSE]
  grp <- grp[selected]
  avail <- unique(stats::na.omit(as.character(grp)))
  if (!control_label %in% avail) {
    stop("control_label '", control_label, "' not in meta[['", group, "']]. ",
         "Available: ", paste(avail, collapse = ", "), call. = FALSE)
  }
  if (is.null(order_groups)) order_groups <- c(control_label, contrast$group.1)
  if (!is.character(order_groups) || anyNA(order_groups) ||
      anyDuplicated(order_groups) || !setequal(order_groups, avail)) {
    stop("order_groups must contain every observed group, including reference.group, exactly once; groups cannot be omitted or pooled.",
         call. = FALSE)
  }
  grp <- factor(grp, levels = order_groups)

  keep_cols <- colnames(mat)
  if (drop_unknown) {
    keep_cols <- if (unified) {
      roles <- .ps_ph_roles_for_matrix(result, keep_cols)
      keep_cols[roles == "known"]
    } else if (use == "raw_activity") {
      roles <- .ps_cr_saved_component_roles(result, keep_cols)
      known <- keep_cols[roles == "known"]
      if (identical(attr(roles, "source"), "column_name_roles_background_excluded"))
        known <- known[!grepl("^Other", known)]
      known
    } else if (within_known) {
      keep_cols
    } else {
      setdiff(keep_cols, grep("^(Unknown|Other|Noise)", keep_cols, value = TRUE))
    }
  }
  mat_k <- mat[, keep_cols, drop = FALSE]


  ctrl <- rownames(meta2)[meta2[[group]] == control_label]
  mu_ctrl <- colMeans(mat_k[ctrl, , drop = FALSE], na.rm = TRUE)
  Delta <- sweep(mat_k, 2, mu_ctrl, "-")

  if (!is.null(pathways)) {
    keep <- intersect(colnames(Delta), pathways)
    if (length(keep) == 0)
      stop("none of the specified pathways found in matrix colnames", call. = FALSE)
    Delta <- Delta[, keep, drop = FALSE]
  } else {
    score <- colSums(abs(Delta), na.rm = TRUE)
    keep <- names(sort(score, decreasing = TRUE))[seq_len(min(top_n, length(score)))]
    Delta <- Delta[, keep, drop = FALSE]
  }

  dlong <- .ps_pcom_long(Delta, "Delta") |>
    tibble::add_column(Group = rep(grp, each = ncol(Delta)), .after = "Sample")
  stat <- dlong |>
    dplyr::group_by(Group, Pathway) |>
    dplyr::summarise(mu = mean(Delta, na.rm = TRUE),
                     se = sd(Delta, na.rm = TRUE) /
                       sqrt(if (unified || saved_closed) sum(!is.na(Delta)) else dplyr::n()),
                     .groups = "drop")

  plot_type <- match.arg(plot_type)

  p <- ggplot2::ggplot(dlong, ggplot2::aes(x = Group, y = Delta, fill = Group))

  if (plot_type == "boxplot") {
    p <- p + ggplot2::geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.7)
  } else {
    p <- p + ggplot2::geom_violin(trim = FALSE, scale = "width", alpha = 0.7)
  }

  if (point_alpha > 0) {
    p <- p + ggplot2::geom_point(
      position = ggplot2::position_jitter(width = 0.12, height = 0, seed = 1),
      size = 0.9,
      alpha = point_alpha,
      colour = "#333333"
    )
  }

  unit <- if (use == "raw_activity") "Activity difference" else
    if (unified || within_known) "\u0394Share (pp)" else
      if (saved_closed) "Closed allocation difference (pp)" else "Saved proportion difference"
  p <- p +
    ggplot2::scale_fill_manual(values = if (is.null(group_colors))
      setNames(rep(unname(yting_palette("accent")), length.out = length(order_groups)), order_groups)
      else group_colors) +
    ggplot2::facet_wrap(~Pathway, scales = "free_y",
      labeller = ggplot2::as_labeller(.ps_ph_short_component_names)) +
    ggplot2::scale_y_continuous(labels = .ps_ph_format_number) +
    ggplot2::labs(title = paste("Difference from", control_label, "mean"),
      x = NULL, y = unit, fill = NULL) +
    plot_theme

  if (display == "ledger") {
    unit <- paste("Mean", unit)
    shown <- if (show_control) stat else stat[as.character(stat$Group) != control_label, , drop = FALSE]
    p <- .ps_pbar_draw_summary_bars(shown, "Pathway", "mu", group = "Group", n_top = n_top,
                           highlight = highlight, colors = group_colors,
                           plot_theme = plot_theme, xlab = unit,
                           title = paste("Delta vs", control_label))
    if (show_points && point_alpha > 0) {
      pts <- dlong[dlong$Pathway %in% as.character(p$data$.ps_item), , drop = FALSE]
      if (!show_control) pts <- pts[as.character(pts$Group) != control_label, , drop = FALSE]
      pts$.ps_item <- factor(pts$Pathway, levels = levels(p$data$.ps_item))
      pts$.ps_group <- pts$Group
      p <- p + ggplot2::geom_point(data = pts,
                                   ggplot2::aes(x = Delta, y = .ps_item),
                                   inherit.aes = FALSE, size = 0.7, alpha = point_alpha,
                                   color = yting_palette("grey")[[2]],
                                   position = ggplot2::position_jitter(width = 0, height = 0.1, seed = 1))
    }
  }
  p <- p + ggplot2::labs(subtitle = if (use == "raw_activity") "Raw fitted Activity" else
    if (unified || within_known) "Share of total Known Activity" else
      if (saved_closed) "Saved closed allocation" else "Saved proportions")
  attr(p, "ps_contrast") <- paste0(paste(contrast$group.1, collapse = ", "), " - ", control_label)
  invisible(list(plot = p, data = stat, raw = dlong, contrast = contrast))
}
