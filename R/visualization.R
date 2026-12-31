##############################################
############## Program overview ##############
##############################################

#' Plot pathway composition or retained Unknown modules
#'
#' @param psobj A `psobj`.
#' @param metadata Metadata aligned to the displayed units.
#' @param group.by Name of the metadata column used for grouping or as the trait.
#' @param type `"composition"` (default), `"unknown"`, or `"phenotype"`.
#'   The phenotype view calls [ps_phenotype_plot()] for pathway associations
#'   with a trait.
#' @param phenotype_type,measure Arguments for the phenotype view.
#'   See [ps_phenotype_plot()] for the three measures.
#' @param palette Optional named or positional colors, or a catalog selector
#'   (`"color1"` through `"color10"`). A NULL uses the native view palette.
#' @param output Return the plot, the complete source table, or both.
#' @param ... Named controls. Composition supports `top_n` and `title`;
#'   Unknown supports `title`. Both stacked views accept `stack_base_height` in
#'   inches (default 3.9). The recommended export height is 75% of this value.
#'   Use the plot attributes `ps_recommended_width_in` and `ps_recommended_height_in`
#'   for export. Phenotype controls are documented in
#'   [ps_phenotype_plot()].
#' @details Composition bars rescale Known pathways and retained Unknown modules together to 100%.
#' Background and unallocated input are excluded from this denominator. The Unknown
#' view instead reports the allocation to each retained Unknown module as a percentage
#' of total input.
#' @return A plot, table, or `list(plot, table)` according to `output`.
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
#'   p <- ps_overview_plot(fit, metadata, group.by = "group", type = "composition")
#'   if (capabilities("cairo")) {
#'     file <- tempfile(fileext = ".pdf")
#'     ggplot2::ggsave(file, p, device = grDevices::cairo_pdf)
#'     unlink(file)
#'   }
#' }
ps_overview_plot <- function(psobj, metadata = NULL, group.by = NULL,
                             type = c("composition", "unknown", "phenotype"),
                             phenotype_type = NULL,
                             measure = c("activity", "known_share", "all_share"),
                             palette = NULL,
                             output = c("plot", "table", "both"), ...) {
  type <- match.arg(type)
  measure_supplied <- !missing(measure)
  measure <- if (measure_supplied) .ps_ks_plot_measure(measure) else "activity"
  if (type == "phenotype") {
    return(ps_phenotype_plot(psobj, metadata, group.by, phenotype_type,
                             measure, palette, match.arg(output), ...))
  }
  if (!inherits(psobj, "psobj")) stop("psobj must be a PathwaySpectra object.")
  dots <- .ps_fap_check_extra_options(
    list(...),
    c("title", "top_n", "stack_base_height", "method", "use_fdr", "p_threshold",
      "show_nonsignificant"),
    "ps_overview_plot"
  )
  output <- match.arg(output)
  unused <- c(if (measure_supplied) "measure",
              if (!is.null(phenotype_type)) "phenotype_type",
              intersect(names(dots), c("method", "use_fdr", "p_threshold",
                                       "show_nonsignificant")),
              if (type == "unknown" && "top_n" %in% names(dots)) "top_n")
  if (length(unused)) {
    stop("Unused parameter(s) for type='", type, "': ",
         paste(unused, collapse = ", "), ".", call. = FALSE)
  }
  view <- .ps_po_prepare_overview_data(psobj, psobj$share, metadata, group.by,
                             "ps_overview_plot", analysis = FALSE)
  matrix <- view$matrix
  meta <- view$meta
  known <- names(view$roles)[view$roles == "known"]
  unknown <- view$hidden_components$unknown

  if (type == "composition") {
    if (!length(known)) stop("No Known components are available to plot.", call. = FALSE)
    top_n <- dots$top_n %||% min(20L, length(known))
    if (!.ps_u_is_positive_integer(top_n)) {
      stop("top_n must be one positive whole number when supplied.",
           call. = FALSE)
    }
    top_n <- min(as.integer(top_n), length(known))
    known_mean <- colMeans(matrix[, known, drop = FALSE], na.rm = TRUE)
    top_known <- names(sort(known_mean, decreasing = TRUE, na.last = TRUE))[seq_len(top_n)]
    other_known <- setdiff(known, top_known)
    display <- matrix[, top_known, drop = FALSE]
    missing_known <- top_known[vapply(top_known, function(id) {
      all(is.na(display[, id]))
    }, logical(1))]
    pools <- .ps_pcom_pool_labels(c("Other_known_pathways", "Unknown_total"), known)
    members <- setNames(list(other_known, unknown), pools)
    members <- members[lengths(members) > 0L]
    if (length(members)) {
      totals <- lapply(members, \(ids) rowSums(matrix[, ids, drop = FALSE], na.rm = TRUE))
      display <- cbind(display, do.call(cbind, totals))
    }
    plot_components <- setdiff(colnames(display), missing_known)
    denom <- rowSums(display[, plot_components, drop = FALSE])
    has_total <- is.finite(denom) & denom > 0
    display[has_total, ] <- sweep(display[has_total, , drop = FALSE], 1,
                                  denom[has_total], "/") * 100
    display[!has_total, ] <- NA_real_
    tab <- .ps_ph_group_summary(display, meta, group.by)
    tab$component <- factor(tab$feature, levels = colnames(display))
    plot_data <- tab[tab$feature %in% plot_components, , drop = FALSE]
    plot_data$component <- factor(plot_data$feature, levels = plot_components)
    reserved <- setNames(c("#C7CBD1", "#7C7D82"), pools)
    displayed_known <- intersect(top_known, plot_components)
    default <- rep_len(.ps_known_colors, length(displayed_known))
    known_pal <- .ps_ph_palette_for(displayed_known, palette,
                                    default = stats::setNames(default, displayed_known))
    reserved_levels <- intersect(names(reserved), plot_components)
    reserved_pal <- reserved[reserved_levels]
    if (!is.null(palette) && !.ps_ph_is_catalog_palette(palette) &&
        !is.null(names(palette)) && all(nzchar(names(palette)))) {
      custom_reserved <- intersect(reserved_levels, names(palette))
      if (length(custom_reserved)) reserved_pal[custom_reserved] <-
        palette[custom_reserved]
    }
    pal <- c(known_pal, reserved_pal)[plot_components]
    legend_labels <- .ps_ph_short_component_names(plot_components)
    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$group, y = mean, fill = component)) +
      ggplot2::geom_col(width = .50, colour = "white", linewidth = .18) +
      ggplot2::scale_fill_manual(
        values = pal, labels = legend_labels, drop = FALSE
      ) +
      ggplot2::scale_y_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
      ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = .65)) +
      ggplot2::coord_cartesian(ylim = c(0, 100)) +
      ggplot2::labs(
        x = NULL, y = "Allocation within Known programs\nand Unknown modules (%)", fill = NULL,
        title = dots$title %||% "Program composition"
      ) + .ps_ph_plot_theme()
    if (!length(plot_components)) {
      p <- p + ggplot2::geom_blank(
        data = data.frame(group = unique(tab$group)),
        mapping = ggplot2::aes(x = .data$group, y = 0),
        inherit.aes = FALSE
      )
    }
    if (length(plot_components) > 12L) {
      p <- p + ggplot2::theme(legend.text = ggplot2::element_text(size = 5.2))
    }
  } else if (type == "unknown") {
    if (!length(unknown)) {
      stop(
        "No retained Unknown modules were found among highly variable genes. ",
        "Modules identified from the full expression matrix and non-core genes count as Background.",
        call. = FALSE
      )
    }
    display <- matrix[, unknown, drop = FALSE]
    tab <- .ps_ph_group_summary(display, meta, group.by)
    tab$role <- "unknown"
    tab$n_hvg <- as.integer(psobj$fit$parameters$n_hvg)
    tab$component <- factor(tab$feature, levels = unknown)
    pal <- .ps_ph_palette_for(unknown, palette, default = .ps_pr_unknown_colors(unknown))
    p <- ggplot2::ggplot(tab, ggplot2::aes(x = .data$group, y = mean, fill = component)) +
      ggplot2::geom_col(width = .50, colour = "white", linewidth = .18) +
      ggplot2::scale_fill_manual(values = pal, labels = .ps_ph_short_component_names(unknown)) +
      ggplot2::labs(
        x = NULL, y = "Allocation share of total input (%)", fill = NULL,
        title = dots$title %||% "Unknown modules"
      ) + .ps_ph_plot_theme()
  }
  base_height <- dots$stack_base_height %||% 3.9
  if (!is.numeric(base_height) || length(base_height) != 1L ||
      !is.finite(base_height) || base_height <= 0) {
    stop("stack_base_height must be one positive finite height in inches.", call. = FALSE)
  }
  if (output == "table") {
    return(tab)
  }
  p <- .ps_po_stack_layout(p, type, length(unique(tab$group)), base_height)
  attr(p, "ps_data") <- tab
  .ps_ph_return_plot(p, tab, output)
}

.ps_po_stack_layout <- function(p, type, groups, base_height) {
  recommended_height <- .75 * base_height
  width <- .625 * max(2L, groups)
  label_width <- max(0L, nchar(as.character(p$data$group), type = "width"), na.rm = TRUE)
  if (label_width > 10L) {
    recommended_height <- recommended_height + .06 * label_width
    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))
  }
  p$facet <- ggplot2::ggproto(NULL, .ps_stack_facet, panel_inches = width,
                             recommended_height = recommended_height)
  base_legend <- ggplot2::guide_legend(ncol = 1, byrow = FALSE,
    keywidth = grid::unit(2.2, "mm"), keyheight = grid::unit(2.2, "mm"))
  legend <- ggplot2::ggproto(NULL, base_legend, setup_params = function(self, params) {
    labels <- as.character(params$key$.label)
    lines <- lengths(strsplit(labels, "\n", fixed = TRUE))
    # The legend splits into two columns when the available height is too short.
    device <- grDevices::dev.size("in")[2L]
    content_height <- min(device, max(recommended_height, .75 * device))
    space_mm <- max(20, (content_height - .52) * 25.4)
    params$ncol <- if (sum(pmax(2.2, 2.2 * lines) + .5) > space_mm) 2L else 1L
    ggplot2::ggproto_parent(ggplot2::GuideLegend, self)$setup_params(params)
  })
  p <- p + ggplot2::guides(fill = legend) + ggplot2::theme(
    legend.position = "right", legend.direction = "vertical",
    legend.box = "vertical", legend.box.just = "left")
  attr(p, "ps_overview_stack") <- type
  attr(p, "ps_recommended_height_in") <- recommended_height
  # Query the actual font and guide widths on a private device. A PostScript
  # null device lacks system font metrics for Arial and non-Latin labels.
  previous <- as.integer(grDevices::dev.cur())
  file <- tempfile("ps-stack-width-", fileext = ".png")
  on.exit(unlink(file), add = TRUE)
  type <- if (.ps_qb_quartz()) {
    "quartz"
  } else if (capabilities("cairo")) {
    "cairo"
  } else {
    getOption("bitmapType")
  }
  grDevices::png(file, width = 7, height = recommended_height, units = "in",
                 res = 96, type = type)
  measure_device <- as.integer(grDevices::dev.cur())
  if (measure_device == previous || measure_device == 1L) {
    stop("Could not open a PNG device to measure the stacked plot.", call. = FALSE)
  }
  on.exit({
    if (measure_device %in% grDevices::dev.list()) grDevices::dev.off(measure_device)
    if (previous != 1L && previous %in% grDevices::dev.list()) {
      grDevices::dev.set(previous)
    }
  }, add = TRUE, after = FALSE)
  gt <- ggplot2::ggplotGrob(p)
  p$facet$outer_height <- grid::convertHeight(sum(gt$heights), "inches", valueOnly = TRUE)
  # Rotated CJK labels can be taller on the export device.
  wide <- nchar(as.character(p$data$group), type = "width") > nchar(as.character(p$data$group))
  if (label_width > 10L && any(wide, na.rm = TRUE)) {
    p$facet$outer_height <- p$facet$outer_height + .015 * label_width
  }
  attr(p, "ps_recommended_width_in") <- grid::convertWidth(sum(gt$widths),
    "inches", valueOnly = TRUE) + .06
  p
}

####################################################
############## Phenotype associations ##############
####################################################

#' Plot pathways associated with a phenotype
#'
#' @param psobj A `psobj`.
#' @param metadata Metadata aligned to the recorded analysis units.
#' @param group.by Name of the metadata column containing the trait.
#' @param phenotype_type Required, `"continuous"` or `"categorical"`.
#'   Categorical traits are evaluated one level against the rest.
#' @param measure Raw Activity (`"activity"`, default), the paper's Share
#'   (`"known_share"`, percentage of total Known Activity), or `"all_share"`
#'   (percentage of total Known and retained Unknown Activity), on the analysis
#'   units. Background and Unallocated are outside both Share measures.
#' @param palette Three diverging colors, optionally named `low`, `mid`
#'   and `high`. Discrete catalog selectors are unavailable.
#' @param output Return the plot, the complete source table, or both.
#' @param ... Named plot controls `top_n`, `method` (Pearson or Spearman),
#'   `use_fdr`, `p_threshold`, `show_nonsignificant`, and `title`. By default,
#'   the display includes all components and stars use raw p values. Set
#'   `use_fdr = TRUE` for BH q values. With `show_nonsignificant = FALSE`,
#'   the display keeps a component if any association has a P or q value
#'   below `p_threshold` (default 0.05) or is finite and descriptive only.
#'   All cells for retained components are shown. Use `top_n` to limit their number.
#' @details For two categorical levels the heatmap shows the second level versus the first.
#' Factor levels determine this order for a factor, and first appearance determines it
#' for character input. With three or more levels each column compares one level
#' with the others. The complete table retains every level. Stars indicate p values
#' below 0.05, 0.01, and 0.001, respectively, with BH adjustment when requested.
#' Undefined correlations remain missing, and an optional display cap applies to the
#' heatmap only.
#' @return A heatmap, a complete association table, or `list(plot, table)`.
#'   Eligible bulk or sample-level pseudobulk units receive p/q values.
#'   Associations are descriptive only if a sample, patient or donor ID is
#'   missing or repeated among units with a usable phenotype. See
#'   [ps_find_markers()] for recognized ID columns. For bulk profiles with
#'   only column labels, the table records
#'   `bulk_independence_assumed_from_input` as the basis for testing.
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
#'   p <- ps_phenotype_plot(fit, metadata, group.by = "group",
#'     phenotype_type = "categorical")
#'   if (capabilities("cairo")) {
#'     file <- tempfile(fileext = ".pdf")
#'     ggplot2::ggsave(file, p, device = grDevices::cairo_pdf)
#'     unlink(file)
#'   }
#' }
ps_phenotype_plot <- function(psobj, metadata = NULL, group.by = NULL,
                              phenotype_type = NULL,
                              measure = c("activity", "known_share", "all_share"),
                              palette = NULL,
                              output = c("plot", "table", "both"), ...) {
  if (!inherits(psobj, "psobj")) stop("psobj must be a PathwaySpectra object.")
  dots <- .ps_fap_check_extra_options(
    list(...),
    c("title", "top_n", "method", "use_fdr", "p_threshold",
      "show_nonsignificant"),
    "ps_phenotype_plot"
  )
  measure <- if (missing(measure)) "activity" else .ps_ks_plot_measure(measure)
  output <- match.arg(output)
  source_matrix <- .ps_ks_plot_values(psobj, measure)
  view <- .ps_po_prepare_overview_data(psobj, source_matrix, metadata, group.by,
                             "ps_phenotype_plot", analysis = TRUE)
  matrix <- view$matrix
  meta <- view$meta
  known <- names(view$roles)[view$roles == "known"]
  unknown <- view$hidden_components$unknown
  if (is.null(phenotype_type)) {
    stop(
      "phenotype_type must be 'continuous' or 'categorical'.",
      call. = FALSE
    )
  }
  phenotype_type <- match.arg(phenotype_type, c("continuous", "categorical"))
  method <- match.arg(dots$method %||% "pearson", c("pearson", "spearman"))
  use_fdr <- dots$use_fdr %||% FALSE
  p_threshold <- dots$p_threshold %||% 0.05
  show_nonsignificant <- dots$show_nonsignificant %||% TRUE
  top_n_explicit <- !is.null(dots$top_n)
  top_n <- dots$top_n
  if (top_n_explicit) {
    if (!.ps_u_is_positive_integer(top_n)) {
      stop("top_n must be one positive whole number when supplied.",
           call. = FALSE)
    }
    top_n <- as.integer(top_n)
  }
  if (!is.logical(use_fdr) || length(use_fdr) != 1L || is.na(use_fdr) ||
      !is.logical(show_nonsignificant) || length(show_nonsignificant) != 1L ||
      is.na(show_nonsignificant) || !is.numeric(p_threshold) ||
      length(p_threshold) != 1L || !is.finite(p_threshold) ||
      p_threshold <= 0 || p_threshold >= 1) {
    stop("Invalid phenotype heatmap controls in '...'.", call. = FALSE)
  }
  features <- c(known, unknown)
  if (!length(features)) stop("No estimable Known programs or Unknown modules.")
  matrix <- matrix[, features, drop = FALSE]
  phenotype <- meta[[group.by]]
  if (phenotype_type == "continuous" && !is.numeric(phenotype)) {
    stop("phenotype_type='continuous' requires a numeric metadata column.",
         call. = FALSE)
  }
  valid <- if (phenotype_type == "continuous") {
    is.finite(phenotype)
  } else {
    labels <- .ps_iu_as_id(phenotype)
    !is.na(labels) & nzchar(trimws(labels))
  }
  phenotype <- phenotype[valid]
  matrix <- matrix[valid, , drop = FALSE]
  independent <- .ps_ph_check_units(psobj, meta[valid, , drop = FALSE], metadata)
  if (!is.null(independent$detail) &&
      (startsWith(independent$reason, "repeated_") ||
       endsWith(independent$reason, "_maps_to_multiple_pairs"))) {
    message(independent$detail, " Associations are descriptive only.")
  }

  cohen_d <- function(x1, x0) {
    .ps_es_standardized_effect(x0, x1, FALSE, compute_interval = FALSE)$cohens_d
  }

  association_row <- function(feature, level, x, y, defined, testable,
                              n_level, n_other, effect = NA_real_) {
    status <- if (!defined) "not_evaluable" else if (testable) "estimable" else
      "descriptive_only"
    tst <- if (testable) suppressWarnings(stats::cor.test(
      x, y, method = method, exact = if (method == "spearman") FALSE else NULL
    )) else NULL
    data.frame(
      module = feature, phenotype_level = level,
      association = if (defined) suppressWarnings(stats::cor(x, y, method = method)) else NA_real_,
      cohens_d = effect, p_value = if (is.null(tst)) NA_real_ else tst$p.value,
      n_level = n_level, n_other = n_other, status = status,
      inference_reason = if (testable) independent$reason else if
        (!defined) "undefined_association" else if (!independent$eligible)
          independent$reason else "too_few_complete_units",
      stringsAsFactors = FALSE
    )
  }

  if (phenotype_type == "continuous") {
    rows <- lapply(features, function(feature) {
      ok <- is.finite(matrix[, feature])
      defined <- sum(ok) >= 2L && length(unique(phenotype[ok])) >= 2L &&
        length(unique(matrix[ok, feature])) >= 2L
      testable <- defined && independent$eligible && sum(ok) >= 3L
      association_row(feature, group.by, matrix[ok, feature], phenotype[ok],
                      defined, testable, sum(ok), NA_integer_)
    })
  } else {
    phenotype_levels <- if (is.factor(phenotype)) {
      levels(droplevels(phenotype))
    } else unique(as.character(phenotype))
    phenotype <- as.character(phenotype)
    if (length(phenotype_levels) < 2L) {
      stop("categorical phenotype needs at least two levels.", call. = FALSE)
    }
    rows <- unlist(lapply(features, function(feature) {
      lapply(phenotype_levels, function(level) {
        ok <- is.finite(matrix[, feature])
        binary <- as.numeric(phenotype == level)
        n_level <- sum(ok & binary == 1)
        n_other <- sum(ok & binary == 0)
        defined <- n_level >= 1L && n_other >= 1L &&
          length(unique(matrix[ok, feature])) >= 2L
        testable <- defined && independent$eligible &&
          n_level >= 3L && n_other >= 3L
        effect <- if (defined) cohen_d(
          matrix[ok & binary == 1, feature], matrix[ok & binary == 0, feature]
        ) else NA_real_
        association_row(feature, level, matrix[ok, feature], binary[ok], defined,
                        testable, n_level, n_other, effect)
      })
    }), recursive = FALSE)
  }
  tab <- do.call(rbind, rows)
  tab$q_value <- NA_real_
  estimable <- tab$status == "estimable" & is.finite(tab$p_value)
  tab$q_value[estimable] <- stats::p.adjust(tab$p_value[estimable], method = "BH")
  sig_value <- if (use_fdr) tab$q_value else tab$p_value
  tab$significance <- ifelse(
    tab$status != "estimable" | !is.finite(sig_value), "",
    ifelse(sig_value < .001, "***",
           ifelse(sig_value < .01, "**", ifelse(sig_value < .05, "*", "")))
  )
  tab$measure <- measure
  tab$method <- method
  tab$feature <- tab$module
  tab$multiple_testing <- if (!any(tab$status == "estimable")) "none" else
    if (use_fdr) "BH_FDR" else "raw_p"
  tab$display_label <- ifelse(
    is.finite(tab$association),
    paste0(formatC(tab$association, format = "f", digits = 2), tab$significance),
    "NE"
  )

  eligible <- tab[is.finite(tab$association), , drop = FALSE]
  if (!show_nonsignificant) {
    keep_sig <- if (use_fdr) eligible$q_value < p_threshold else
      eligible$p_value < p_threshold
    keep <- eligible$status == "descriptive_only" |
      (!is.na(keep_sig) & keep_sig)
    eligible <- eligible[keep, , drop = FALSE]
  }
  scores <- tapply(abs(eligible$association), eligible$module, max)
  ranked <- as.character(names(sort(scores, decreasing = TRUE)))
  if (show_nonsignificant) {
    # Keep all modules by default, including rows that are entirely NE. The
    # finite rows are ordered correlation-first and NE-only rows follow them.
    ranked <- c(ranked, setdiff(features, ranked))
  }
  selected <- if (top_n_explicit) utils::head(ranked, top_n) else ranked
  plot_tab <- tab[tab$module %in% selected, , drop = FALSE]

  heat_palette <- stats::setNames(yting_palette("diverging")[c(1L, 3L, 5L)], c("low", "mid", "high"))
  if (!is.null(palette)) {
    if (.ps_ph_is_catalog_palette(palette)) {
      stop("palette='color1'...'color10' is for discrete views; supply three diverging colors for phenotype heatmaps.",
           call. = FALSE)
    }
    if (!is.character(palette) || length(palette) < 3L || anyNA(palette)) {
      stop("phenotype heatmap palette must provide low, mid and high colors.",
           call. = FALSE)
    }
    if (!is.null(names(palette)) && all(c("low", "mid", "high") %in% names(palette))) {
      heat_palette <- palette[c("low", "mid", "high")]
    } else heat_palette <- stats::setNames(palette[1:3], c("low", "mid", "high"))
  }
  pal <- heat_palette
  if (!nrow(plot_tab)) {
    empty_label <- if (!show_nonsignificant) {
      "No component passed the requested significance filter"
    } else {
      "No component associations with the phenotype are available"
    }
    p <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0,
                        label = empty_label) +
      ggplot2::theme_void() +
      ggplot2::labs(title = dots$title %||% "Associations with phenotype")
  } else {
    plot_tab$module <- factor(plot_tab$module, levels = rev(selected))
    phenotype_order <- unique(tab$phenotype_level)
    plot_tab$phenotype_level <- factor(
      plot_tab$phenotype_level, levels = phenotype_order
    )
    drawn <- plot_tab
    level_labels <- stats::setNames(gsub("_", " ", phenotype_order, fixed = TRUE), phenotype_order)
    if (phenotype_type == "categorical" && length(phenotype_order) == 2L) {
      drawn <- drawn[as.character(drawn$phenotype_level) == phenotype_order[2L], , drop = FALSE]
      level_labels[2L] <- paste(level_labels[2L], "vs", level_labels[1L])
    }
    drawn$.ps_label <- ifelse(is.finite(drawn$association),
                              paste0(.ps_ph_format_fixed(drawn$association), drawn$significance),
                              "NE")
    measure_label <- .ps_ks_plot_label(measure)
    trait_label <- gsub("_", " ", group.by, fixed = TRUE)
    method_label <- if (method == "pearson") "Pearson" else "Spearman"
    subtitle <- paste(method_label, "correlation")
    if (phenotype_type == "categorical" && length(phenotype_order) > 2L)
      subtitle <- paste0(subtitle, ", each group vs the others")
    if (any(nzchar(drawn$significance)))
      subtitle <- paste0(subtitle, if (use_fdr) ", stars show BH-adjusted p values" else
                          ", stars show unadjusted p values")
    finite_association <- abs(plot_tab$association[is.finite(plot_tab$association)])
    lim <- if (length(finite_association)) max(finite_association) else 1
    if (lim <= 0) lim <- 1
    legend_limit <- floor(lim / 10^floor(log10(lim))) * 10^floor(log10(lim))
    p <- ggplot2::ggplot(
      plot_tab,
      ggplot2::aes(x = .data$phenotype_level, y = .data$module,
                   fill = .data$association)
    ) +
      ggplot2::geom_tile(data = drawn, colour = "white", linewidth = .3) +
      ggplot2::geom_text(
        data = drawn, ggplot2::aes(label = .data$.ps_label), size = 2.4,
        colour = "black"
      ) +
      ggplot2::scale_fill_gradient2(
        low = unname(heat_palette["low"]),
        mid = unname(heat_palette["mid"]),
        high = unname(heat_palette["high"]), midpoint = 0,
        limits = c(-lim, lim), na.value = "#D9DDE3", name = "Correlation",
        breaks = c(-legend_limit, 0, legend_limit),
        labels = .ps_ph_format_number,
        guide = ggplot2::guide_colourbar(barwidth = grid::unit(30, "mm"))
      ) +
      ggplot2::scale_y_discrete(labels = .ps_ph_pathway_labels) +
      ggplot2::scale_x_discrete(labels = .ps_ph_wrap_labels(level_labels, 34L)) +
      ggplot2::labs(x = NULL, y = NULL,
                    title = dots$title %||% paste(measure_label, "and", trait_label),
                    subtitle = subtitle) + .ps_ph_plot_theme() +
      ggplot2::theme(plot.title.position = "plot", legend.location = "plot",
                     legend.title = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
                     legend.box.spacing = grid::unit(.8, "mm"))

  }
  attr(p, "ps_data") <- tab
  .ps_ph_return_plot(p, tab, output)
}

#################################################
############## Pathway comparisons ##############
#################################################

#' Compare fitted pathways
#'
#' `type = "lollipop"` compares one explicitly ordered pair and shows
#' uncorrected Wilcoxon p values by default for eligible bulk or sample-level
#' pseudobulk units. A request to test ineligible units stops with an error.
#' Use `test = "none"` to show descriptive effects, including for cells or
#' spots. Dot area maps to the absolute displayed difference.
#' `type = "delta"` shows each observation relative to the reference-group
#' mean or to the paired reference. Choose `plot_type = "boxplot"` or `"violin"`.
#'
#' @param psobj A `psobj`.
#' @param metadata Metadata covering recorded analysis units or their cells.
#'   Recorded and supplied sample and patient IDs constrain inference. Repeated
#'   IDs preclude unpaired testing. When bulk column labels supply the only
#'   patient identities, unpaired inference assumes independent input profiles
#'   and records `bulk_independence_assumed_from_input` in the table.
#' @param group.by Metadata grouping column.
#' @param group.1 One comparison level for lollipop; one or more levels, or
#'   `"all_others"`, for delta. Must be explicit for either type.
#' @param group.2 One explicit reference level. Differences are `group.1 - group.2`.
#' @param pathways Optional pathway names. Known pathways are used by default.
#' @param type `"lollipop"` or `"delta"`.
#' @param measure Raw Activity (`"activity"`, default), the paper's Share
#'   (`"known_share"`, percentage of total Known Activity), or `"all_share"`
#'   (percentage of total Known and retained Unknown Activity). Background and
#'   Unallocated are outside both Share measures.
#' @param paired_by Optional pairing column. For delta plots, each pair is
#'   centered on its own reference value. Paired tests and their plots omit
#'   units with missing pair IDs or no match in the other group. The
#'   `ps_incomplete_pairs` attribute lists exclusions. In retained pairs,
#'   sample and donor IDs must be complete and cannot span multiple pairs.
#' @param palette Optional named or positional colors, or one catalog selector
#'   (`"color1"` through `"color10"`). Selectors are expanded to the fixed
#'   50-color catalog and then mapped to the displayed factor order.
#' @param ... Named plotting controls: `top_n`, `title`, `test`, `use_fdr`,
#'   `p_threshold`, `diff_stat`, `alpha_non_sig`, `plot_type`,
#'   `point_alpha`, and `ncol` for the delta facet layout. `use_fdr = FALSE`
#'   is the default. Set it to `TRUE` for BH q values.
#'   Raw p values are the default for exploratory display. Formal conclusions
#'   across multiple hypotheses require a declared multiple-testing strategy.
#'   Gene plots show saved BH q values by default. The default testing family
#'   in [ps_find_markers()] includes all retained expressed genes. `diff_stat`
#'   defaults to `"median"`; `"mean"` is also available. Mean-difference labels show Hedges' g
#'   for groups with fewer than six units, otherwise Cohen's d. Both estimate
#'   the population standardized effect; the returned 95% noncentral-t interval
#'   assumes normality (and equal variances for unpaired pooled effects).
#'   Lollipop-only controls are `p_threshold`, `diff_stat` and `alpha_non_sig`.
#'   The delta-only controls are `plot_type`, `point_alpha` and `ncol`.
#'   `top_n` selects pathways in delta only when `pathways` is omitted.
#'   Both plot types use the coordinate selected by `measure`.
#' @details Paired difference plots show comparison observations relative to each pair's reference.
#' The horizontal line marks zero. The reference observations remain in the returned data.
#' Unpaired plots retain the distribution around the reference-group mean.
#' For unpaired tests, sample and donor IDs must be complete and unique
#' in the compared groups. See [ps_find_markers()] for recognized ID columns.
#' Delta plots are descriptive by default. For one comparison group, use
#' `test = "wilcoxon"`, `"welch_t"` or `"limma"` to test the original values
#' before centering. Use at least two independent samples per group or three
#' complete pairs. With `paired_by`, the tests use signed ranks, a paired
#' t test or a limma model with pair effects, respectively. Set `use_fdr = TRUE`
#' to display BH q values. Both plot types adjust over all evaluable Known
#' pathways in the comparison, even when only one is shown. Unknown modules
#' form a separate family. The table records the family (`testing_family`)
#' and number of finite p values (`n_family`). For more than two groups,
#' use `test = "none"`.
#'
#' Wilcoxon tests are exact when both groups have fewer than 50 observations
#' and there are no ties. For paired tests, zero differences or tied absolute
#' differences rule out an exact test. Otherwise a normal approximation with
#' continuity correction is used. The table records the choice in `test_detail`.
#'
#' In lollipop plots the line gives the selected difference in Activity units or
#' percentage points of Share. The default uses the difference between group
#' medians for unpaired comparisons and the median of within-pair differences for
#' paired comparisons. With `diff_stat = "mean"`, the line shows the difference
#' between group means and the row label gives the standardized effect. The full
#' table includes both summaries.
#' @return A ggplot with the complete result table in its `ps_data` attribute.
#'   For delta plots with a test, both group rows for a pathway contain the
#'   same `test`, `p_value`, `q_value`, `test_status`, `n_reference` and `n_comparison`.
#' @examples
#' x <- outer(1:48, 1:6, function(i, j) 10 + (i * (j + 1L)) %% 19)
#' dimnames(x) <- list(paste0("g", 1:48), paste0("s", 1:6))
#' sets <- list(A = paste0("g", 1:8), B = paste0("g", 9:16), C = paste0("g", 17:24))
#' fit <- ps_fit_bulk(x, gene_sets = sets, k = 2L)
#' meta <- data.frame(group = rep(c("control", "treated"), each = 3),
#'                    row.names = colnames(x))
#' p <- ps_pathway_plot(fit, meta, group.by = "group", group.1 = "treated",
#'                      group.2 = "control", test = "none")
#' if (capabilities("cairo")) {
#'   file <- tempfile(fileext = ".pdf")
#'   ggplot2::ggsave(file, p, device = grDevices::cairo_pdf)
#'   unlink(file)
#' }
#' @export
ps_pathway_plot <- function(psobj, metadata, pathways = NULL,
                            type = c("lollipop", "delta"), paired_by = NULL,
                            palette = NULL, ...,
                            group.by = NULL, group.1 = NULL, group.2 = NULL,
                            measure = c("activity", "known_share", "all_share")) {
  type <- match.arg(type)
  measure <- if (missing(measure)) "activity" else .ps_ks_plot_measure(measure)
  is_share <- measure != "activity"
  measure_label <- .ps_ks_plot_label(measure)
  .ps_cg_validate_contrast(group.by, group.1, group.2, multiple = type == "delta")
  group <- group.by
  comparison <- group.1
  reference <- group.2
  if (!inherits(psobj, "psobj")) {
    stop("psobj must be a PathwaySpectra object.", call. = FALSE)
  }
  dots <- .ps_fap_check_extra_options(
    list(...),
    c("top_n", "title", "test", "use_fdr", "p_threshold", "diff_stat",
      "alpha_non_sig", "plot_type", "point_alpha", "ncol"),
    "ps_pathway_plot"
  )
  unused <- if (type == "lollipop") {
    intersect(names(dots), c("plot_type", "point_alpha", "ncol"))
  } else {
    c(intersect(names(dots), c("p_threshold", "diff_stat", "alpha_non_sig")),
      if (!is.null(pathways) && "top_n" %in% names(dots)) "top_n")
  }
  if (length(unused)) {
    stop("Unused parameter(s) for type='", type, "': ",
         paste(unused, collapse = ", "), ".", call. = FALSE)
  }
  .ps_ks_check_plot_components(psobj, pathways, measure)
  analysis_matrix <- .ps_ks_plot_values(psobj, measure)
  if (is.null(analysis_matrix) || !NROW(analysis_matrix) || !NCOL(analysis_matrix) ||
      is.null(rownames(analysis_matrix)) || is.null(colnames(analysis_matrix))) {
    stop("psobj must contain named ", if (is_share) "Share values" else "Activity coefficients",
         " at the recorded analysis units.", call. = FALSE)
  }
  analysis_matrix <- as.matrix(analysis_matrix)
  if (!is.null(paired_by) && !.ps_cg_is_label(paired_by)) {
    stop("paired_by must name one metadata column.", call. = FALSE)
  }
  columns <- c(group, paired_by)
  meta <- .ps_ph_metadata_for_units(
    psobj, metadata, rownames(analysis_matrix), columns, "ps_pathway_plot", analysis = TRUE
  )
  selection <- .ps_cg_validate_contrast(group, comparison, reference,
                                      labels = meta[[group]], multiple = type == "delta")
  comparison <- selection$group.1
  roles <- .ps_ph_roles_for_matrix(psobj, colnames(analysis_matrix))
  available <- names(roles)[roles %in% c("known", "unknown")]
  known <- names(roles)[roles == "known"]
  explicit_pathways <- !is.null(pathways)
  if (is.null(pathways)) pathways <- known
  missing <- setdiff(pathways, available)
  if (length(missing)) {
    stop("Pathway names not found: ", paste(missing, collapse = ", "), ".",
         call. = FALSE)
  }

  default_test <- if (type == "lollipop") "wilcoxon" else "none"
  test <- match.arg(dots$test %||% default_test, c("wilcoxon", "welch_t", "limma", "none"))
  use_fdr <- dots$use_fdr %||% FALSE
  if (!is.logical(use_fdr) || length(use_fdr) != 1L || is.na(use_fdr)) {
    stop("use_fdr must be TRUE or FALSE.", call. = FALSE)
  }
  selected <- .ps_iu_as_id(meta[[group]]) %in% c(reference, comparison)
  meta <- meta[selected, , drop = FALSE]
  excluded <- NULL
  if (test != "none") {
    if (length(comparison) != 1L) {
      stop("Choose one comparison group for testing or set test='none'.", call. = FALSE)
    }
    if (!is.null(paired_by)) {
      matched <- .ps_iu_complete_pairs(meta, group, reference, comparison, paired_by)
      if (length(matched$units) < 6L) {
        stop("Pathway inference requires at least three complete pairs (fewer_than_three_complete_pairs).",
             call. = FALSE)
      }
      meta <- meta[matched$units, , drop = FALSE]
      if (nrow(matched$excluded)) excluded <- matched$excluded
    }
    qualification <- .ps_ph_check_units(
      psobj, meta, metadata, group,
      reference, comparison, paired_by
    )
    if (!qualification$eligible) {
      detail <- qualification$detail %||% paste0(
        "Pathway inference requires independent analysis units: ", qualification$reason, "."
      )
      stop(detail, " Use test='none' for descriptive display.", call. = FALSE)
    }
  } else if (!is.null(paired_by)) {
    .ps_iu_check_pair_ids(meta[[paired_by]])
  }
  analysis_matrix <- analysis_matrix[rownames(meta), , drop = FALSE]
  test_label <- switch(test,
    wilcoxon = if (is.null(paired_by)) "Wilcoxon rank-sum test" else "Wilcoxon signed-rank test",
    welch_t = if (is.null(paired_by)) "Welch's t test" else "paired t test",
    limma = "limma moderated t test", none = NULL
  )

  if (test != "none") {
    # Select displayed pathways only after fitting and adjusting each family.
    families <- lapply(unique(roles[pathways]), function(role) {
      family <- names(roles)[roles == role]
      result <- .ps_pcon_gene_contrast_table(
        analysis_matrix[, family, drop = FALSE], meta, group,
        reference, comparison, paired_by, test,
        interval_features = if (type == "lollipop") pathways else character()
      )
      result$table$testing_family <- role
      result$table$n_family <- sum(is.finite(result$table$p_value))
      result
    })
    tests <- do.call(rbind, lapply(families, `[[`, "table"))
  }

  if (type == "lollipop") {
    diff_stat <- match.arg(dots$diff_stat %||% "median", c("median", "mean"))
    share_axis <- paste0(if (diff_stat == "median") "Median " else "Mean ",
                         "\u0394", measure_label, " (pp)")
    p_threshold <- dots$p_threshold %||% 0.05
    alpha_non_sig <- dots$alpha_non_sig %||% 0.28
    if (!is.numeric(p_threshold) || length(p_threshold) != 1L ||
        !is.finite(p_threshold) ||
        p_threshold <= 0 || p_threshold >= 1 || length(alpha_non_sig) != 1L ||
        !is.numeric(alpha_non_sig) || !is.finite(alpha_non_sig) ||
        alpha_non_sig < 0 || alpha_non_sig > 1) {
      stop("Invalid lollipop significance controls in '...'.", call. = FALSE)
    }
    if (test == "none") {
      contrast <- .ps_pcon_gene_contrast_table(
        analysis_matrix[, pathways, drop = FALSE], meta, group,
        reference, comparison, paired_by = paired_by, test = test
      )
      tab <- contrast$table
    } else {
      contrast <- families[[1L]]
      tab <- tests[match(pathways, tests$gene), , drop = FALSE]
      rownames(tab) <- NULL
    }
    names(tab)[names(tab) == "gene"] <- "pathway"
    tab$plot_delta <- if (diff_stat == "median") tab$median_delta else tab$delta
    tab$diff_stat <- diff_stat
    tab <- .ps_es_choose_display_effect(tab)
    tab$point_size <- ifelse(is.finite(tab$plot_delta), abs(tab$plot_delta), 0)
    sig_value <- if (use_fdr) tab$q_value else tab$p_value
    tab$significance <- factor(
      if (test == "none") ifelse(is.finite(tab$plot_delta), "effect_only", "not_evaluable") else
        ifelse(tab$status != "estimable" | !is.finite(sig_value), "not_evaluable",
               ifelse(sig_value < p_threshold, "significant", "not_significant")),
      levels = c("significant", "not_significant", "not_evaluable", "effect_only")
    )
    tab$direction_group <- ifelse(tab$plot_delta == 0, "No difference",
                                  ifelse(tab$plot_delta > 0, comparison, reference))
    tab$direction <- ifelse(tab$plot_delta == 0, "No difference",
                            paste("Higher in", tab$direction_group))
    effect_symbol <- if (tab$display_effect_metric[1] == "hedges_g") "g" else "d"
    tab$display_label <- if (diff_stat == "median") {
      ifelse(is.finite(tab$plot_delta), .ps_ph_format_fixed(tab$plot_delta), "NE")
    } else {
      ifelse(is.finite(tab$display_effect),
             sprintf(paste0(effect_symbol, " = %.2f"), tab$display_effect),
             paste(effect_symbol, "= NE"))
    }
    top_n <- dots$top_n %||% min(20L, nrow(tab))
    if (!.ps_u_is_positive_integer(top_n)) {
      stop("top_n must be one positive whole number.", call. = FALSE)
    }
    ord <- order(abs(tab$plot_delta), decreasing = TRUE, na.last = TRUE)
    plot_tab <- tab[utils::head(ord, min(as.integer(top_n), nrow(tab))), , drop = FALSE]
    plot_tab$pathway <- factor(plot_tab$pathway, levels = rev(plot_tab$pathway))
    default_pair <- stats::setNames(
      c("#78ABC5", "#B85C7A"), c(reference, comparison)
    )
    pal <- .ps_ph_palette_for(c(reference, comparison), palette, default = default_pair)
    zero <- which(plot_tab$plot_delta == 0)
    colours <- .ps_ph_neutral_colour(pal, plot_tab$direction_group, zero, reference, comparison)
    pal <- colours$palette
    plot_tab$direction_group <- colours$direction
    colour_labels <- colours$labels
    threshold_name <- if (use_fdr) "BH q" else "unadjusted p"
    contrast_label <- paste(comparison, "\u2212", reference)
    effect_name <- if (tab$display_effect_metric[1L] == "hedges_g") "Hedges' g" else "Cohen's d"
    if (!is.null(paired_by)) effect_name <- paste("paired", effect_name)
    details <- c(test_label, if (test != "none") threshold_name,
                 if (diff_stat == "mean") effect_name)
    subtitle <- paste(c(contrast_label, details), collapse = ", ")
    if (length(details) && nchar(subtitle, type = "width") > 70L) {
      subtitle <- paste(.ps_ph_wrap_labels(contrast_label, 65L),
                        paste(details, collapse = ", "), sep = "\n")
    }
    labels <- plot_tab
    delta_range <- range(c(0, labels$plot_delta), finite = TRUE)
    label_gap <- .10 * diff(delta_range)
    if (label_gap == 0) label_gap <- .10
    labels$.ps_label_x <- labels$plot_delta + ifelse(labels$plot_delta < 0, -label_gap, label_gap)
    labels$.ps_hjust <- ifelse(labels$plot_delta < 0, 1, 0)
    labels$.ps_effect <- gsub("-", "\u2212", labels$display_label, fixed = TRUE)
    direction_guide <- if (length(unique(stats::na.omit(plot_tab$direction_group))) > 1L) "legend" else "none"
    threshold_symbol <- if (use_fdr) "BH q" else "p"
    cutoff <- .ps_ph_format_pvalue(p_threshold)
    sig_labels <- c(significant = paste(threshold_symbol, "<", cutoff),
                    not_significant = paste(threshold_symbol, "\u2265", cutoff),
                    not_evaluable = "Not evaluable", effect_only = "Effect size only")

    opacity <- if (test == "none") ifelse(is.finite(plot_tab$plot_delta), 1, .14) else NULL
    dense <- nrow(plot_tab) > 8L
    label_width <- if (dense) 65L else 25L
    pathway_labels <- .ps_ph_pathway_labels(levels(plot_tab$pathway), label_width)
    p <- ggplot2::ggplot(
      plot_tab, ggplot2::aes(x = .data$plot_delta, y = .data$pathway)
    ) +
      .ps_ph_effect_layer(
        ggplot2::geom_segment,
        ggplot2::aes(x = 0, xend = .data$plot_delta, yend = .data$pathway,
                     colour = .data$direction_group,
                     alpha = .data$significance),
        opacity, linewidth = .9
      ) +
      .ps_ph_effect_layer(
        ggplot2::geom_point,
        ggplot2::aes(colour = .data$direction_group,
                     alpha = .data$significance, size = .data$point_size),
        opacity
      ) +
      ggplot2::geom_text(
        data = labels, ggplot2::aes(x = .data$.ps_label_x, label = .data$.ps_effect,
                                   hjust = .data$.ps_hjust), colour = "black", size = 2.35
      ) +
      ggplot2::geom_vline(
        xintercept = 0, linetype = 2, colour = "#8C939D", linewidth = .35
      ) +
      ggplot2::scale_colour_manual(
        values = pal, labels = colour_labels, name = NULL,
        guide = if (direction_guide == "legend") ggplot2::guide_legend(
          order = 1, nrow = .ps_ph_legend_rows(reference, comparison),
          override.aes = list(size = 2.5, alpha = 1)) else "none") +
      { if (test != "none") ggplot2::scale_alpha_manual(
        values = c(significant = 1, not_significant = alpha_non_sig,
                   not_evaluable = .14, effect_only = 1), labels = sig_labels,
        guide = ggplot2::guide_legend(order = 2, nrow = 1L, override.aes = list(size = 2.5))
      ) } +
      ggplot2::scale_size_continuous(name = paste0("|", measure_label, " difference|"), range = c(2, 5),
        breaks = .ps_ph_size_legend_breaks, labels = .ps_ph_size_labels,
        limits = if (all(plot_tab$point_size == 0)) c(0, 1) else NULL,
        guide = ggplot2::guide_legend(order = 3, nrow = 1)) +
      ggplot2::scale_y_discrete(labels = pathway_labels) +
      ggplot2::scale_x_continuous(labels = .ps_ph_format_number,
                                 expand = ggplot2::expansion(mult = c(if (delta_range[1L] < 0) .48 else .06,
                                                                      if (any(labels$plot_delta >= 0, na.rm = TRUE)) .48 else .06))) +
      ggplot2::labs(
        x = if (is_share) share_axis else paste0("\u0394Activity (", diff_stat, ")"),
        y = NULL, alpha = NULL,
        title = dots$title %||% paste("Differences in pathway", measure_label),
        subtitle = subtitle
      ) + .ps_ph_plot_theme() +
      ggplot2::theme(
        legend.location = "plot", legend.box = "vertical", legend.box.just = "left",
        legend.spacing.y = grid::unit(0, "mm"), legend.box.spacing = grid::unit(.65, "mm"),
        plot.margin = ggplot2::margin(3, 10, 3, 3),
        plot.title.position = "plot"
      )

    if (dense) p <- p + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 6, lineheight = .85))
    plot_tab$direction_group[zero] <- "No difference"
    attr(p, "ps_row_labels") <- pathway_labels
    attr(p, "ps_data") <- tab
    attr(p, "ps_plot_data") <- plot_tab
    attr(p, "ps_incomplete_pairs") <- excluded %||% contrast$incomplete_pairs
    attr(p, "ps_contrast") <- paste0(comparison, " - ", reference)
    return(p)
  }

  delta <- .ps_pcon_delta_vs_reference(
    analysis_matrix[rownames(meta), pathways, drop = FALSE], meta, group, reference,
    paired_by = paired_by
  )
  top_n <- dots$top_n %||% min(12L, length(pathways))
  if (!.ps_u_is_positive_integer(top_n)) {
    stop("top_n must be one positive whole number.", call. = FALSE)
  }
  if (!explicit_pathways) {
    score <- colSums(abs(delta$delta), na.rm = TRUE)
    pathways <- names(sort(score, decreasing = TRUE))[
      seq_len(min(as.integer(top_n), length(score)))
    ]
  }
  plot_long <- delta$long[delta$long$feature %in% pathways, , drop = FALSE]
  names(plot_long)[names(plot_long) == "feature"] <- "pathway"
  plot_long$pathway <- factor(plot_long$pathway, levels = pathways)
  tab <- delta$table
  plot_type <- match.arg(dots$plot_type %||% "boxplot", c("boxplot", "violin"))
  facet_ncol <- dots$ncol %||% min(3L, length(pathways))
  if (!.ps_u_is_positive_integer(facet_ncol)) {
    stop("ncol must be one positive integer.", call. = FALSE)
  }
  facet_ncol <- as.integer(facet_ncol)
  facet_labels <- .ps_ph_wrap_labels(.ps_ph_short_component_names(pathways),
                                     if (length(pathways) == 1L) 40L else 22L)
  contrast <- paste(paste(comparison, collapse = ", "), "\u2212", reference)
  subtitle <- .ps_ph_wrap_labels(contrast, 50L)
  if (test != "none") {
    tests$test_status <- ifelse(is.finite(tests$p_value), "estimable", "not_evaluable")
    fields <- c("test", "test_detail", "p_value", "q_value", "test_status",
                "testing_family", "n_family", "n_reference", "n_comparison")
    tab[fields] <- tests[match(tab$pathway, tests$gene), fields]
    shown <- tests[match(pathways, tests$gene), , drop = FALSE]
    value <- if (use_fdr) shown$q_value else shown$p_value
    labels <- ifelse(is.finite(value),
                     paste(if (use_fdr) "BH q =" else "p =", .ps_ph_format_pvalue(value)),
                     "Not estimable")
    subtitle <- paste(subtitle, test_label, sep = "\n")
    if (length(pathways) == 1L) {
      subtitle <- paste(subtitle, labels, sep = ", ")
    } else {
      facet_labels[] <- paste(facet_labels, labels, sep = "\n")
    }
  }
  point_alpha <- dots$point_alpha %||% 0.55
  if (!is.numeric(point_alpha) || length(point_alpha) != 1L ||
      !is.finite(point_alpha) ||
      point_alpha < 0 || point_alpha > 1) {
    stop("point_alpha must be between 0 and 1.", call. = FALSE)
  }
  if (is.null(palette)) {
    non_reference <- setdiff(delta$group_levels, reference)
    comparison_colours <- unique(c(
      "#B85C7A", "#7566A6", "#76A88F", "#D7AD54", "#008C96",
      .ps_palette_sets$color1
    ))
    default_delta_palette <- c(
      stats::setNames("#78ABC5", reference),
      stats::setNames(
        comparison_colours[seq_along(non_reference)], non_reference
      )
    )
    pal <- default_delta_palette[delta$group_levels]
  } else {
    pal <- .ps_ph_palette_for(delta$group_levels, palette)
  }
  drawn <- plot_long
  if (!is.null(paired_by))
    drawn <- drawn[as.character(drawn$group) != reference, , drop = FALSE]
  p <- ggplot2::ggplot(
    plot_long,
    ggplot2::aes(x = .data$group, y = .data$delta,
                 fill = .data$group, colour = .data$group)
  ) +
    ggplot2::geom_hline(
      yintercept = 0, linetype = 2, colour = "#8C939D", linewidth = .35
    )
  if (plot_type == "boxplot") {
    p <- p + ggplot2::geom_boxplot(
      data = drawn, outlier.shape = NA,
      width = if (length(unique(drawn$group)) == 1L) .30 else .52,
      alpha = .28, linewidth = .52
    )
  } else {
    p <- p + ggplot2::geom_violin(
      data = drawn, trim = FALSE, scale = "width", alpha = .22, linewidth = .48
    )
  }
  if (point_alpha > 0) {
    p <- p + ggplot2::geom_point(
      data = drawn, position = ggplot2::position_jitter(width = .10, height = 0, seed = 1),
      size = 1.15, alpha = point_alpha, stroke = 0
    )
  }
  if (length(pathways) > 1L) p <- p + ggplot2::facet_wrap(
    ~pathway, scales = "free_y", ncol = facet_ncol,
    labeller = ggplot2::as_labeller(facet_labels)
  )
  relative_to <- if (is.null(paired_by)) paste(reference, "mean") else paste("paired", reference)
  axis_order <- c(reference, setdiff(delta$group_levels, reference))
  p <- p +
    ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::scale_colour_manual(values = pal, guide = "none") +
    ggplot2::scale_x_discrete(limits = function(x) intersect(axis_order, x),
                              labels = function(x) .ps_ph_wrap_labels(x, 20L)) +
    ggplot2::scale_y_continuous(labels = .ps_ph_format_number) +
    ggplot2::labs(
      x = NULL, y = if (is_share) paste0("\u0394", measure_label, " (pp)") else
        paste("Activity difference from", .ps_ph_wrap_labels(relative_to, 24L), sep = "\n"),
      title = dots$title %||% if (length(pathways) == 1L) unname(facet_labels[1L]) else
        paste("Pathway", measure_label, "differences"),
      subtitle = subtitle
    ) + .ps_ph_plot_theme() + ggplot2::theme(plot.title.position = "plot")

  attr(p, "ps_data") <- tab
  attr(p, "ps_plot_data") <- plot_long
  attr(p, "ps_incomplete_pairs") <- excluded %||% delta$incomplete_pairs
  attr(p, "ps_contrast") <- paste0(paste(comparison, collapse = ", "), " - ", reference)
  p
}

# Keep the zero-effect label distinct from a group with the same name.
.ps_ph_neutral_colour <- function(palette, direction, zero, reference, comparison) {
  labels <- ggplot2::waiver()
  if (length(zero)) {
    neutral <- make.unique(c(reference, comparison, "No difference"))[[3L]]
    palette[neutral] <- "#8C8C8C"
    direction[zero] <- neutral
    labels <- function(x) {
      ifelse(x == neutral, "No difference",
             ifelse(x == "No difference", "Higher in No difference", x))
    }
  }
  list(palette = palette, direction = direction, labels = labels)
}

.ps_ph_size_legend_breaks <- function(limits) {
  if (any(!is.finite(limits))) return(numeric())
  if (diff(range(limits)) == 0) return(limits[1L])
  values <- scales::breaks_extended(n = 5)(limits)
  values <- values[is.finite(values) & values >= min(limits) & values <= max(limits)]
  if (length(values) < 3L) return(seq(min(limits), max(limits), length.out = 3L))
  if (length(values) > 3L) values <- values[round(seq(1, length(values), length.out = 3L))]
  values
}

.ps_ph_size_labels <- function(x) {
  rounded <- signif(x, 3L)
  if (anyDuplicated(rounded)) return(scales::label_number()(x))
  .ps_ph_format_number(rounded)
}

.ps_ph_effect_layer <- function(geom, mapping, opacity, ...) {
  if (is.null(opacity)) return(geom(mapping, ...))
  mapping$alpha <- NULL
  geom(mapping, alpha = opacity, ...)
}

################################################################
############## Group contrasts and paired samples ##############
################################################################

.ps_pcon_gene_contrast_table <- function(matrix, meta, group, reference, comparison,
                                    paired_by = NULL,
                                    test = c("wilcoxon", "welch_t", "limma", "none"),
                                    interval_features = NULL) {
  test <- match.arg(test)
  g <- .ps_iu_as_id(meta[[group]])
  keep <- !is.na(g) & g %in% c(reference, comparison)
  matrix <- matrix[keep, , drop = FALSE]
  meta <- meta[keep, , drop = FALSE]
  g <- g[keep]
  incomplete <- data.frame()

  if (is.null(paired_by)) {
    values <- matrix
    groups <- g
    unit_ids <- rownames(values)
    pair_ids <- NULL
  } else {
    pair <- as.character(meta[[paired_by]])
    prepared <- .ps_pcon_prepare_paired_units(matrix, g, pair)
    values <- prepared$values
    key_tab <- prepared$units
    all_pairs <- unique(key_tab$pair)
    complete <- vapply(all_pairs, function(id) {
      setequal(unique(key_tab$group[key_tab$pair == id]), c(reference, comparison))
    }, logical(1))
    incomplete <- data.frame(
      pair = all_pairs[!complete],
      status = rep("incomplete_pair", sum(!complete)),
      stringsAsFactors = FALSE
    )
    complete_pairs <- all_pairs[complete]
    if (!length(complete_pairs) && test == "none") {
      stop("No complete pairs are available for descriptive paired contrasts.",
           call. = FALSE)
    }
    if (length(complete_pairs) < 3L && test != "none") {
      stop("Paired comparisons require at least three complete pairs.",
           call. = FALSE)
    }
    use <- key_tab$pair %in% complete_pairs &
      key_tab$group %in% c(reference, comparison)
    values <- values[use, , drop = FALSE]
    key_tab <- key_tab[use, , drop = FALSE]
    ord <- order(match(key_tab$pair, complete_pairs),
                 match(key_tab$group, c(reference, comparison)))
    values <- values[ord, , drop = FALSE]
    key_tab <- key_tab[ord, , drop = FALSE]
    groups <- key_tab$group
    unit_ids <- paste(key_tab$pair, key_tab$group, sep = "__")
    if (anyDuplicated(unit_ids)) unit_ids <- paste0("paired_unit_", seq_along(unit_ids))
    rownames(values) <- unit_ids
    pair_ids <- key_tab$pair
    pair_order <- unique(pair_ids)
    reference_rows <- which(groups == reference)
    comparison_rows <- which(groups == comparison)
  }

  long <- .ps_ph_long_matrix(values, "expression")
  long$group <- groups[match(long$unit_id, rownames(values))]
  long$pair <- if (is.null(pair_ids)) NA_character_ else
    pair_ids[match(long$unit_id, rownames(values))]
  long$group <- factor(long$group, levels = c(reference, comparison))

  paired <- !is.null(paired_by)
  stat_rows <- lapply(colnames(values), function(gene) {
    if (!paired) {
      ref <- values[groups == reference, gene]
      cmp <- values[groups == comparison, gene]
    } else {
      ref <- stats::setNames(values[reference_rows, gene], pair_order)
      cmp <- stats::setNames(values[comparison_rows, gene], pair_order)
    }
    ok_ref <- is.finite(ref)
    ok_cmp <- is.finite(cmp)
    if (paired) {
      ok <- ok_ref & ok_cmp
      ref_use <- ref[ok]
      cmp_use <- cmp[ok]
      evaluable <- (length(ref_use) >= 3L && length(unique(c(ref_use, cmp_use))) > 1L) ||
        (test == "none" && length(complete_pairs) < 3L && length(ref_use) >= 1L)
    } else {
      ref_use <- ref[ok_ref]
      cmp_use <- cmp[ok_cmp]
      evaluable <- length(ref_use) >= 2L && length(cmp_use) >= 2L &&
        length(unique(c(ref_use, cmp_use))) > 1L
    }
    effect <- .ps_es_standardized_effect(ref, cmp, paired,
      compute_interval = is.null(interval_features) || gene %in% interval_features)
    cbind(data.frame(
      gene = gene,
      reference_mean = if (length(ref_use)) mean(ref_use) else NA_real_,
      comparison_mean = if (length(cmp_use)) mean(cmp_use) else NA_real_,
      reference_median = if (length(ref_use)) stats::median(ref_use) else NA_real_,
      comparison_median = if (length(cmp_use)) stats::median(cmp_use) else NA_real_,
      delta = if (length(ref_use) && length(cmp_use))
        mean(cmp_use) - mean(ref_use) else NA_real_,
      median_delta = if (length(ref_use) && length(cmp_use)) {
        if (paired) stats::median(cmp_use - ref_use) else
          stats::median(cmp_use) - stats::median(ref_use)
      } else NA_real_,
      statistic = NA_real_, p_value = NA_real_,
      error_message = NA_character_,
      n_reference = length(ref_use), n_comparison = length(cmp_use),
      paired = paired,
      status = if (evaluable) "estimable" else "not_evaluable",
      stringsAsFactors = FALSE
    ), effect)
  })
  tab <- do.call(rbind, stat_rows)
  tab$descriptive_status <- ifelse(
    is.finite(tab$reference_mean) & is.finite(tab$comparison_mean) &
      is.finite(tab$delta) & is.finite(tab$median_delta),
    "defined", "undefined")

  estimable <- tab$status == "estimable"
  if (test != "none") tab$test_detail <- NA_character_
  if (test == "limma" && any(estimable)) {
    if (!requireNamespace("limma", quietly = TRUE)) {
      stop("test='limma' requires the limma package.", call. = FALSE)
    }
    design <- .ps_fm_marker_design(groups, reference, comparison, pair_ids)
    fit <- limma::eBayes(limma::lmFit(t(values[, estimable, drop = FALSE]), design))
    coef_id <- ncol(design)
    # Keep fit order even when only one pathway can be tested.
    tab$statistic[estimable] <- fit$t[, coef_id]
    tab$p_value[estimable] <- fit$p.value[, coef_id]
    tab$status[!is.finite(tab$p_value)] <- "not_evaluable"
    tab$p_value[tab$status != "estimable"] <- NA_real_
    tab$statistic[tab$status != "estimable"] <- NA_real_
  } else if (test %in% c("wilcoxon", "welch_t")) {
    for (i in seq_len(nrow(tab))) {
      if (tab$status[i] != "estimable") next
      gene <- tab$gene[i]
      if (!paired) {
        ref <- values[groups == reference, gene]
        cmp <- values[groups == comparison, gene]
        ref <- ref[is.finite(ref)]
        cmp <- cmp[is.finite(cmp)]
      } else {
        ref <- stats::setNames(values[reference_rows, gene], pair_order)
        cmp <- stats::setNames(values[comparison_rows, gene], pair_order)
        ok <- is.finite(ref) & is.finite(cmp)
        ref <- ref[ok]
        cmp <- cmp[ok]
      }
      tst <- tryCatch(
        if (test == "wilcoxon") {
          exact <- .ps_fm_wilcoxon_exact(cmp, ref, paired)
          tab$test_detail[i] <- if (exact) "exact" else "normal approximation"
          stats::wilcox.test(cmp, ref, paired = paired, exact = exact)
        } else {
          stats::t.test(cmp, ref, paired = paired, var.equal = FALSE)
        },
        error = function(e) e
      )
      if (inherits(tst, "error")) {
        tab$status[i] <- "not_evaluable"
        tab$error_message[i] <- conditionMessage(tst)
      } else {
        tab$statistic[i] <- unname(tst$statistic)
        tab$p_value[i] <- tst$p.value
      }
    }
  }
  tab$q_value <- NA_real_
  ok <- tab$status == "estimable" & is.finite(tab$p_value)
  tab$q_value[ok] <- stats::p.adjust(tab$p_value[ok], method = "BH")
  tab$direction <- ifelse(
    !is.finite(tab$delta), NA_character_,
    ifelse(tab$delta == 0, "No difference",
           ifelse(tab$delta > 0, paste0("Higher in ", comparison),
                  paste0("Higher in ", reference)))
  )
  tab$test <- if (paired && test == "welch_t") "paired_t" else test
  tab$contrast <- paste0(comparison, " - ", reference)
  list(table = tab, long = long, incomplete_pairs = incomplete)
}

.ps_pcon_prepare_paired_units <- function(matrix, groups, pairs) {
  valid <- .ps_u_has_pair_id(pairs)
  matrix <- matrix[valid, , drop = FALSE]
  groups <- groups[valid]
  pairs <- pairs[valid]
  if (!length(pairs)) {
    return(list(values = matrix[FALSE, , drop = FALSE],
                units = data.frame(pair = character(), group = character(),
                                   stringsAsFactors = FALSE)))
  }
  units <- unique(data.frame(pair = pairs, group = groups,
                             stringsAsFactors = FALSE))
  # Sort by a composite key and match the two fields separately. A separator
  # in either field cannot merge units.
  sort_key <- paste(units$pair, units$group, sep = "\r")
  units <- units[order(sort_key), , drop = FALSE]
  values <- do.call(rbind, lapply(seq_len(nrow(units)), function(i) {
    idx <- pairs == units$pair[i] & groups == units$group[i]
    colMeans(matrix[idx, , drop = FALSE], na.rm = TRUE)
  }))
  rownames(units) <- NULL
  list(values = values, units = units)
}

.ps_ph_long_matrix <- function(x, value_name = "value") {
  x <- as.matrix(x)
  out <- data.frame(
    unit_id = rep(rownames(x), times = ncol(x)),
    feature = rep(colnames(x), each = nrow(x)),
    value = as.numeric(x), stringsAsFactors = FALSE
  )
  names(out)[3L] <- value_name
  out
}

.ps_pcon_delta_vs_reference <- function(matrix, meta, group, reference,
                                   paired_by = NULL) {
  group_raw <- meta[[group]]
  group_value <- .ps_iu_as_id(group_raw)
  group_levels <- if (is.factor(group_raw)) {
    base::levels(group_raw)[base::levels(group_raw) %in%
      group_value[!is.na(group_value) & nzchar(group_value)]]
  } else unique(group_value[!is.na(group_value) & nzchar(group_value)])
  valid <- !is.na(group_value) & nzchar(group_value)
  matrix <- matrix[valid, , drop = FALSE]
  meta <- meta[valid, , drop = FALSE]
  group_value <- group_value[valid]
  incomplete <- data.frame()

  if (is.null(paired_by)) {
    anchor <- colMeans(matrix[group_value == reference, , drop = FALSE],
                       na.rm = TRUE)
    delta <- sweep(matrix, 2, anchor, "-")
    unit_info <- data.frame(
      unit_id = rownames(delta), group = group_value, pair = NA_character_,
      stringsAsFactors = FALSE, row.names = rownames(delta)
    )
  } else {
    pair <- as.character(meta[[paired_by]])
    prepared <- .ps_pcon_prepare_paired_units(matrix, group_value, pair)
    aggregated <- prepared$values
    unit_info <- prepared$units
    all_pairs <- unique(unit_info$pair)
    has_reference <- vapply(all_pairs, function(id) {
      any(unit_info$pair == id & unit_info$group == reference)
    }, logical(1))
    missing_reference <- all_pairs[!has_reference]
    if (length(missing_reference)) {
      incomplete <- data.frame(
        pair = missing_reference, group = reference,
        status = "missing_reference", stringsAsFactors = FALSE
      )
    }
    keep_pair <- unit_info$pair %in% all_pairs[has_reference]
    if (!any(keep_pair & unit_info$group != reference))
      stop("No complete pair has both a reference and a comparison observation.", call. = FALSE)
    aggregated <- aggregated[keep_pair, , drop = FALSE]
    unit_info <- unit_info[keep_pair, , drop = FALSE]
    ref <- which(unit_info$group == reference)
    ref_row <- ref[match(unit_info$pair, unit_info$pair[ref])]
    delta <- aggregated - aggregated[ref_row, , drop = FALSE]
    colnames(delta) <- colnames(aggregated)
    ids <- paste(unit_info$pair, unit_info$group, sep = "__")
    if (anyDuplicated(ids)) ids <- paste0("paired_unit_", seq_along(ids))
    rownames(delta) <- ids
    unit_info$unit_id <- rownames(delta)
    rownames(unit_info) <- rownames(delta)
    unit_info <- unit_info[, c("unit_id", "group", "pair"), drop = FALSE]
  }

  long <- .ps_ph_long_matrix(delta, "delta")
  long$group <- unit_info$group[match(long$unit_id, unit_info$unit_id)]
  long$pair <- unit_info$pair[match(long$unit_id, unit_info$unit_id)]
  long$group <- factor(long$group, levels = group_levels)
  rows <- unlist(lapply(group_levels, function(level) {
    lapply(colnames(delta), function(pathway) {
      value <- delta[unit_info$group == level, pathway]
      value <- value[is.finite(value)]
      data.frame(
        group = level, pathway = pathway,
        mean_delta = if (length(value)) mean(value) else NA_real_,
        median_delta = if (length(value)) stats::median(value) else NA_real_,
        se = if (length(value) > 1L) stats::sd(value) / sqrt(length(value)) else
          NA_real_,
        n = length(value),
        status = if (length(value)) "estimable" else "not_evaluable",
        stringsAsFactors = FALSE
      )
    })
  }), recursive = FALSE)
  stats <- do.call(rbind, rows)
  stats$group <- factor(stats$group, levels = group_levels)
  list(
    table = stats, long = long, delta = delta,
    group_levels = group_levels, incomplete_pairs = incomplete
  )
}

###############################################
############## Member gene plots ##############
###############################################

#' Plot a saved gene contrast within one fitted pathway
#'
#' @param markers A saved `ps_markers` result from [ps_find_markers()]. This
#'   function checks and displays the saved result.
#' @param pathway Pathway name from the saved registry. May be omitted when
#'   `pathway` was supplied to `ps_find_markers()`.
#' @param genes Optional genes; defaults to fitted genes in `pathway`.
#' @param type Either `"lollipop"` or `"boxplot"`.
#' @param palette Optional named or positional colors for `reference` and
#'   `comparison`, or one catalog selector (`"color1"` through `"color10"`).
#' @param output Return the plot, the complete statistics table, or both.
#' @param ... Named controls such as `top_n`, `use_fdr`, `p_threshold` and
#'   `title`. `label` controls both lollipop and boxplot annotations:
#'   `"effect"`, `"p"`, `"fdr"` or `"none"`. P or BH q labels require a tested
#'   saved contrast. `use_fdr = TRUE` is the default for significance shading;
#'   set `FALSE` for raw p values.
#'   Gene plots show saved BH q values by default because [ps_find_markers()]
#'   ordinarily tests all retained expressed genes. The saved adjustment scope
#'   may instead declare a fixed selected family; displaying fewer genes never
#'   changes that family. Pathway and phenotype plots retain raw p values as
#'   exploratory display defaults; formal conclusions across multiple hypotheses
#'   require a declared multiple-testing strategy.
#'   Effect labels and dot sizes use Hedges' g for fewer than six units per
#'   group (paired g_z for fewer than six pairs), otherwise Cohen's d/d_z.
#'   Both point estimates target the population standardized effect. Returned
#'   95% noncentral-t intervals assume normality and, for unpaired effects,
#'   equal variances; they are not scaled by the Hedges correction.
#' @return A plot, a statistics table, or `list(plot, table)` according to
#'   `output`. The plot also retains the complete table in `ps_data`.
#' @details The plotted expression is on the saved fitting scale. The axis names the
#' recorded transformation when available. With bulk input, the fitted expression
#' alone cannot identify whether the original input was CPM or TPM. The stored
#' adjustment family is unchanged by plotting. Tested genes are ranked by
#' ascending p value, breaking ties by decreasing absolute mean difference.
#' Without a test, genes are ranked by decreasing absolute mean difference.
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
#'   pathway <- ps_pathways(fit, "known")[[1L]]
#'   markers <- ps_find_markers(fit, metadata, group.by = "group",
#'     group.1 = "d0.5",
#'     group.2 = "d0", pathway = pathway, method = "none")
#'   p <- ps_gene_plot(markers, pathway = pathway, label = "none")
#'   if (capabilities("cairo")) {
#'     file <- tempfile(fileext = ".pdf")
#'     ggplot2::ggsave(file, p, device = grDevices::cairo_pdf)
#'     unlink(file)
#'   }
#' }
ps_gene_plot <- function(markers, pathway = NULL, genes = NULL,
                         type = c("lollipop", "boxplot"),
                         palette = NULL,
                         output = c("plot", "table", "both"), ...) {
  .ps_fm_validate_markers(markers)
  dots <- .ps_fap_check_extra_options(
    list(...), c("top_n", "title", "use_fdr", "p_threshold", "label"),
    "ps_gene_plot"
  )
  type <- match.arg(type)
  output <- match.arg(output)
  use_fdr <- dots$use_fdr %||% TRUE
  p_threshold <- dots$p_threshold %||% 0.05
  label <- match.arg(dots$label %||% "effect", c("effect", "p", "fdr", "none"))
  if (!is.logical(use_fdr) || length(use_fdr) != 1L || is.na(use_fdr) ||
      !is.numeric(p_threshold) || length(p_threshold) != 1L ||
      !is.finite(p_threshold) || p_threshold <= 0 || p_threshold >= 1) {
    stop("Invalid gene-plot significance controls in '...'.", call. = FALSE)
  }
  settings <- markers$settings
  pathway <- pathway %||% settings$pathway
  if (is.null(pathway)) stop("Choose a pathway from the fitted gene sets.", call. = FALSE)
  genes <- .ps_fm_select_marker_genes(markers$pathway_registry, markers$expression, pathway, genes)
  if (settings$adjustment_scope == "selected" &&
      !all(genes %in% settings$adjustment_family)) {
    stop("Requested plot genes are outside the saved selected testing family; recompute the contrast with the intended family.", call. = FALSE)
  }
  reference <- settings$reference
  comparison <- settings$comparison
  paired_by <- settings$paired_by
  test <- settings$method
  tab <- markers$table[markers$table$gene %in% genes, , drop = FALSE]
  tab <- tab[match(genes, tab$gene), , drop = FALSE]
  tab$direction[which(tab$delta == 0)] <- "No difference"
  tab$multiple_testing <- if (test == "none") "none" else if (use_fdr) "BH q" else "raw_p"
  tab <- .ps_es_choose_display_effect(tab)
  top_n <- dots$top_n %||% min(30L, nrow(tab))
  if (!.ps_u_is_positive_integer(top_n)) {
    stop("top_n must be one positive integer.", call. = FALSE)
  }
  top_n <- as.integer(top_n)
  if (test == "none") {
    ord <- order(-abs(tab$delta), na.last = TRUE)
    ranking <- "Ranked by decreasing absolute mean difference."
  } else {
    ord <- order(tab$p_value, -abs(tab$delta), na.last = TRUE)
    ranking <- "Ranked by increasing p, then decreasing absolute mean difference."
  }
  plot_tab <- utils::head(tab[ord, , drop = FALSE], top_n)
  plot_tab$gene <- factor(plot_tab$gene, levels = rev(plot_tab$gene))
  plot_tab$direction <- ifelse(plot_tab$delta >= 0, comparison, reference)
  zero <- which(plot_tab$delta == 0)
  default_pair <- stats::setNames(
    c("#78ABC5", "#B85C7A"), c(reference, comparison)
  )
  pal <- .ps_ph_palette_for(
    c(reference, comparison), palette, default = default_pair
  )
  sig_value <- if (use_fdr) plot_tab$q_value else plot_tab$p_value
  plot_tab$significance <- factor(
    if (test == "none") ifelse(plot_tab$status == "estimable", "effect_only", "not_evaluable") else
      ifelse(plot_tab$status != "estimable" | !is.finite(sig_value), "not_evaluable",
             ifelse(sig_value < p_threshold, "significant", "not_significant")),
    levels = c("significant", "not_significant", "not_evaluable", "effect_only")
  )
  effect_symbol <- if (tab$display_effect_metric[1] == "hedges_g") "g" else "d"
  effect_name <- if (effect_symbol == "g") "Hedges' g" else "Cohen's d"
  if (!is.null(paired_by)) effect_name <- paste("Paired", effect_name)
  if (test == "none" && label %in% c("p", "fdr")) {
    stop("P or BH q labels require a tested saved contrast. Use label='effect' or 'none'.",
         call. = FALSE)
  }
  plot_tab$display_label <- switch(
    label,
    effect = ifelse(is.finite(plot_tab$display_effect),
                    sprintf(paste0(effect_symbol, "=%.2f"), plot_tab$display_effect),
                    paste0(effect_symbol, "=NE")),
    p = ifelse(is.finite(plot_tab$p_value),
               paste0("p=", .ps_ph_format_pvalue(plot_tab$p_value)), "p=NE"),
    fdr = ifelse(is.finite(plot_tab$q_value),
                 paste0("BH q=", .ps_ph_format_pvalue(plot_tab$q_value)), "BH q=NE"),
    none = ""
  )
  axis_label <- switch(settings$plot_scale,
    input_CPM_or_TPM_then_log2_plus_1 = "Expression (log2 scale)",
    input_prelogged_CPM_or_TPM_no_retransform = "Expression (log2 scale)",
    raw_count_sum_then_log2_CPM_plus_1 = "Expression, log2(CPM + 1)",
    raw_count_pseudobulk_sum_then_log2_CPM_plus_1 = "Expression, log2(CPM + 1)",
    raw_count_projection = "Expression, log2(CPM + 1)",
    "Expression")
  method_label <- switch(settings$effective_method, limma = "limma-trend (robust)",
    edger = "edgeR quasi-likelihood test",
    wilcoxon = if (is.null(paired_by)) "Wilcoxon rank-sum test" else "Wilcoxon signed-rank test",
    welch_t = "Welch's t test", paired_t = "paired t test", settings$effective_method)
  span <- diff(range(c(0, plot_tab$delta[is.finite(plot_tab$delta)])))
  padding <- if (span > 0) .06 * span else .06
  plot_tab$label_x <- plot_tab$delta + ifelse(plot_tab$delta >= 0, padding, -padding)
  plot_tab$label_hjust <- ifelse(plot_tab$delta >= 0, 0, 1)
  contrast_label <- paste(comparison, "\u2212", reference)
  basis <- if (type == "boxplot" && label == "p") "unadjusted p" else
    if (type == "boxplot" && label == "fdr") "BH q" else
      if (use_fdr) "BH q" else "unadjusted p"
  subtitle <- if (test == "none") contrast_label else paste(contrast_label, method_label, basis, sep = ", ")
  if (test != "none" && nchar(subtitle, type = "width") > 70L) {
    subtitle <- paste(contrast_label, paste(method_label, basis, sep = ", "), sep = "\n")
  }
  gene_title <- paste(
    strwrap(dots$title %||% paste0("Genes in ", .ps_ph_short_component_names(pathway)), width = 58L),
    collapse = "\n"
  )

  if (type == "lollipop") {
    colours <- .ps_ph_neutral_colour(pal, plot_tab$direction, zero, reference, comparison)
    pal <- colours$palette
    plot_tab$direction <- colours$direction
    colour_labels <- colours$labels
    drawn <- plot_tab
    drawn$display_label <- switch(
      label,
      effect = ifelse(is.finite(plot_tab$display_effect),
                      paste0(effect_symbol, " = ", .ps_ph_format_fixed(plot_tab$display_effect)), ""),
      p = ifelse(is.finite(plot_tab$p_value), paste0("p = ", .ps_ph_format_pvalue(plot_tab$p_value)), ""),
      fdr = ifelse(is.finite(plot_tab$q_value),
        paste0("BH q = ", .ps_ph_format_pvalue(plot_tab$q_value)), ""),
      none = ""
    )
    opacity <- if (test == "none") {
      ifelse(plot_tab$status == "estimable" & plot_tab$effect_status == "estimable", 1, .18)
    } else NULL
    p <- ggplot2::ggplot(plot_tab, ggplot2::aes(x = .data$delta, y = .data$gene)) +
      .ps_ph_effect_layer(
        ggplot2::geom_segment,
        ggplot2::aes(x = 0, xend = .data$delta, yend = .data$gene,
                     colour = .data$direction, alpha = .data$significance),
        opacity, linewidth = .95
      ) +
      .ps_ph_effect_layer(
        ggplot2::geom_point,
        ggplot2::aes(colour = .data$direction, alpha = .data$significance,
                     size = .data$effect_point_size),
        opacity
      ) +
      ggplot2::geom_text(
        data = drawn,
        ggplot2::aes(x = .data$label_x, hjust = .data$label_hjust,
                     label = .data$display_label), colour = "#20242B",
        size = 2.4
      ) +
      ggplot2::scale_x_continuous(
        expand = ggplot2::expansion(mult = c(.20, .20)), labels = .ps_ph_format_number
      ) +
      ggplot2::scale_colour_manual(values = pal, labels = colour_labels,
        guide = if (length(unique(plot_tab$direction)) > 1L) ggplot2::guide_legend(
          nrow = .ps_ph_legend_rows(reference, comparison),
          override.aes = list(size = 2.5)) else "none") +
      { if (test != "none") ggplot2::scale_alpha_manual(
        values = c(significant = 1, not_significant = .35, not_evaluable = .18, effect_only = 1),
        labels = c(significant = paste0("< ", .ps_ph_format_pvalue(p_threshold)),
                   not_significant = paste0("\u2265 ", .ps_ph_format_pvalue(p_threshold)),
                   not_evaluable = "Not evaluable")
      ) } +
      ggplot2::scale_size_continuous(name = paste0("|", effect_name, "|"),
        range = c(2, 5), breaks = .ps_ph_size_legend_breaks, labels = .ps_ph_size_labels,
        limits = if (all(plot_tab$effect_point_size == 0)) c(0, 1) else NULL,
        guide = "legend") +
      ggplot2::geom_vline(
        xintercept = 0, linetype = 2, colour = "grey50", linewidth = .3
      ) +
      ggplot2::labs(
        x = if (axis_label == "Expression") "Mean expression difference" else
          "Mean expression difference (log2)",
        y = NULL, colour = NULL,
        alpha = if (use_fdr) "BH q" else "Unadjusted p",
        title = gene_title, subtitle = subtitle
      ) + .ps_ph_plot_theme() +
      ggplot2::theme(plot.title.position = "plot", legend.location = "plot",
                     legend.box = "vertical", legend.box.just = "left",
                     legend.box.spacing = grid::unit(.65, "mm"))
  } else {
    selected_genes <- as.character(plot_tab$gene)
    box <- markers$long[markers$long$feature %in% selected_genes, , drop = FALSE]
    names(box)[names(box) == "feature"] <- "gene"
    box$gene <- factor(box$gene, levels = rev(levels(plot_tab$gene)))
    box$group <- factor(box$group, levels = c(reference, comparison))
    annotation <- do.call(rbind, lapply(selected_genes, function(gene) {
      vals <- box$expression[as.character(box$gene) == gene]
      vals <- vals[is.finite(vals)]
      ymax <- if (length(vals)) max(vals) else 0
      yrange <- if (length(vals) >= 2L) diff(range(vals)) else 0
      row <- tab[tab$gene == gene, , drop = FALSE]
      value <- if (label == "fdr") row$q_value else row$p_value
      effect <- row$display_effect
      data.frame(
        gene = gene, y = ymax + max(.08 * yrange, .04 * max(abs(ymax), 1)),
        label = switch(label,
          effect = if (is.finite(effect)) paste0(effect_symbol, " = ", .ps_ph_format_fixed(effect)) else "",
          p = if (is.finite(value)) paste0("p = ", .ps_ph_format_pvalue(value)) else "",
          fdr = if (is.finite(value)) paste0("BH q = ", .ps_ph_format_pvalue(value)) else "",
          none = ""),
        stringsAsFactors = FALSE
      )
    }))
    annotation$gene <- factor(annotation$gene, levels = levels(box$gene))
    point_position <- if (is.null(paired_by)) {
      ggplot2::position_jitter(width = .11, height = 0, seed = 1)
    } else {
      ggplot2::position_identity()
    }
    p <- ggplot2::ggplot(
      box, ggplot2::aes(x = .data$group, y = .data$expression,
                        colour = .data$group, fill = .data$group)
    ) +
      { if (!is.null(paired_by)) ggplot2::geom_line(
        ggplot2::aes(group = .data$pair), colour = "#B8BEC7",
        linewidth = .3, alpha = .55
      ) } +
      ggplot2::geom_boxplot(
        outlier.shape = NA, width = .58, linewidth = .45, alpha = .18
      ) +
      ggplot2::geom_point(
        position = point_position,
        size = 1.35, alpha = .65
      ) +
      ggplot2::facet_wrap(
        ~gene, scales = "free_y", ncol = min(4L, length(selected_genes))
      ) +
      { if (label != "none") ggplot2::geom_text(
        data = annotation,
        ggplot2::aes(x = 1.5, y = .data$y, label = .data$label),
        inherit.aes = FALSE, size = 2.5, fontface = "bold"
      ) } +
      ggplot2::scale_colour_manual(values = pal, drop = FALSE) +
      ggplot2::scale_fill_manual(values = pal, drop = FALSE) +
      ggplot2::scale_y_continuous(labels = .ps_ph_format_number) +
      ggplot2::labs(
        x = NULL, y = axis_label,
        colour = NULL,
        title = gene_title, subtitle = subtitle
      ) + .ps_ph_plot_theme() +
      ggplot2::theme(legend.position = "none")
    label_width <- max(nchar(c(reference, comparison), type = "width"))
    if (label_width > 8L) {
      angle <- if (label_width > 13L) 90 else 65
      p <- p + ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = angle, hjust = 1)
      )
      attr(p, "ps_group_label_cm") <- .11 * label_width
    }
  }
  p <- p + ggplot2::labs(caption = ranking)
  plot_tab$direction[zero] <- "No difference"
  attr(p, "ps_data") <- tab
  attr(p, "ps_plot_data") <- plot_tab
  attr(p, "ps_incomplete_pairs") <- markers$incomplete_pairs
  attr(p, "ps_contrast") <- paste0(comparison, " - ", reference)
  .ps_ph_return_plot(p, tab, output)
}

#################################################
############## Shared plot helpers ##############
#################################################

# A fixed width per discrete group keeps the bar-to-gap ratio constant when
# the device is wide. Additional groups receive more space at the same scale.
.ps_stack_facet <- ggplot2::ggproto("FacetPsStack", ggplot2::FacetNull,
  draw_panels = function(self, ...) {
    table <- ggplot2::ggproto_parent(ggplot2::FacetNull, self)$draw_panels(...)
    column <- unique(table$layout$l[table$layout$name == "panel"])
    table$widths[column] <- grid::unit(self$panel_inches, "inches")
    if (!is.null(self$outer_height)) {
      row <- unique(table$layout$t[table$layout$name == "panel"])
      device <- grDevices::dev.size("in")[2L]
      canvas <- min(device, max(self$recommended_height, .75 * device))
      table$heights[row] <- grid::unit(max(.12, canvas - self$outer_height), "inches")
    }
    table
  }
)

.ps_po_prepare_overview_data <- function(psobj, source_matrix, metadata, group, caller, analysis) {
  if (is.null(group) || !is.character(group) || length(group) != 1L ||
      is.na(group) || !nzchar(group)) {
    stop("group.by must explicitly name one metadata column.", call. = FALSE)
  }
  if (is.null(source_matrix) || is.null(rownames(source_matrix)) ||
      !nrow(source_matrix) || anyNA(rownames(source_matrix)) ||
      any(!nzchar(rownames(source_matrix))) ||
      anyDuplicated(rownames(source_matrix))) {
    stop("The requested view lacks verified unit IDs.", call. = FALSE)
  }
  matrix <- as.matrix(source_matrix)
  meta <- .ps_ph_metadata_for_units(
    psobj, metadata, rownames(matrix), group, caller,
    analysis = analysis
  )
  roles <- .ps_ph_roles_for_matrix(psobj, colnames(matrix))
  unknown <- names(roles)[roles == "unknown"]
  list(matrix = matrix, meta = meta, roles = roles, hidden_components = list(unknown = unknown))
}

.ps_ph_format_number <- function(x) {
  out <- vapply(x, function(v) format(v, trim = TRUE, scientific = FALSE,
                                      drop0trailing = TRUE), character(1), USE.NAMES = FALSE)
  gsub("-", "\u2212", out, fixed = TRUE)
}

.ps_ph_format_fixed <- function(x, digits = 2L) {
  rounded <- round(x, digits)
  rounded[is.finite(rounded) & rounded == 0] <- 0
  gsub("-", "\u2212", sprintf("%.*f", digits, rounded), fixed = TRUE)
}

.ps_ph_format_pvalue <- function(x) {
  vapply(signif(x, 2L), function(value) {
    if (!is.finite(value)) return("NE")
    if (value == 0) return("0")
    if (value < .001)
      return(gsub("-", "\u2212", formatC(value, digits = 1L, format = "e"), fixed = TRUE))
    formatC(value, digits = max(0L, 1L - floor(log10(value))), format = "f")
  }, character(1), USE.NAMES = FALSE)
}

.ps_ph_return_plot <- function(plot, table, output = c("plot", "table", "both")) {
  output <- match.arg(output)
  if (output == "plot") return(plot)
  if (output == "table") return(table)
  list(plot = plot, table = table)
}

.ps_ph_short_component_names <- function(components) {
  labels <- .ps_rmar_market_labels(components, "pretty")
  stats::setNames(labels, components)
}

.ps_ph_wrap_labels <- function(labels, width) {
  width <- max(width, 2L)
  long <- which(nchar(labels, type = "width") > width)
  labels[long] <- vapply(labels[long], function(label) {
    lines <- character()
    while (nchar(label, type = "width") > width) {
      # Count display columns, then break at the last word or ID boundary.
      line <- strtrim(label, width)
      next_char <- nchar(line) + 1L
      if (substr(label, next_char, next_char) != " ") {
        line <- sub("([ _])[^ _]*$", "\\1", line)
      }
      lines <- c(lines, trimws(line, "right"))
      label <- trimws(substring(label, nchar(line) + 1L), "left")
    }
    paste(c(lines, label), collapse = "\n")
  }, character(1))
  labels
}

.ps_ph_pathway_labels <- function(ids, width = 25L) {
  .ps_ph_wrap_labels(.ps_ph_short_component_names(ids), width)
}

.ps_ph_legend_rows <- function(reference, comparison) {
  if (sum(nchar(c(reference, comparison), type = "width")) > 44L) 2L else 1L
}

.ps_ph_metadata_for_units <- function(psobj, metadata, unit_ids, columns,
                                   caller, analysis = FALSE) {
  if (is.null(metadata)) {
    metadata <- if (analysis) psobj$analysis_metadata else psobj$metadata
  }
  if (!is.data.frame(metadata) || is.null(rownames(metadata)) ||
      anyDuplicated(rownames(metadata))) {
    stop(caller, "() needs metadata with unique row names.", call. = FALSE)
  }
  .ps_cg_check_columns(metadata)
  if (analysis) {
    .ps_cg_check_columns(psobj$analysis_metadata)
    if (identical(psobj$fit_type, "pseudobulk")) .ps_cg_check_columns(psobj$metadata)
  }
  missing_columns <- setdiff(columns, colnames(metadata))
  if (length(missing_columns)) {
    stop(caller, "(): metadata is missing column(s): ",
         paste(missing_columns, collapse = ", "), ".", call. = FALSE)
  }
  if (all(unit_ids %in% rownames(metadata))) {
    return(metadata[unit_ids, , drop = FALSE])
  }
  membership <- psobj$membership
  if (!analysis || is.null(membership) || is.null(names(membership)) ||
      !all(names(membership) %in% rownames(metadata))) {
    stop(caller, "(): metadata row names do not cover the plotted units.",
         call. = FALSE)
  }
  cells_by_unit <- split(names(membership), membership)
  identities <- .ps_iu_identity_columns(metadata)
  rows <- lapply(unit_ids, function(unit) {
    cells <- cells_by_unit[[unit]]
    if (!length(cells)) return(NULL)
    vals <- lapply(columns, function(column) {
      x <- metadata[cells, column, drop = TRUE]
      if (!is.numeric(x)) x <- as.character(x)
      if (column %in% identities) x <- x[.ps_iu_has_id(.ps_iu_trim_id(x), column)]
      x <- unique(x[!is.na(x)])
      if (length(x) > 1L) {
        stop(
          caller, "(): metadata column '", column,
          "' is not unique within analysis unit '", .ps_iu_unit_label(psobj, unit),
          "'. For label-varying single-cell comparisons, use ",
          "ps_fit_pseudobulk(label_column=...).", call. = FALSE
        )
      }
      x[1L]
    })
    names(vals) <- columns
    as.data.frame(vals, stringsAsFactors = FALSE, check.names = FALSE)
  })
  if (any(vapply(rows, is.null, logical(1)))) {
    stop(caller, "(): at least one analysis unit has no metadata-linked cells.",
         call. = FALSE)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- unit_ids
  out
}

.ps_ph_check_units <- function(psobj, meta, metadata, group = NULL,
                               reference = NULL, comparison = NULL, paired_by = NULL) {
  check_units <- function(input, recorded_cell_columns = character()) {
    .ps_iu_check_inference_units(psobj, input, group, reference, comparison, paired_by,
                                 recorded_cell_columns)
  }
  if (!identical(psobj$fit_type, "pseudobulk") || is.null(names(psobj$membership))) {
    return(check_units(meta))
  }

  # A table containing only group labels must not hide a recorded donor.
  pair <- if (!is.null(paired_by)) as.character(meta[[paired_by]])
  supplied <- .ps_ph_unit_ids(psobj, meta, metadata, pair)
  if (!is.null(supplied$issue)) {
    return(list(eligible = FALSE, reason = supplied$issue, detail = supplied$detail))
  }
  check <- check_units(supplied$data)
  if (!check$eligible) return(check)
  recorded <- .ps_ph_recorded_ids(psobj, meta, metadata, pair)
  if (!is.null(recorded$issue)) {
    return(list(eligible = FALSE, reason = recorded$issue, detail = recorded$detail))
  }
  if (!ncol(recorded$data)) return(check)

  # Check the saved identities against the original grouping and pairing.
  psobj$analysis_metadata <- psobj$analysis_metadata[rownames(meta), , drop = FALSE]
  psobj$analysis_metadata[names(recorded$data)] <- recorded$data
  check_units(meta, names(recorded$data))
}

.ps_ph_recorded_ids <- function(psobj, meta, metadata, pair) {
  supplied <- .ps_iu_identity_columns(metadata)
  ids <- intersect(supplied, c("sample_id", "patient_id"))
  units <- rownames(meta)

  # Keep checking recorded IDs while either column still contains sample labels.
  if (length(ids) && "sample_id" %in% names(psobj$analysis_metadata) &&
      all(units %in% rownames(metadata))) {
    samples <- .ps_iu_trim_id(psobj$analysis_metadata[units, "sample_id"])
    copied <- vapply(metadata[units, ids, drop = FALSE],
                     \(x) any(.ps_iu_trim_id(x) == samples, na.rm = TRUE), logical(1))
    supplied <- setdiff(supplied, ids[copied])
  }
  # Fill missing IDs, but never split a recorded donor across independent units.
  mapped <- .ps_ph_unit_ids(psobj, meta[0], psobj$metadata, pair, supplied,
                            recorded = TRUE)
  if (!is.null(mapped$issue)) return(mapped)
  recorded <- mapped$data
  replaced <- intersect(names(recorded), supplied)
  repeated <- vapply(recorded[replaced], \(ids) anyDuplicated(ids[!is.na(ids)]) > 0L, logical(1))
  list(data = recorded[setdiff(names(recorded), replaced[!repeated])])
}

.ps_ph_unit_ids <- function(psobj, meta, cells, pair, replacements = character(),
                            recorded = FALSE) {
  membership <- psobj$membership
  units <- rownames(meta)
  if (!is.null(pair)) units <- units[.ps_u_has_pair_id(pair)]
  membership <- membership[membership %in% units]
  index <- match(names(membership), rownames(cells))
  if (anyNA(index)) {
    if (!recorded || !length(.ps_iu_identity_columns(cells))) return(list(data = meta))
    # Some older objects store one metadata row per unit instead of per cell.
    if (any(!is.na(index)) || !.ps_iu_covers_units(cells, units)) {
      return(list(issue = "unverified_analysis_identity"))
    }
    membership <- units
    index <- match(units, rownames(cells))
  }
  unit <- match(membership, rownames(meta))
  for (name in setdiff(.ps_iu_identity_columns(cells), names(meta))) {
    ids <- .ps_iu_trim_id(cells[[name]])[index]
    known <- .ps_iu_has_id(ids, name)
    map <- unique(data.frame(unit = unit[known], id = ids[known]))
    # Check coverage before allowing multiple libraries within a pooled unit.
    sample_id <- .ps_iu_sample_column(name)
    if (sample_id && !name %in% replacements && !all(units %in% rownames(meta)[map$unit])) {
      missing <- setdiff(units, rownames(meta)[map$unit])
      source <- if (recorded) "cells" else "supplied"
      return(list(issue = paste0("missing_", name),
                  detail = .ps_iu_missing_sample(psobj, name, missing[1L], source)))
    }
    duplicate <- anyDuplicated(map$unit)
    if (!duplicate) {
      meta[[name]] <- map$id[match(seq_len(nrow(meta)), map$unit)]
      next
    }

    # A donor conflict cannot be repaired by assigning a new label to the pool.
    if (!sample_id) {
      pooled <- rownames(meta)[map$unit[duplicate]]
      id <- if (name == "donor") "donor" else paste0("ID in the ", name, " column")
      detail <- paste0("Unit ", .ps_iu_unit_label(psobj, pooled), " contains more than one ", id,
                       " and cannot be tested as an independent sample.")
      return(list(issue = paste0("mixed_", name, "_within_unit"), detail = detail))
    }
    # A unit may pool libraries, but each library belongs to a single unit or pair.
    paired <- !is.null(pair)
    if ((!paired && anyDuplicated(map$id)) ||
        (paired && .ps_iu_multiple_pairs(map$id, pair[map$unit]))) {
      issue <- if (paired) paste0(name, "_maps_to_multiple_pairs") else paste0("repeated_", name)
      source <- if (recorded) "cells" else "supplied"
      return(list(issue = issue, detail = .ps_iu_sample_conflict(name, source, paired)))
    }
  }
  list(data = meta)
}

.ps_ph_roles_for_matrix <- function(psobj, columns) {
  roles <- psobj$component_roles
  if (is.null(roles)) roles <- .ps_fap_read_component_roles(psobj$fit, columns)
  roles <- roles[columns]
  roles[is.na(roles)] <- "other"
  .ps_fap_limit_unknown_roles(psobj$fit, roles)
}

.ps_ph_group_summary <- function(matrix, meta, group) {
  group_value <- meta[[group]]
  groups <- .ps_iu_as_id(group_value)
  group_levels <- if (is.factor(group_value)) {
    base::levels(group_value)[base::levels(group_value) %in% groups[!is.na(groups)]]
  } else {
    unique(groups[!is.na(groups)])
  }
  out <- do.call(rbind, lapply(group_levels, function(level) {
    idx <- !is.na(groups) & groups == level
    data.frame(
      group = level, feature = colnames(matrix),
      mean = colMeans(matrix[idx, , drop = FALSE], na.rm = TRUE),
      n = colSums(is.finite(as.matrix(matrix[idx, , drop = FALSE]))),
      stringsAsFactors = FALSE
    )
  }))
  out$group <- factor(out$group, levels = group_levels)
  out
}
