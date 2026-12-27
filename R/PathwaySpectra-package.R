###############################################################
############## Package documentation and imports ##############
###############################################################

#'
#' @details Plot functions named `*_plot` calculate and display a result from
#'   a fitted object. See each function's help for supported input formats and
#'   saved results. Functions beginning with `ps_render_` draw supplied values.
#'   Use [ps_known_coefficient_share()] to get Share for each analysis unit.
#'   For traits, use [ps_phenotype_plot()]. Use [ps_condition_pathway()] to see
#'   which components' coefficient contrasts change when a target is constrained.
#'
#' @section Reading the source code:
#' Start with [ps_fit_bulk()] or [ps_fit_sc()]. See `R/main_analysis.R` for
#' dictionary construction and result assembly, `R/nmf.R` for Unknown modules,
#' and `R/deconvolution.R` for joint fitting. Condition cost, the market and
#' plots are in `R/condition_cost.R`, `R/market.R` and `R/visualization.R`.
#'
#' @keywords internal
#' @useDynLib PathwaySpectra, .registration = TRUE, .fixes = "C_"
#' @importFrom stats setNames quantile sd var
#' @importClassesFrom Matrix dgCMatrix
#' @importFrom utils head
#' @importFrom rlang .data
"_PACKAGE"

# Register names resolved at runtime inside dplyr and ggplot2 data masks.
utils::globalVariables(c(
  "Category", "Group", "NES", "P", "Pathway", "Percentage", "Proportion", "Quadrant",
  "Sample", "association", "avg", "comparison_mean", "component", "contrast", "cv", "d",
  "delta", "direction", "dShare", "dStrength", "display_label", "feature", "gene", "gs_name",
  "idx", "is_unknown", "k", "label", "mean_prop", "mu", "padj", "pathway", "pct_within_cat",
  "quadrant", "se_prop", "total", "reference_mean", "type", "value", "w", "x", "y", "yh",
  "yhat", "yl", ".ps_market_x", ".ps_market_y", ".ps_market_expected", ".ps_market_color",
  ".ps_market_label", ".ps_market_size", ".ps_market_shape", "lower", "upper",
  ".ps_category_label", ".ps_category_ink", ".ps_value", ".ps_item", ".ps_group",
  ".ps_color", ".ps_alpha", ".ps_from", ".ps_to", ".ps_hjust", "abs_r", "cumulative",
  "pathway1", "pathway2", "r"
))
