# Open in RStudio: File > Open File. Run selected lines with Ctrl+Enter.
# Requires an installed PathwaySpectra package.
options(encoding = "UTF-8")
if (.Platform$OS.type == "windows")
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
library(PathwaySpectra)

# Edit these paths or pass them as two arguments to Rscript.
# With no arguments, the file picker is a fallback in interactive R.
plot_args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(plot_args) != 0L && length(plot_args) != 2L)
  stop("Provide two arguments: saved ps_result.rds and its aligned_metadata.csv.", call. = FALSE)
psobj_path <- "ps_result.rds"
metadata_path <- "aligned_metadata.csv"
if (length(plot_args)) {
  psobj_path <- plot_args[[1]]
  metadata_path <- plot_args[[2]]
} else if (interactive()) {
  if (!file.exists(psobj_path)) psobj_path <- file.choose()
  if (!file.exists(metadata_path)) metadata_path <- file.choose()
}
psobj_path <- normalizePath(psobj_path, winslash = "/", mustWork = TRUE)
metadata_path <- normalizePath(metadata_path, winslash = "/", mustWork = TRUE)
psobj <- readRDS(psobj_path)
# Preserve the FIRST identifier column as text (e.g. sample 001 must stay 001).
# All other columns can be automatically numeric, including measured phenotypes.
metadata_header <- names(read.csv(metadata_path, nrows = 0, check.names = FALSE,
                                   fileEncoding = "UTF-8-BOM"))
if (!length(metadata_header)) stop("The metadata file has no columns.")
id_column <- metadata_header[[1]]
metadata <- read.csv(metadata_path, check.names = FALSE, stringsAsFactors = FALSE,
  colClasses = stats::setNames("character", id_column), fileEncoding = "UTF-8-BOM")

# Use the first column as sample or cell IDs.
ids <- metadata[[1]]
if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
  stop("The first metadata column must contain unique nonempty sample/cell IDs.")
rownames(metadata) <- ids
metadata <- metadata[, -1, drop = FALSE]

print(colnames(metadata))

# These defaults select the paired-data exercise. Match all four to your sample
# table for your own fit. Set pair_column <- NULL for independent samples.
group_column <- "visit"
reference_group <- "Pre"
comparison_group <- "Day3"
pair_column <- "participant_id"
if (!group_column %in% names(metadata))
  stop("The selected group column is absent from your metadata.", call. = FALSE)
if (identical(reference_group, comparison_group) ||
    !all(c(reference_group, comparison_group) %in% metadata[[group_column]])) {
  stop("Choose two distinct group labels present in your metadata.", call. = FALSE)
}
if (!is.null(pair_column) && !pair_column %in% names(metadata))
  stop("The pairing column is absent from your metadata.", call. = FALSE)
print(table(metadata[[group_column]], useNA = "ifany"))
known_ids <- ps_pathways(psobj, "known")
if (!length(known_ids)) stop("No Known program was fitted; inspect the fit report.")
print(known_ids)
# Use the first program as an example. Its position does not indicate importance.
pathway_id <- known_ids[[1]]

# Outputs go to a new unique folder beside the selected ps_result.rds.
# The random suffix also prevents overwriting runs started in the same second.
figure_folder <- tempfile(pattern = paste0("PS_figures_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"),
                          tmpdir = dirname(psobj_path))
if (!dir.create(figure_folder, recursive = FALSE, showWarnings = FALSE))
  stop("Could not create a new figure folder beside ps_result.rds. Check write access.")
print(normalizePath(figure_folder, winslash = "/", mustWork = TRUE))

# Save the plot and its source table separately from the fitted object.
save_view <- function(view, name) {
  p <- if (inherits(view, "ggplot")) view else view$plot
  tab <- if (inherits(view, "ggplot")) attr(view, "ps_data", exact = TRUE) else view$table
  if (!inherits(p, "ggplot")) stop("This result has no ggplot; inspect its status first.")
  width <- attr(p, "ps_recommended_width_in", exact = TRUE)
  height <- attr(p, "ps_recommended_height_in", exact = TRUE)
  if (is.null(width)) {
    width <- 9
  }
  if (is.null(height)) height <- 7
  if (inherits(view, "ggplot")) view <- p else view$plot <- p
  saveRDS(view, file.path(figure_folder, paste0(name, ".rds")))
  if (is.data.frame(tab)) {
    csv_tab <- tab
    # GSEA leading-edge genes can be list columns; RDS keeps the exact structure.
    for (column in names(csv_tab)) if (is.list(csv_tab[[column]]))
      csv_tab[[column]] <- vapply(csv_tab[[column]], function(x) paste(x, collapse = ";"), character(1))
    write.csv(csv_tab, file.path(figure_folder, paste0(name, "_table.csv")), row.names = FALSE)
  }
  for (a in c("ps_plot_data", "ps_incomplete_pairs")) {
    extra <- attr(p, a, exact = TRUE)
    if (is.data.frame(extra)) write.csv(extra, file.path(figure_folder, paste0(name, "_", a, ".csv")), row.names = FALSE)
  }
  spatial_info <- attr(p, "ps_spatial_info", exact = TRUE)
  if (!is.null(spatial_info)) saveRDS(spatial_info, file.path(figure_folder, paste0(name, "_spatial_info.rds")))
  ggplot2::ggsave(file.path(figure_folder, paste0(name, ".png")), plot = p,
    width = width, height = height, units = "in", dpi = 600, bg = "white")
  capture.output(sessionInfo(), file = file.path(figure_folder, "sessionInfo.txt"))
  invisible(view)
}

# FIRST FIGURE: select these lines and press Ctrl+Enter.
composition <- ps_overview_plot(psobj, metadata, group.by = group_column,
  type = "composition", top_n = 10, output = "both")
if (interactive()) print(composition$plot)
save_view(composition, "composition")

# For every other supported mode, copy the matching block from:
# docs/en/21-visualization-gallery.html or docs/zh/21-visualization-gallery.html
# Run it below this line so the same metadata, contrast and save helper are used.
