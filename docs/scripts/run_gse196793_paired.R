#!/usr/bin/env Rscript
# Close only the devices opened for this export.
.tutorial_graph2ppt <- function(...) {
  before <- grDevices::dev.list()
  scratch <- tempfile(fileext = ".pdf")
  on.exit({
    for (device in setdiff(grDevices::dev.list(), before)) grDevices::dev.off(device)
    if (file.exists(scratch)) unlink(scratch)
  })
  if (capabilities("cairo")) grDevices::cairo_pdf(scratch)
  else grDevices::pdf(file = NULL)
  export::graph2ppt(...)
}

# Save pinned_hallmark_symbol.rds beside this script.
# Rscript run_gse196793_paired.R OUTPUT_DIR MAP_CSV [RAW_DOWNLOAD_CACHE]
# Rscript run_gse196793_paired.R --render-only FIT_DIR OUTPUT_DIR [MARKERS_RDS]
args <- commandArgs(trailingOnly = TRUE)
render_only <- length(args) > 0L && args[[1L]] == "--render-only"
expected <- if (render_only) c(3L, 4L) else c(2L, 3L)
if (!length(args) %in% expected) {
  stop(paste(
    "Usage: Rscript run_gse196793_paired.R OUTPUT_DIR MAP_CSV [RAW_DOWNLOAD_CACHE]",
    "   or: Rscript run_gse196793_paired.R --render-only FIT_DIR OUTPUT_DIR [MARKERS_RDS]",
    sep = "\n"
  ), call. = FALSE)
}
invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
suppressPackageStartupMessages({
  library(PathwaySpectra)
  library(ggplot2)
})
options(timeout = 600)
target <- "HALLMARK_INTERFERON_GAMMA_RESPONSE"
genes <- c("IRF1", "CXCL10", "STAT1")
if (render_only) {
  fit_dir <- args[[2L]]
  out <- args[[3L]]
  markers_file <- if (length(args) == 4L) args[[4L]] else NULL
  psobj <- readRDS(file.path(fit_dir, "ps_result.rds"))
  metadata <- read.csv(file.path(fit_dir, "aligned_metadata.csv"), colClasses = "character",
    check.names = FALSE)
  input <- file.path(fit_dir, "paired_linear_TMM_CPM.rds")
  source_genes <- if (file.exists(input)) nrow(readRDS(input)) else NA_integer_
  dataset <- "Saved GSE196793 paired Symbol fit"
} else {
  out <- args[[1L]]
  if (file.exists(out)) stop("Choose a new output directory: ", out)
  map_file <- args[[2L]]
  cache <- if (length(args) == 3L) args[[3L]] else file.path(out, "download")
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  source(file.path(dirname(script), "prepare_gse196793_paired.R"), encoding = "UTF-8")
  input_dir <- file.path(out, "inputs")
  prepare_gse196793_paired(input_dir, map_file, cache)

  # Read the paired counts and sample information.
  counts <- as.matrix(read.csv(file.path(input_dir, "expression.csv"),
    row.names = 1, check.names = FALSE))
  source_genes <- nrow(counts)
  metadata <- read.csv(file.path(input_dir, "metadata.csv"), colClasses = "character",
    check.names = FALSE)

  # Put the sample information in the same order as the expression matrix columns.
  metadata <- metadata[match(colnames(counts), metadata$sample_id), , drop = FALSE]
  rownames(metadata) <- metadata$sample_id

  # Fit both visits together using linear TMM CPM.
  exp <- edgeR::cpm(edgeR::calcNormFactors(edgeR::DGEList(counts)))
  hallmark <- readRDS(file.path(dirname(script), "pinned_hallmark_symbol.rds"))
  psobj <- ps_fit_bulk(exp, gene_sets = hallmark, species = "human", log = TRUE)
  saveRDS(psobj, file.path(out, "ps_result.rds"))
  saveRDS(exp, file.path(out, "paired_linear_TMM_CPM.rds"))
  write.csv(metadata, file.path(out, "aligned_metadata.csv"), row.names = FALSE)
  markers_file <- NULL
  dataset <- "GSE196793 paired Symbol fit from GEO HTSeq counts"
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (d in c("figures", "tables")) dir.create(file.path(out, d), showWarnings = FALSE)
rownames(metadata) <- metadata$sample_id

write_table <- function(x, name) {
  for (nm in names(x)) if (is.list(x[[nm]]))
    x[[nm]] <- vapply(x[[nm]], paste, character(1), collapse = ";")
  write.csv(x, file.path(out, "tables", paste0(name, ".csv")), row.names = FALSE)
}
save_view <- function(view, name, width = 5, height = 3.9) {
  p <- if (inherits(view, "ggplot")) view else view$plot
  tab <- if (inherits(view, "ggplot")) attr(view, "ps_data", exact = TRUE) else view$table
  if (is.data.frame(tab)) write_table(tab, name)
  if (is.data.frame(p$data) && nrow(p$data)) write_table(p$data, paste0(name, "_display"))
  stem <- file.path(out, "figures", name)
  set.seed(1L)
  ggplot2::ggsave(paste0(stem, ".png"), p, width = width, height = height, dpi = 600,
    device = ragg::agg_png, bg = "white")
  set.seed(1L)
  ggplot2::ggsave(paste0(stem, ".pdf"), p, width = width, height = height,
    device = grDevices::cairo_pdf, bg = "white")
  if (requireNamespace("export", quietly = TRUE)) {
    set.seed(1L)
    .tutorial_graph2ppt(x = p, file = paste0(stem, ".pptx"), width = width,
      height = height, vector.graphic = TRUE, upscale = FALSE, paper = "A4", orient = "portrait", append = FALSE)
  }
}


# Plot Activity and the paired visit difference.
pathway <- ps_pathway_plot(psobj, metadata, group.by = "visit", group.1 = "Day3", group.2 = "Pre",
  paired_by = "participant_id", type = "lollipop", diff_stat = "mean", top_n = 16, use_fdr = FALSE)
save_view(pathway, "paired_pathways", 5.5, 5.2)
delta <- ps_pathway_plot(psobj, metadata, group.by = "visit", group.1 = "Day3", group.2 = "Pre",
  paired_by = "participant_id", pathways = target, type = "delta", plot_type = "boxplot")
save_view(delta, "paired_ifng_delta")

allocation <- ps_market_plot(psobj, metadata, group.by = "visit", group.1 = "Day3", group.2 = "Pre",
  alpha = FALSE, top_per_quadrant = 1, label_unknown_top_n = 0,
  label_pathways = target, output = "both")
save_view(allocation, "paired_alloplot", 5.4, 4.6)
common <- ps_market_plot(psobj, metadata, group.by = "visit", group.1 = "Day3", group.2 = "Pre",
  alpha = TRUE, top_per_quadrant = 1, label_unknown_top_n = 0,
  label_pathways = target, output = "both")
# Leave space for the last tick label at the right edge.
common$plot <- common$plot + ggplot2::theme(plot.margin = ggplot2::margin(3, 10, 3, 3, unit = "pt"))
save_view(common, "paired_common_alpha", 5.4, 4.2)
loo <- ps_alpha_exclude_target(psobj, metadata, group.by = "visit", group.1 = "Day3", group.2 = "Pre",
  target = target, output = "both")
save_view(loo, "paired_target_loo")

if (is.null(markers_file)) {
  markers <- ps_find_markers(psobj, metadata, group.by = "visit", group.1 = "Day3", group.2 = "Pre",
    paired_by = "participant_id", method = "wilcoxon", wilcoxon_exact = FALSE, pathway = target)
} else {
  markers <- readRDS(markers_file)
  expr <- psobj$analysis_expression
  settings <- markers$settings
  contrast <- c(settings$method, settings$group, settings$reference, settings$comparison,
    settings$paired_by, settings$pathway)
  if (!identical(contrast, c("wilcoxon", "visit", "Pre", "Day3", "participant_id", target)) ||
      !isFALSE(markers$provenance$test_config$requested_exact) ||
      !identical(rownames(markers$metadata), rownames(metadata)) ||
      !identical(as.character(markers$metadata$participant_id), metadata$participant_id) ||
      !identical(as.character(markers$metadata$visit), metadata$visit) ||
      !identical(markers$provenance$input_expression_sha256, digest::digest(expr, algo = "sha256"))) {
    stop("Saved markers must come from the same fit and paired contrast.")
  }
}
gene <- ps_gene_plot(markers, pathway = target, genes = genes, type = "boxplot",
  use_fdr = FALSE, output = "both", label = "p")
save_view(gene, "paired_gene_box", 6.6, 3.9)
saveRDS(markers, file.path(out, "paired_gene_markers.rds"))

known <- ps_pathways(psobj, "known")
on <- metadata[metadata$visit == "Day3", ]
pre <- metadata[metadata$visit == "Pre", ]
pre_ids <- pre$sample_id[match(on$participant_id, pre$participant_id)]
paired_change <- function(mat) {
  data.frame(participant_id = on$participant_id, mat[on$sample_id, known, drop = FALSE] -
    mat[pre_ids, known, drop = FALSE], check.names = FALSE)
}
change <- paired_change(psobj$analysis_activity)
write_table(change, "participant_Activity_delta")
known_share <- ps_known_coefficient_share(psobj)
write_table(paired_change(known_share), "participant_known_share_delta")
write_table(data.frame(sample_id = metadata$sample_id,
  psobj$analysis_activity, check.names = FALSE), "Activity")
write_table(data.frame(sample_id = metadata$sample_id,
  known_share, check.names = FALSE), "known_share_percent")
description <- utils::packageDescription("PathwaySpectra")
revision <- description$RemoteSha
if (is.null(revision)) revision <- description$Revision
if (is.null(revision)) revision <- "Commit not recorded in source archive"
write_table(data.frame(dataset, participants = nrow(on), samples = nrow(metadata),
  input_genes = source_genes, analysis_genes = nrow(psobj$analysis_expression), known = length(known),
  unknown = length(ps_pathways(psobj, "unknown")), PathwaySpectra = as.character(packageVersion("PathwaySpectra")),
  revision = revision,
  median_IFNG_Activity_delta = median(change[[target]]), mean_IFNG_Activity_delta = mean(change[[target]]),
  IFNG_Activity_increase = sum(change[[target]] > 0)), "run_summary")
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
