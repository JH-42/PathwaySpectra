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

# Paired and spatial plots from saved PathwaySpectra fits.
# Rscript scripts/render_native_gallery.R - NEW_OUTPUT_DIR [PAIRED_DIR] [SPATIAL_PSOBJ_RDS] [PAIRED_MARKERS_RDS]
# PAIRED_DIR: the 28-participant GSE196793 Symbol fit from chapter 21 (optional).
# SPATIAL_PSOBJ_RDS: the saved spatial run from run_10x_spatial.R (optional).
# See skipped.txt for panels omitted because inputs are missing.
options(stringsAsFactors = FALSE, encoding = "UTF-8")
if (.Platform$OS.type == "windows")
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
deps <- c("PathwaySpectra", "ggplot2", "digest", "openssl", "ragg")
missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages(library(PathwaySpectra))
revision <- unname(utils::packageDescription("PathwaySpectra", fields = "Revision"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 5L || !identical(args[[1L]], "-")) {
  stop("Use - NEW_OUTPUT_DIR [PAIRED_DIR] [SPATIAL_PSOBJ_RDS] [PAIRED_MARKERS_RDS].", call. = FALSE)
}
out_dir <- args[[2L]]
paired_dir <- if (length(args) >= 3L && nzchar(args[[3]])) args[[3]] else NULL
spatial_file <- if (length(args) >= 4L && nzchar(args[[4]])) args[[4]] else NULL
paired_markers_file <- if (length(args) >= 5L && nzchar(args[[5]])) args[[5]] else NULL
if (is.null(paired_dir) && is.null(spatial_file)) stop("Supply at least one fitted input.")
if (dir.exists(out_dir) || file.exists(out_dir)) stop("Choose a NEW output directory; existing files are protected.")
if (!dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)) stop("Cannot create output directory.")
out_dir <- normalizePath(out_dir, winslash = "/", mustWork = TRUE)
manifest <- list(); inputs <- list(); skipped <- character()
hash <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  as.character(openssl::sha256(con))
}
input_file <- function(label, path) {
  if (!file.exists(path)) stop("Missing ", label, ": ", path)
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  inputs[[length(inputs) + 1L]] <<- data.frame(input = label, file = path, sha256 = hash(path))
  path
}
csv <- function(x, filename) {
  for (nm in names(x)) if (is.list(x[[nm]]))
    x[[nm]] <- vapply(x[[nm]], function(z) paste(z, collapse = ";"), character(1))
  write.csv(x, file.path(out_dir, filename), row.names = FALSE, na = "NA")
}
save_native <- function(view, id, width, height, source, code) {
  p <- if (inherits(view, "ggplot")) view else view$plot
  stack_width <- attr(p, "ps_recommended_width_in", exact = TRUE)
  if (length(stack_width)) width <- stack_width
  stack_height <- attr(p, "ps_recommended_height_in", exact = TRUE)
  if (length(stack_height)) height <- stack_height
  if (!inherits(p, "ggplot")) stop("No native ggplot for ", id, "; inspect its status.")
  tab <- if (inherits(view, "ggplot")) attr(view, "ps_data", exact = TRUE) else view$table
  if (is.data.frame(tab)) csv(tab, paste0(id, "_table.csv"))
  if (is.list(tab)) for (nm in names(tab)) if (is.data.frame(tab[[nm]]))
    csv(tab[[nm]], paste0(id, "_", nm, "_table.csv"))
  rendered <- p$data
  if (length(p$layers) && is.data.frame(p$layers[[1L]]$data) &&
      all(c("module", "association") %in% names(p$layers[[1L]]$data))) rendered <- p$layers[[1L]]$data
  if (is.data.frame(rendered) && is.factor(rendered$module) && "association" %in% names(rendered))
    rendered <- rendered[order(rendered$module, decreasing = TRUE), , drop = FALSE]
  if (is.data.frame(rendered)) csv(rendered, paste0(id, "_display.csv"))
  for (nm in c("ps_incomplete_pairs", "ps_plot_data")) {
    a <- attr(p, nm, exact = TRUE)
    if (is.data.frame(a)) csv(a, paste0(id, "_", nm, ".csv"))
  }
  if (inherits(view, "ggplot")) view <- p else view$plot <- p
  set.seed(1L) # Fix the seed for point jitter and label placement.
  ggplot2::ggsave(file.path(out_dir, paste0(id, ".png")), p,
    width = width, height = height, units = "in", dpi = 600, device = ragg::agg_png, bg = "white")
  set.seed(1L)
  ggplot2::ggsave(file.path(out_dir, paste0(id, ".pdf")), p,
    width = width, height = height, units = "in", device = grDevices::cairo_pdf, bg = "white")
  if (requireNamespace("export", quietly = TRUE)) {
    set.seed(1L)
    pptx <- tempfile(fileext = ".pptx")
    .tutorial_graph2ppt(x = p, file = pptx, width = width, height = height,
      vector.graphic = TRUE, upscale = FALSE, paper = "A4",
      orient = if (height > width) "portrait" else "landscape", append = FALSE)
    file.copy(pptx, file.path(out_dir, paste0(id, ".pptx")))
  } else message("PNG/PDF saved. Optional editable PPTX: install.packages('export').")
  manifest[[length(manifest) + 1L]] <<- data.frame(id = id, source = source,
    width_in = width, height_in = height, dpi = 600,
    pixel_width = as.integer(width * 600), pixel_height = as.integer(height * 600),
    PathwaySpectra = as.character(packageVersion("PathwaySpectra")),
    revision = revision,
    native_plot = TRUE, bulk_refit = FALSE, code = code,
    png_sha256 = hash(file.path(out_dir, paste0(id, ".png"))))
  cat("Saved", id, "\n")
  invisible(view)
}
pathway_id <- "HALLMARK_INTERFERON_GAMMA_RESPONSE"
draw <- function(id, expression, w, h, source) {
  code <- paste(deparse(substitute(expression), width.cutoff = 96L), collapse = "\n")
  save_native(expression, id, w, h, source, code)
}
if (!is.null(paired_dir)) {
  result_file <- file.path(paired_dir, "ps_result.rds")
  paired_psobj <- readRDS(input_file("paired_symbol_psobj", result_file))
  meta_file <- file.path(paired_dir, "aligned_metadata.csv")
  if (!file.exists(meta_file)) meta_file <- file.path(paired_dir, "metadata_aligned.csv")
  paired_metadata <- read.csv(input_file("paired_symbol_metadata", meta_file),
    colClasses = "character", check.names = FALSE)

  # Match all 56 samples to the saved fit and require one sample per visit.
  ids <- rownames(paired_psobj$activity)
  stopifnot(length(ids) == 56L, nrow(paired_metadata) == 56L,
            !anyDuplicated(ids), !anyDuplicated(paired_metadata$sample_id),
            setequal(ids, paired_metadata$sample_id),
            all(c("visit", "participant_id") %in% names(paired_metadata)))
  paired_metadata <- paired_metadata[match(ids, paired_metadata$sample_id), , drop = FALSE]
  rownames(paired_metadata) <- paired_metadata$sample_id
  pairs <- table(paired_metadata$participant_id, paired_metadata$visit)
  if (nrow(pairs) != 28L || !setequal(colnames(pairs), c("Pre", "Day3")) ||
      any(pairs != 1L) || !pathway_id %in% colnames(paired_psobj$analysis_activity))
    stop("Use the GSE196793 fit and metadata with 28 complete Pre and Day3 pairs.")
  draw("paired_pathway", ps_pathway_plot(psobj = paired_psobj, metadata = paired_metadata, group.by = "visit", group.2 = "Pre", group.1 = "Day3",
    paired_by = "participant_id", type = "lollipop",
    diff_stat = "mean", top_n = 12, use_fdr = FALSE, title = "Paired Activity differences"),
    5, 4.8, "GSE196793 PBMC, Day3 minus Pre, chapter 21 Symbol fit")
  draw("paired_delta", ps_pathway_plot(psobj = paired_psobj, metadata = paired_metadata, group.by = "visit", group.2 = "Pre",
    pathways = pathway_id, paired_by = "participant_id", type = "delta",
    plot_type = "boxplot", title = "Paired IFN-\u03b3 response", group.1 = "Day3"),
    5, 3.4, "GSE196793 PBMC, Day3 minus Pre, chapter 21 Symbol fit")
  if (is.null(paired_markers_file)) {
    paired_gene_markers <- ps_find_markers(psobj = paired_psobj, metadata = paired_metadata, group.by = "visit",
      group.2 = "Pre", group.1 = "Day3",
      method = "wilcoxon", pathway = pathway_id, paired_by = "participant_id", wilcoxon_exact = FALSE)
  } else {
    paired_gene_markers <- readRDS(input_file("paired_symbol_markers", paired_markers_file))
    check <- paired_gene_markers$settings
    matched <- paired_gene_markers$metadata
    expression <- paired_psobj$analysis_expression
    contrast <- c(check$method, check$group, check$reference, check$comparison,
      check$paired_by, check$pathway)
    if (!identical(contrast, c("wilcoxon", "visit", "Pre", "Day3", "participant_id", pathway_id)) ||
        !isFALSE(paired_gene_markers$provenance$test_config$requested_exact) ||
        !identical(rownames(matched), rownames(paired_metadata)) ||
        !identical(as.character(matched$visit), as.character(paired_metadata$visit)) ||
        !identical(as.character(matched$participant_id), as.character(paired_metadata$participant_id)) ||
        !identical(paired_gene_markers$provenance$input_expression_sha256,
          digest::digest(expression, algo = "sha256"))) {
      stop("Saved markers must come from the same fit and paired contrast.")
    }
  }
  saveRDS(paired_gene_markers, file.path(out_dir, "paired_gene_markers.rds"))
  draw("paired_gene", ps_gene_plot(paired_gene_markers, pathway = pathway_id, genes = c("IRF1", "CXCL10", "STAT1"), type = "boxplot", use_fdr = FALSE, title = "Paired member-gene expression", output = "both", label = "p"),
    6.2, 3.65, "GSE196793 PBMC, Day3 minus Pre, chapter 21 Symbol fit")
} else skipped <- c(skipped, "paired_pathway / paired_delta / paired_gene: PAIRED_DIR was not supplied")
if (!is.null(spatial_file)) {
  spatial_psobj <- readRDS(input_file("spatial_psobj", spatial_file))
  spatial_pathway <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
  draw("spatial_activity", ps_spatial_plot(spatial_psobj, spatial_pathway,
    measure = "activity", spot_alpha = 1,
    title = "Activity and spatial EMT"), 5, 4.5, "10x breast A1; spatial")
  draw("spatial_share", ps_spatial_plot(spatial_psobj, spatial_pathway,
    measure = "known_share", spot_alpha = 1,
    title = "Share and spatial EMT"), 5, 4.5, "10x breast A1; spatial")
} else skipped <- c(skipped, "spatial_activity / spatial_share: SPATIAL_PSOBJ_RDS was not supplied")
csv(do.call(rbind, manifest), "manifest.csv")
csv(do.call(rbind, inputs), "input_manifest.csv")
writeLines(skipped, file.path(out_dir, "skipped.txt"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
cat("Native gallery complete:", out_dir, "\n")
