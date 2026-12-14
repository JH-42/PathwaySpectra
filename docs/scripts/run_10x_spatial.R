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

Sys.setlocale("LC_CTYPE", "English_United States.utf8")
Sys.setenv(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
tutorial_library <- Sys.getenv("PS_TUTORIAL_R_LIBRARY", "")
if(nzchar(tutorial_library)) .libPaths(c(tutorial_library,.libPaths()))
suppressPackageStartupMessages(library(PathwaySpectra,
  lib.loc = if (nzchar(tutorial_library)) tutorial_library else NULL))
cat("LOADED_NAMESPACE:", find.package("PathwaySpectra"), "version",
    as.character(packageVersion("PathwaySpectra")), "\n")
# Run with: Rscript run_10x_spatial.R /path/to/a/new/learning-folder
# Or open in RStudio, select your project folder, and run the script.
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  dir.create(args[1], recursive = TRUE, showWarnings = FALSE)
  setwd(args[1])
}
library(PathwaySpectra)
library(Seurat)
library(ggplot2)
options(timeout = 900)
data_dir <- "data/breast_A1"
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
out <- file.path("output", paste0("breast_A1_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (dir.exists(out) || !dir.create(out, recursive = TRUE, showWarnings = FALSE))
  stop("Output folder already exists or cannot be created; use a new learning folder.")
prefix <- "V1_Breast_Cancer_Block_A_Section_1"
base_url <- paste0("https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/", prefix, "/")
h5_name <- paste0(prefix, "_filtered_feature_bc_matrix.h5")
tar_name <- paste0(prefix, "_spatial.tar.gz")
files <- file.path(data_dir, c(h5_name, tar_name))
urls <- paste0(base_url, c(h5_name, tar_name))
expected_md5 <- c("646ccf04a0f809b6f371debe2205f849", "980c707b0379aab42f394457c538e618")
for (i in seq_along(files)) {
  if (!file.exists(files[i])) download.file(urls[i], files[i], mode = "wb")
  if (!identical(unname(tools::md5sum(files[i])), expected_md5[i])) {
    stop("10x input checksum mismatch: ", files[i])
  }
}
if (!dir.exists(file.path(data_dir, "spatial"))) untar(files[2], exdir = data_dir)
spatial_files <- list.files(file.path(data_dir, "spatial"), full.names = TRUE)
write.csv(data.frame(file = basename(spatial_files), md5 = unname(tools::md5sum(spatial_files))),
          file.path(out, "import_file_md5.csv"), row.names = FALSE)

# Read the count matrix and its matching tissue image.
spatial <- Load10X_Spatial(data.dir = data_dir, filename = h5_name,
                           assay = "Spatial", slice = "breast_A1", filter.matrix = TRUE)
h5 <- hdf5r::H5File$new(files[1], mode = "r")
feature_map <- data.frame(original_id = h5[["matrix/features/id"]][],
  original_symbol = h5[["matrix/features/name"]][], seurat_feature = rownames(spatial))
h5$close_all()
write.csv(feature_map, file.path(out, "feature_map.csv"), row.names = FALSE)
spatial$sample_id <- "Breast_A1"
spatial[["percent.mt"]] <- PercentageFeatureSet(spatial, pattern = "^MT-", assay = "Spatial")
print(dim(spatial)); print(Images(spatial))
write.csv(data.frame(barcode = rownames(spatial[[]]), spatial[[]], check.names = FALSE),
          file.path(out, "qc_spots.csv"), row.names = FALSE)

# Plot QC for the tissue spots.
qc_plot <- ggplot(spatial[[]], aes(nCount_Spatial, nFeature_Spatial, colour = percent.mt)) +
  geom_point(size = 0.5) + scale_x_log10() + theme_bw() +
  labs(title = "Breast A1: spot QC", colour = "Mitochondrial %") + scale_colour_gradient(low="#F2F2F2", high=yting_palette("accent")[["method"]], na.value="grey50")
ggplot2::ggsave(file.path(out, "qc_spots.png"), qc_plot, width = 7, height = 5, dpi = 600, bg = "white")
ggplot2::ggsave(file.path(out, "qc_spots.pdf"), qc_plot, width=7,height=5,device=grDevices::cairo_pdf,bg="white")
if (requireNamespace("export", quietly=TRUE)) .tutorial_graph2ppt(x=qc_plot,file=file.path(out,"qc_spots.pptx"),width=7,height=5,paper="A4",orient="landscape",vector.graphic=TRUE,upscale=FALSE,append=FALSE) else message("PNG/PDF saved. Optional editable PPTX: install.packages('export').")
# Keep all spots that passed the tissue filter supplied by 10x.
saveRDS(spatial, file.path(out, "spatial_input.rds"))

# Fit pathway activities for each spot.
set.seed(42)
psobj <- ps_fit_spatial(spatial, gene_sets = "hallmark", species = "human",
                        assay = "Spatial", sample_column = "sample_id", seed = 42,
                        num_cores = 2)
saveRDS(psobj, file.path(out, 'ps_result.rds'))
saveRDS(psobj$gene_sets_source$value, file.path(out, "gene_sets_used.rds"))
gene_set_fields <- c("source", "provider", "provider_version", "db_version", "sha256")
write.csv(as.data.frame(psobj$provenance$gene_sets[gene_set_fields]),
          file.path(out, "GENE_SETS_PROVENANCE.csv"), row.names = FALSE)

# Plot Activity and Share on the tissue image.
known <- ps_pathways(psobj, "known")
pathway <- known[[1]]
p <- ps_spatial_plot(psobj, pathway = pathway, measure = "activity")
q <- ps_spatial_plot(psobj, pathway = pathway, measure = "known_share")
if (interactive()) { print(p); print(q) }
plots <- list(spatial_activity = p, spatial_share = q)
png_device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
for (name in names(plots)) {
  plot <- plots[[name]]
  stem <- file.path(out, name)
  ggplot2::ggsave(paste0(stem, ".png"), plot, width = 5, height = 4.6, dpi = 600,
    device = png_device, bg = "white")
  ggplot2::ggsave(paste0(stem, ".pdf"), plot, width = 5, height = 4.6,
    device = grDevices::cairo_pdf, bg = "white")
  if (requireNamespace("export", quietly = TRUE)) {
    .tutorial_graph2ppt(x = plot, file = paste0(stem, ".pptx"), width = 5, height = 4.6,
      vector.graphic = TRUE, upscale = FALSE, append = FALSE)
  }
}
write.csv(data.frame(barcode = rownames(psobj$activity), psobj$activity, check.names = FALSE),
          file.path(out, "activity.csv"), row.names = FALSE)
share <- ps_known_coefficient_share(psobj, unit = "display")
write.csv(data.frame(barcode = rownames(share), share, check.names = FALSE),
          file.path(out, "known_share_percent.csv"), row.names = FALSE)
write.csv(attr(p, "ps_data"), file.path(out, "plotted_activity.csv"), row.names = FALSE)
write.csv(attr(q, "ps_data"), file.path(out, "plotted_known_share.csv"), row.names = FALSE)
saveRDS(attr(p, "ps_spatial_info"), file.path(out, "spatial_plot_info.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
writeLines(c(paste("Data URLs:", paste(urls, collapse = " ")), paste("Pathway:", pathway),
             "One donor and one section; spots can contain multiple cells."),
           file.path(out, "run_notes.txt"))
message("DONE: ", normalizePath(out, winslash = "/"))
