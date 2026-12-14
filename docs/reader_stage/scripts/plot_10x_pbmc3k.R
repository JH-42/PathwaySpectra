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

# PathwaySpectra tutorial
# Run after the fitting script in the same learning folder.

##### 1. load packages
if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

library(PathwaySpectra)
library(Seurat)
library(ggplot2)

##### 2. read the fit and metadata
out <- "output/pbmc3k"
psobj <- readRDS(file.path(out, "ps_result.rds"))
qc <- read.csv(file.path(out, "qc_before.csv"), check.names = FALSE)
meta <- psobj$metadata

##### 3. calculate program composition
overview <- ps_overview_plot(psobj, metadata = meta, group.by = "sample_id", type = "composition",
                             top_n = 8, title = "Program composition", output = "both")
w <- attr(overview$plot, "ps_recommended_width_in", exact = TRUE)
h <- attr(overview$plot, "ps_recommended_height_in", exact = TRUE)
if (!length(w)) w <- 5
if (!length(h)) h <- 2.925

##### 4. plot and save
qc_plot <- ggplot(qc, aes(nCount_RNA, nFeature_RNA, colour = percent.mt)) +
  geom_point(size = 0.5) + scale_x_log10() + theme_bw() +
  labs(title = "PBMC3k: inspect before filtering", colour = "Mitochondrial %") +
  scale_colour_gradient(low = "#F2F2F2", high = yting_palette("accent")[["method"]], na.value = "grey50")
qc_file <- file.path(out, "qc_before")
ggplot2::ggsave(paste0(qc_file, ".png"), qc_plot, width = 7, height = 5, dpi = 600, bg = "white")
ggplot2::ggsave(paste0(qc_file, ".pdf"), qc_plot, width = 7, height = 5, device = grDevices::cairo_pdf, bg = "white")
if (requireNamespace("export", quietly = TRUE)) {
  .tutorial_graph2ppt(x = qc_plot, file = paste0(qc_file, ".pptx"),
                   width = 7, height = 5, paper = "A4", orient = "landscape",
                   vector.graphic = TRUE, upscale = FALSE, append = FALSE)
}
stem <- file.path(out, "native_composition")
png_device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
ggplot2::ggsave(paste0(stem, ".png"), overview$plot, width = w, height = h, dpi = 600,
       device = png_device, bg = "white")
ggplot2::ggsave(paste0(stem, ".pdf"), overview$plot, width = w, height = h, device = grDevices::cairo_pdf, bg = "white")
if (requireNamespace("export", quietly = TRUE)) {
  .tutorial_graph2ppt(x = overview$plot, file = paste0(stem, ".pptx"), width = w, height = h,
                   vector.graphic = TRUE, upscale = FALSE, append = FALSE)
}
saveRDS(overview, paste0(stem, ".rds"))
write.csv(overview$table, paste0(stem, ".csv"), row.names = FALSE)
