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

# From the saved GSE196793 fit: Rscript plot_complement_example.R FIT_FOLDER OUTPUT_FOLDER
invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
suppressPackageStartupMessages(library(PathwaySpectra))
args <- commandArgs(trailingOnly = TRUE)
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
psobj <- readRDS(file.path(args[1L], "ps_result.rds"))
metadata <- read.csv(file.path(args[1L], "aligned_metadata.csv"),
                     colClasses = "character", check.names = FALSE)
rownames(metadata) <- metadata$sample_id
view <- ps_market_plot(psobj, metadata, group.by = "visit", group.1 = "Day3", group.2 = "Pre",
  alpha = TRUE, top_per_quadrant = 0, label_unknown_top_n = 0,
  label_pathways = "HALLMARK_COMPLEMENT", output = "both")
# Leave space for the last tick label at the right edge.
view$plot <- view$plot + ggplot2::theme(plot.margin = ggplot2::margin(3, 10, 3, 3, unit = "pt"))
stem <- file.path(out, "complement_alpha")
write.csv(view$table, paste0(stem, ".csv"), row.names = FALSE)
png_device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
set.seed(1)
ggplot2::ggsave(paste0(stem, ".png"), view$plot, width = 5.4, height = 4.2,
  dpi = 600, device = png_device, bg = "white")
if (requireNamespace("export", quietly = TRUE)) {
  set.seed(1)
  .tutorial_graph2ppt(x = view$plot, file = paste0(stem, ".pptx"), width = 5.4, height = 4.2,
    vector.graphic = TRUE, upscale = FALSE, paper = "A4", orient = "portrait", append = FALSE)
}
