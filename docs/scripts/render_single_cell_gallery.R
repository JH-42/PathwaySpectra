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

# Rscript render_single_cell_gallery.R SEURAT_RDS PSOBJ_RDS NEW_OUTPUT_DIR [COORDINATES_CSV]
# The first three arguments use the bundled coordinate table by default.
invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
lib <- Sys.getenv("PS_TUTORIAL_R_LIBRARY", "")
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(PathwaySpectra)
  library(ggplot2)
})
revision <- utils::packageDescription("PathwaySpectra", fields = "Revision")
args <- commandArgs(TRUE)
out <- args[3]
if (!dir.create(out, recursive = TRUE, showWarnings = FALSE)) {
  stop("Choose a new output directory: ", out)
}
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
coordinates <- if (length(args) == 4L) args[4] else file.path(dirname(script_file[1]),
  "../assets/single_cell_gallery/cell_plot_values.csv.gz")
coordinates <- Sys.getenv("PS_TUTORIAL_COORDINATES_CSV", coordinates)
seu <- readRDS(args[1])
psobj <- readRDS(args[2])
known_share <- ps_known_coefficient_share(psobj, unit = "display")
cells <- colnames(seu)
saved <- read.csv(coordinates, colClasses = c(cell_id = "character", cluster = "character"),
                  check.names = FALSE)
if (!all(cells %in% saved$cell_id & cells %in% rownames(psobj$activity) &
         cells %in% rownames(known_share))) {
  stop("The saved coordinates and pathway results must match the input cells.")
}
saved <- saved[match(cells, saved$cell_id), ]
activity <- psobj$activity[match(cells, rownames(psobj$activity)), , drop = FALSE]
share <- known_share[cells, , drop = FALSE]
pathways <- c("HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_GLYCOLYSIS")
levels <- sort(unique(saved$cluster))
values <- data.frame(cell_id = cells, UMAP_1 = saved$UMAP_1, UMAP_2 = saved$UMAP_2,
  cluster = factor(saved$cluster, levels = levels),
  IFNG_Activity = activity[, pathways[1]], IFNG_Share = share[, pathways[1]])
long <- do.call(rbind, lapply(pathways, function(pathway) data.frame(
  cell_id = cells, cluster = values$cluster, pathway = pathway,
  Activity = as.numeric(activity[, pathway]), Share = as.numeric(share[, pathway]))))
write.csv(values, file.path(out, "cell_plot_values.csv"), row.names = FALSE)
write.csv(long, file.path(out, "selected_pathway_cell_values.csv"), row.names = FALSE)
sha <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  as.character(openssl::sha256(con))
}
inputs <- c(args[1:2], coordinates)
write.csv(data.frame(path = inputs, sha256 = vapply(inputs, sha, "")),
          file.path(out, "input_sha256.csv"), row.names = FALSE)

theme_native <- PathwaySpectra::theme_yting(base_size = 10)
theme_native$plot.tag <- ggplot2::theme_classic(base_size = 10)$plot.tag
pathway_labels <- c(
  HALLMARK_INTERFERON_GAMMA_RESPONSE = "IFN-\u03b3 response",
  HALLMARK_INTERFERON_ALPHA_RESPONSE = "IFN-\u03b1 response",
  HALLMARK_TNFA_SIGNALING_VIA_NFKB = "TNF-\u03b1/NF-\u03baB",
  HALLMARK_IL6_JAK_STAT3_SIGNALING = "IL6\u2013JAK\u2013STAT3",
  HALLMARK_OXIDATIVE_PHOSPHORYLATION = "OXPHOS",
  HALLMARK_GLYCOLYSIS = "Glycolysis"
)
palette <- setNames(rep_len(unname(yting_palette("category")), length(levels)), levels)
sequential <- c("#F2F2F2", "#1E8E9E")
diverging <- c("#7CCBCB", "#FFFFFF", "#F0A6C3")
export_plot <- function(p, id, width = 5, height = 3.9) {
  p <- p + theme_native
  has_colorbar <- any(vapply(p$scales$scales, function(scale)
    any(c("colour", "fill") %in% scale$aesthetics) && !scale$is_discrete(), TRUE))
  if (has_colorbar) p <- p + theme(legend.box.spacing = grid::unit(.8, "mm"))
  stem <- file.path(out, id)
  set.seed(42L)
  ggplot2::ggsave(paste0(stem, ".png"), p, width = width, height = height, dpi = 600,
         device = ragg::agg_png, bg = "white")
  set.seed(42L)
  ggplot2::ggsave(paste0(stem, ".pdf"), p, width = width, height = height,
         device = grDevices::cairo_pdf, bg = "white")
  if (requireNamespace("export", quietly = TRUE)) {
    set.seed(42L)
    .tutorial_graph2ppt(x = p, file = paste0(stem, ".pptx"), width = width, height = height,
      paper = "A4", orient = "landscape", vector.graphic = TRUE, upscale = FALSE, append = FALSE)
  }
}
plot <- ggplot(values, aes(UMAP_1, UMAP_2, color = cluster)) +
  geom_point(size = .62, alpha = .86) +
  scale_color_manual(values = palette, name = "Cluster") +
  guides(color = guide_legend(nrow = 1L, override.aes = list(size = 1.8))) +
  coord_fixed() + labs(title = "Seurat clusters", x = "UMAP 1", y = "UMAP 2")
export_plot(plot, "umap_clusters")
for (key in c("Activity", "Share")) {
  column <- paste0("IFNG_", key)
  axis_name <- if (key == "Activity") "Activity" else "Share (%)"
  ordered <- values[order(values[[column]]), , drop = FALSE]
  plot <- ggplot(ordered, aes(UMAP_1, UMAP_2, color = .data[[column]])) +
    geom_point(size = .62) +
    scale_color_gradient(low = sequential[1], high = sequential[2], name = axis_name) +
    guides(color = guide_colorbar(display = "rectangles", nbin = 60,
      barwidth = grid::unit(30, "mm"))) + coord_fixed() +
    labs(title = "IFN-\u03b3 response", x = "UMAP 1", y = "UMAP 2")
  export_plot(plot, paste0("umap_ifng_", if (key == "Share") "known_share_percent" else "activity"))
  plot <- ggplot(values, aes(cluster, .data[[column]], fill = cluster)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = .25, alpha = .66) +
    geom_point(position = position_jitter(width = .09, height = 0, seed = 42L),
               size = .2, alpha = .32) +
    scale_fill_manual(values = palette, guide = "none") +
    labs(title = "IFN-\u03b3 response by cluster", x = "Seurat cluster", y = axis_name)
  export_plot(plot, paste0("violin_ifng_", if (key == "Share") "known_share_percent" else "activity"), 5.4, 3.7)
}
means <- aggregate(cbind(Activity, Share) ~ cluster + pathway, data = long, FUN = mean)
counts <- table(values$cluster)
means$n_cells <- as.integer(counts[as.character(means$cluster)])
means$Activity_cluster_mean_z <- ave(means$Activity, means$pathway, FUN = function(x) {
  spread <- sd(x)
  if (!is.finite(spread) || spread == 0) rep(NA_real_, length(x)) else (x - mean(x)) / spread
})
means$pathway <- factor(means$pathway, levels = rev(pathways))
write.csv(means, file.path(out, "cluster_pathway_means.csv"), row.names = FALSE)
limit <- max(abs(means$Activity_cluster_mean_z), na.rm = TRUE)
plot <- ggplot(means, aes(cluster, pathway, fill = Activity_cluster_mean_z)) +
  geom_tile(color = "white", linewidth = .3) +
  scale_y_discrete(labels = pathway_labels) +
  scale_fill_gradient2(low = diverging[1], mid = diverging[2], high = diverging[3],
    midpoint = 0, limits = c(-limit, limit), na.value = "#BDBDBD", name = "Activity (row z-score)") +
  guides(fill = guide_colorbar(display = "rectangles", nbin = 60)) +
  labs(title = "Mean Activity by cluster", x = "Seurat cluster", y = NULL)
export_plot(plot, "cluster_activity_heatmap", 5.6, 3.4)
write.csv(data.frame(revision, cells = nrow(values), clusters = length(levels),
                     pathways = length(pathways)), file.path(out, "run_summary.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
