#!/usr/bin/env Rscript
# Install once for the combined figure and exports: install.packages(c("patchwork", "ragg", "export"))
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

# Rscript draw_ly_condition_cost.R TABLE_FOLDER OUTPUT_FOLDER
invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
suppressPackageStartupMessages({library(ggplot2)
  library(patchwork)})
args <- commandArgs(TRUE)
cost_dir <- args[[1]]
out_dir <- args[[2]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pi3k <- "HALLMARK_PI3K_AKT_MTOR_SIGNALING"
ly_ranks <- read.csv(file.path(cost_dir, "LY294002_condition_cost.csv"), check.names = FALSE)
ly_terms <- read.csv(file.path(cost_dir, "LY294002_gene_terms.csv"), check.names = FALSE)
ly_target <- subset(ly_ranks, pathway == pi3k)
line_width <- .75 * (96 / 72) / ggplot2::.pt
paper <- theme_classic(base_size = 6, base_family = "Arial") +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = line_width),
        axis.line = element_blank(), axis.ticks = element_line(linewidth = line_width),
        axis.ticks.length = grid::unit(.08, "cm"),
        plot.title = element_text(face = "plain", hjust = .5, lineheight = .9,
                                  margin = margin(0, 0, .15, 0, "pt")),
        axis.text = element_text(colour = "black", size = 5.5), plot.margin = margin(0, 3, 3, 3, "pt"),
        legend.position = "top", legend.justification = "left", legend.box = "horizontal",
        legend.margin = margin(0, 0, 0, 0, "pt"), legend.box.margin = margin(0, 0, 0, 0, "pt"),
        legend.box.spacing = grid::unit(1, "mm"), legend.spacing.y = grid::unit(.5, "mm"),
        legend.key.spacing.x = grid::unit(.5, "mm"), legend.key.size = grid::unit(2.2, "mm"))
num <- function(x) sub("^-", "\u2212", format(x, trim = TRUE, scientific = FALSE))
floor_value <- .001
rank_plot <- function(d, target, color, title) {
  d$shown <- pmax(d$condition_cost, floor_value)
  d$focus <- ifelse(d$pathway == target, "target", "other")
  ggplot(d, aes(fill = focus)) +
    geom_rect(aes(xmin = cost_rank - .37, xmax = cost_rank + .37,
                  ymin = floor_value, ymax = shown)) +
    geom_point(data = d[d$condition_cost <= floor_value, ], 
               aes(x = cost_rank, y = floor_value), inherit.aes = FALSE,
               shape = 15, size = .75, colour = "#A0A0A0") +
    scale_fill_manual(values = c(other = "#C9C9C9", target = color), guide = "none") +
    scale_y_log10(breaks = c(.001, .01, .1, 1, 10),
                  labels = c("\u22640.001", "0.01", "0.1", "1", "10")) +
    scale_x_continuous(breaks = c(1, 10, 20, 30, 40, 50), expand = expansion(add = 1)) +
    labs(title = title, x = "Condition cost rank", y = "Condition cost (log)") + paper
}
gene_plot <- function(d, column, color, title, axis) {
  d <- d[order(d$gene_cost, decreasing = TRUE), ]
  d$gene <- factor(d$gene, levels = rev(d$gene))
  d$membership <- ifelse(d$shared_with_other_known, "Shared", "Target only")
  ggplot(d, aes(x = gene, y = .data[[column]], fill = membership)) +
    geom_col(width = .7) +
    coord_flip() +
    scale_y_continuous(labels = num) +
    scale_fill_manual(values = c("Target only" = color, Shared = scales::alpha(color, .48))) +
    labs(title = title, x = NULL, y = axis, fill = NULL) + paper +
    theme(axis.text.y = element_text(face = "italic"))
}
combine <- function(a, b, title) {
  a + b + plot_layout(widths = c(1, 1.2)) +
    plot_annotation(title = title, theme = theme(
      plot.title = element_text(size = 8, face = "plain", hjust = .5, lineheight = .9,
                                margin = margin(0, 0, .15, 0, "pt")),
      plot.margin = margin(3, 3, 3, 3, "pt")))
}
ly_color <- "#805AA2"
ly_label <- "PI3K\u2013AKT\u2013mTOR"
rank_label <- function(label, target, ranks) {
  sprintf("%s, %d of %d", label, target$cost_rank, nrow(ranks))
}

p_ly <- combine(
  rank_plot(ly_ranks, pi3k, ly_color, rank_label(ly_label, ly_target, ly_ranks)),
  gene_plot(ly_terms, "gene_cost", ly_color, "Eight positive and eight negative terms",
            expression("Gene contribution to condition cost (" * kappa[g] * ")")),
  "LY294002 (10 \u00b5M) versus BSA at 4 h"
)
{
  ggplot2::ggsave(file.path(out_dir, "LY_example.png"), p_ly, width = 140, height = 80,
         units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")
  ggplot2::ggsave(file.path(out_dir, "LY_example.pdf"), p_ly, width = 140, height = 80,
         units = "mm", device = grDevices::cairo_pdf, bg = "white")
  .tutorial_graph2ppt(x = p_ly, file = file.path(out_dir, "LY_example.pptx"),
                   width = 140 / 25.4, height = 80 / 25.4, vector.graphic = TRUE,
                   upscale = FALSE, paper = "A4", orient = "portrait", append = FALSE)
}
