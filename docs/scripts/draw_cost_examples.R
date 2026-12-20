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

# Reproduce the tutorial panels from the accompanying example tables.
# Rscript draw_cost_examples.R TABLE_FOLDER EMPTY_OUTPUT_FOLDER
invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
args <- commandArgs(TRUE)
cost_dir <- if (length(args)) args[1] else "assets/condition_cost"
out_dir <- if (length(args) >= 2L) args[2] else "."
stopifnot(dir.exists(cost_dir), dir.exists(out_dir))
stems <- c("TNF_example", "LY_example")
outputs <- file.path(out_dir, as.vector(outer(stems, c(".png", ".pdf", ".pptx"), paste0)))
stopifnot(!any(file.exists(outputs)))
read_table <- function(name) read.csv(file.path(cost_dir, name), check.names = FALSE,
                                     stringsAsFactors = FALSE)
tnf <- "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
pi3k <- "HALLMARK_PI3K_AKT_MTOR_SIGNALING"
tnf_ranks <- read_table("TNF_condition_cost.csv")
ly_ranks <- read_table("LY294002_condition_cost.csv")
tnf_terms <- read_table("TNF_gene_terms.csv")
ly_terms <- read_table("LY294002_gene_terms.csv")
tnf_target <- subset(tnf_ranks, pathway == tnf)
ly_target <- subset(ly_ranks, pathway == pi3k)
stopifnot(nrow(tnf_ranks) == 50L, nrow(ly_ranks) == 50L,
          nrow(tnf_target) == 1L, nrow(ly_target) == 1L,
          nrow(tnf_terms) == 8L, nrow(ly_terms) == 16L,
          all(tnf_terms$target_member), all(ly_terms$target_member),
          all(tnf_terms$gene_cost > 0),
          sum(ly_terms$gene_cost > 0) == 8L, sum(ly_terms$gene_cost < 0) == 8L)

line_width <- .75 * (96 / 72) / ggplot2::.pt
paper <- theme_classic(base_size = 6, base_family = "Arial") +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = line_width),
        axis.line = element_blank(), axis.ticks = element_line(linewidth = line_width),
        axis.ticks.length = grid::unit(.08, "cm"),
        plot.title = element_text(face = "plain", hjust = .5, lineheight = .9,
                                  margin = margin(0, 0, .15, 0, "pt")),
        axis.text = element_text(colour = "black"), plot.margin = margin(0, 3, 3, 3, "pt"),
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
tnf_color <- "#345F9C"
ly_color <- "#805AA2"
tnf_label <- "TNF-\u03b1/NF-\u03baB"
ly_label <- "PI3K\u2013AKT\u2013mTOR"
rank_label <- function(label, target, ranks) {
  sprintf("%s, %d of %d", label, target$cost_rank, nrow(ranks))
}
p_tnf <- combine(
  rank_plot(tnf_ranks, tnf, tnf_color, rank_label(tnf_label, tnf_target, tnf_ranks)),
  gene_plot(tnf_terms, "fraction_of_cost", tnf_color, "Eight largest positive terms",
            expression("Fraction of condition cost (" * kappa[g] * "/" * kappa * ")")),
  "TNF-\u03b1 versus BSA at 4 h"
)
p_ly <- combine(
  rank_plot(ly_ranks, pi3k, ly_color, rank_label(ly_label, ly_target, ly_ranks)),
  gene_plot(ly_terms, "gene_cost", ly_color, "Eight positive and eight negative terms",
            expression("Gene contribution to condition cost (" * kappa[g] * ")")),
  "LY294002 (10 \u00b5M) versus BSA at 4 h"
)
figures <- setNames(list(p_tnf, p_ly), stems)
for (id in stems) {
  ggplot2::ggsave(file.path(out_dir, paste0(id, ".png")), figures[[id]], width = 140, height = 80,
         units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")
  ggplot2::ggsave(file.path(out_dir, paste0(id, ".pdf")), figures[[id]], width = 140, height = 80,
         units = "mm", device = grDevices::cairo_pdf, bg = "white")
  .tutorial_graph2ppt(x = figures[[id]], file = file.path(out_dir, paste0(id, ".pptx")),
                   width = 140 / 25.4, height = 80 / 25.4, vector.graphic = TRUE,
                   upscale = FALSE, paper = "A4", orient = "portrait", append = FALSE)
}
