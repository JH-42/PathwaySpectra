#!/usr/bin/env Rscript
# Rscript render_riaz_paper.R MARKET_RDS OUTPUT_DIR
if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
library(PathwaySpectra)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript render_riaz_paper.R MARKET_RDS OUTPUT_DIR")
market <- readRDS(args[1L])
reader_theme <- theme(axis.title = element_text(size = 10), axis.text = element_text(size = 9),
                      legend.text = element_text(size = 9), plot.title = element_text(size = 10),
                      plot.subtitle = element_text(size = 9))
alpha <- ps_market_plot(market, label_size = 3.4, output = "plot") + reader_theme
known <- market$table[market$table$role == "known", , drop = FALSE]
is_ifng <- known$Pathway == "HALLMARK_INTERFERON_GAMMA_RESPONSE"
known$label <- known$Pathway
known$label[is_ifng] <- "IFN-\u03b3 response"
known$size <- ifelse(is_ifng, 2.2, 1.3)
accent <- "#A93374"
observed <- ps_render_market(known, x = "dShare", y = "dStrength",
   item = "label", colors = c("IFN-\u03b3 response" = accent),
   size = "size", xlab = "\u0394Share (percentage points)", ylab = "Response association (Cliff's \u03b4)") +
  geom_segment(data = known[is_ifng, ],
    aes(dShare, market_expected, xend = dShare, yend = dStrength),
    inherit.aes = FALSE, color = accent, linewidth = .55) +
  geom_point(data = known, aes(dShare, market_expected), inherit.aes = FALSE,
    shape = 1, size = 1.8, stroke = .52, color = "#17777B") +
  geom_text(data = known[is_ifng, ], aes(dShare, dStrength, label = label),
    inherit.aes = FALSE, color = accent, nudge_x = .015, nudge_y = -.024, hjust = 0, size = 3.4)
observed <- suppressMessages(observed + scale_size_identity()) + reader_theme

out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave(file.path(out, "riaz_market_alpha.png"), alpha,
       width = 5.4, height = 4.05, dpi = 600, bg = "white")
ggplot2::ggsave(file.path(out, "fig5c_reference.png"), observed,
       width = 5.4, height = 4.05, dpi = 600, bg = "white")
