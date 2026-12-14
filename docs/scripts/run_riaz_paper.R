#!/usr/bin/env Rscript
# Rscript run_riaz_paper.R DATA_DIR OUTPUT_DIR
if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
library(PathwaySpectra)

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1L) args[1L] else "."
output_dir <- if (length(args) >= 2L) args[2L] else "riaz_paper_output"

expression <- readRDS(file.path(data_dir, "exp_TPM.rds"))
metadata <- read.csv(file.path(data_dir, "metadata.csv"),
                     colClasses = "character", check.names = FALSE)
hallmark <- readRDS(file.path(data_dir, "hallmark.rds"))
rownames(metadata) <- metadata$analysis_id
expression <- expression[, rownames(metadata), drop = FALSE]

fit <- ps_fit_bulk(expression, gene_sets = hallmark, log = TRUE,
                   seed = 12345L, exclude_nmf_regex = "^(MT-|RPL|RPS)", num_cores = 1L)

patients <- ps_aggregate_units(fit, metadata, unit = "patient_id")
response <- unique(metadata[, c("patient_id", "response")])
rownames(response) <- response$patient_id
target <- "HALLMARK_INTERFERON_GAMMA_RESPONSE"
market <- ps_market_plot(patients, response, group.by = "response", group.1 = "R",
                         group.2 = "N", alpha = TRUE, control_total_load = TRUE,
                         market_model = "bounded_logit_lm", market_weighting = "energy",
                         top_per_quadrant = 0, label_unknown_top_n = 0, label_pathways = target,
                         label_size = 3.4, output = "both")
known <- market$table[market$table$role == "known", , drop = FALSE]
market$plot <- market$plot + ggplot2::theme(
  axis.title = ggplot2::element_text(size = 10), axis.text = ggplot2::element_text(size = 9),
  legend.text = ggplot2::element_text(size = 9), plot.title = ggplot2::element_text(size = 10),
  plot.subtitle = ggplot2::element_text(size = 9))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(fit, file.path(output_dir, "riaz_fit.rds"))
saveRDS(market, file.path(output_dir, "riaz_market.rds"))
write.csv(known, file.path(output_dir, "riaz_hallmark50.csv"), row.names = FALSE)
ggplot2::ggsave(file.path(output_dir, "riaz_market_alpha.png"), market$plot,
                width = 5.4, height = 4.05, dpi = 600, bg = "white")
print(known[known$Pathway == target,
            c("Pathway", "dShare", "dStrength", "market_expected", "alpha", "alpha_quadrant")],
      row.names = FALSE, digits = 8)
