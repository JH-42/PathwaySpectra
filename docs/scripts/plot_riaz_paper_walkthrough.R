#!/usr/bin/env Rscript
# Rscript plot_riaz_paper_walkthrough.R FIT_RDS DATA_DIR OUTPUT_DIR [MARKET_RDS]
if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
library(PathwaySpectra)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
fit_file <- if (length(args) >= 1L) args[1L] else "riaz_paper_output/riaz_fit.rds"
data_dir <- if (length(args) >= 2L) args[2L] else "."
output_dir <- if (length(args) >= 3L) args[3L] else "riaz_paper_output/walkthrough"
market_file <- if (length(args) >= 4L) args[4L] else file.path(dirname(fit_file), "riaz_market.rds")
fit <- readRDS(fit_file)
market <- readRDS(market_file)
metadata <- read.csv(file.path(data_dir, "metadata.csv"),
                     colClasses = c(analysis_id = "character"), check.names = FALSE)
rownames(metadata) <- metadata$analysis_id
sample_ids <- rownames(fit$analysis_activity)
if (!setequal(sample_ids, rownames(metadata)) || anyDuplicated(metadata$patient_id)) {
  stop("Use the metadata for the saved Riaz pretreatment fit.")
}
metadata <- metadata[sample_ids, , drop = FALSE]
metadata$response <- factor(metadata$response, levels = c("N", "R"))
metadata$prior_ipilimumab <- factor(metadata$prior_ipilimumab, levels = c("naive", "progressed"))
metadata$subtype <- factor(metadata$subtype, levels = c("BRAF", "NF1", "RAS", "TripleWt"))
gene_sets <- readRDS(file.path(data_dir, "hallmark.rds"))
target <- "HALLMARK_INTERFERON_GAMMA_RESPONSE"
example_genes <- c("CXCL9", "CXCL10", "STAT1")
unknown_ids <- ps_pathways(fit, "unknown")
unknown_id <- unknown_ids[[1L]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

csv <- function(x, filename) {
  for (nm in names(x)) {
    if (is.list(x[[nm]])) x[[nm]] <- vapply(x[[nm]], paste, character(1), collapse = ";")
  }
  write.csv(x, file.path(output_dir, filename), row.names = FALSE)
}

save_view <- function(view, ids, width = 5.7, height = 4.1, x = NULL, y = NULL,
                      layout = "standard") {
  p <- if (inherits(view, "ggplot")) view else view$plot
  tab <- if (inherits(view, "ggplot")) attr(view, "ps_data", exact = TRUE) else view$table
  if (!is.null(x)) p <- p + labs(x = x)
  if (!is.null(y)) p <- p + labs(y = y)
  p <- p + theme(text = element_text(size = 10),
                 axis.text = element_text(size = 8), axis.title = element_text(size = 9),
                 plot.title = element_text(size = 12), plot.subtitle = element_text(size = 9),
                 legend.text = element_text(size = 8), legend.title = element_text(size = 9))
  if (layout == "association") {
    number_layer <- which(vapply(p$layers, function(layer) inherits(layer$geom, "GeomText"), logical(1)))
    p$layers[[number_layer]]$aes_params$size <- 3
    p <- p + guides(fill = guide_colourbar(
      direction = "horizontal", barwidth = grid::unit(38, "mm"),
      theme = theme(legend.title.position = "top",
                    legend.title = element_text(hjust = .5, margin = margin(b = 4))))) +
      theme(axis.text = element_text(size = 8.5), legend.position = "top",
            legend.justification = "center", legend.box.spacing = grid::unit(2, "mm"),
            plot.subtitle = element_text(size = 9, margin = margin(b = 5)))
  }
  if (layout == "allocation") {
    p <- p + theme(axis.text = element_text(size = 9),
                   axis.title.y = element_text(size = 9, margin = margin(r = 6)),
                   plot.title.position = "plot", plot.title = element_text(hjust = .5, margin = margin(b = 7)),
                   plot.margin = margin(8, 8, 6, 8))
  }
  rendered <- p$data
  if (length(p$layers) && is.data.frame(p$layers[[1L]]$data) &&
      all(c("module", "association") %in% names(p$layers[[1L]]$data))) rendered <- p$layers[[1L]]$data
  if (is.data.frame(rendered) && is.factor(rendered$module) && "association" %in% names(rendered)) {
    rendered <- rendered[order(rendered$module, decreasing = TRUE), , drop = FALSE]
  }
  for (id in ids) {
    stem <- if (startsWith(id, "riaz_")) id else paste0(id, "_table")
    if (is.data.frame(tab)) csv(tab, paste0(stem, ".csv"))
    if (is.list(tab)) {
      for (nm in names(tab)) {
        if (is.data.frame(tab[[nm]])) csv(tab[[nm]], paste0(stem, "_", nm, ".csv"))
      }
    }
    if (is.data.frame(rendered) && nrow(rendered)) csv(rendered, paste0(id, "_display.csv"))
  }
  first <- file.path(output_dir, paste0(ids[1L], ".png"))
  set.seed(1L) # Stable jitter and label placement.
  ggplot2::ggsave(first, p, width = width, height = height, dpi = 600, device = ragg::agg_png, bg = "white")
  for (id in ids[-1L]) file.copy(first, file.path(output_dir, paste0(id, ".png")), overwrite = TRUE)
  invisible(view)
}

heatmap <- function(field, measure, method = "pearson", top_n = NULL) {
  trait <- c(response = "response", prior_ipilimumab = "prior ipilimumab",
             subtype = "melanoma subtype", cytolytic_score = "cytolytic score")[[field]]
  quantity <- if (measure == "activity") "Activity" else "Share"
  type <- if (field == "cytolytic_score") "continuous" else "categorical"
  ps_phenotype_plot(fit, metadata, group.by = field, phenotype_type = type, measure = measure, method = method,
                    use_fdr = FALSE, show_nonsignificant = TRUE, top_n = top_n, output = "both",
                    title = paste(quantity, "and", trait))
}

matched_rows <- function(view, reference) {
  shown <- levels(reference$plot$data$module)
  rows <- shown[shown %in% as.character(view$plot$data$module)]
  select <- function(frame) {
    frame <- frame[as.character(frame$module) %in% rows, , drop = FALSE]
    frame$module <- factor(as.character(frame$module), levels = rows)
    frame[order(frame$module, decreasing = TRUE), , drop = FALSE]
  }
  view$plot$data <- select(view$plot$data)
  for (i in seq_along(view$plot$layers)) {
    frame <- view$plot$layers[[i]]$data
    if (is.data.frame(frame) && "module" %in% names(frame)) view$plot$layers[[i]]$data <- select(frame)
  }
  view
}

# Phenotypes and allocation from the existing coefficients.
activity <- heatmap("response", "activity")
share <- heatmap("response", "known_share")
preview <- heatmap("response", "activity", top_n = 16L)
response_small <- heatmap("response", "activity", top_n = 12L)
cyt_small <- heatmap("cytolytic_score", "activity", "spearman", top_n = 12L)
cyt_share <- heatmap("cytolytic_score", "known_share", "spearman")
save_view(activity, "riaz_response_activity", width = 6.5, height = 11.5)
save_view(share, "riaz_response_share", width = 6.5, height = 10.2)
save_view(preview, "riaz_response_activity_preview", height = 5.1)
save_view(matched_rows(share, preview), "riaz_response_share_preview", height = 5.1)
save_view(heatmap("prior_ipilimumab", "activity"), "riaz_prior_ipilimumab_activity",
          width = 6.4, height = 9.6, layout = "association")
save_view(heatmap("subtype", "activity"), "riaz_subtype_activity",
          width = 6.4, height = 9.6, layout = "association")
save_view(heatmap("cytolytic_score", "activity", "spearman"), "riaz_cyt_activity",
          width = 6.4, height = 9.6, layout = "association")
save_view(response_small, "phenotype_categorical_activity", height = 4.8)
save_view(matched_rows(share, response_small), "phenotype_categorical_share", height = 4.8)
save_view(heatmap("cytolytic_score", "activity", top_n = 12L), "phenotype_continuous_pearson", height = 4.8)
save_view(cyt_small, "phenotype_continuous_spearman", height = 4.8)
save_view(matched_rows(cyt_share, cyt_small), "phenotype_continuous_share", height = 4.8)
save_view(ps_overview_plot(fit, metadata, group.by = "response", type = "composition", top_n = 8L,
                           title = "Program composition", output = "both"),
          c("riaz_composition", "composition"), width = 4.7, height = 3.65,
          y = "Allocation within Known and\nUnknown programs (%)", layout = "allocation")
save_view(ps_overview_plot(fit, metadata, group.by = "response", type = "unknown", output = "both"),
          c("riaz_unknown", "unknown"), width = 4.7, height = 3.65, layout = "allocation")

# Response contrasts and member genes from the same fit.
activity_differences <- function(n) {
  ps_pathway_plot(fit, metadata, group.by = "response", group.1 = "R", group.2 = "N",
                  type = "lollipop", diff_stat = "mean", top_n = n, use_fdr = FALSE,
                  title = "Activity differences")
}
ifng_activity <- function(type) {
  ps_pathway_plot(fit, metadata, group.by = "response", group.1 = "all_others", group.2 = "N",
                  pathways = target, type = "delta", plot_type = type, title = "IFN-\u03b3 response")
}
save_view(activity_differences(16L), "riaz_pathways", height = 5.2)
save_view(activity_differences(12L), "pathway_closed", height = 4.8)
save_view(ifng_activity("boxplot"), c("riaz_ifng_delta", "pathway_delta_box"), height = 3.6)
save_view(ifng_activity("violin"), "pathway_delta_violin", height = 3.6)
gene_markers <- ps_find_markers(fit, metadata, group.by = "response", group.1 = "R", group.2 = "N",
                               method = "wilcoxon", pathway = target, wilcoxon_exact = FALSE)
member_differences <- function(n) {
  ps_gene_plot(gene_markers, pathway = target, type = "lollipop", top_n = n, use_fdr = FALSE,
               title = "IFN-\u03b3 response genes", output = "both")
}
save_view(member_differences(16L), "riaz_genes", height = 4.9, x = "Mean log2(TPM + 1) difference (R \u2212 N)")
save_view(member_differences(12L), "gene_lollipop", height = 4.8, x = "Mean log2(TPM + 1) difference (R \u2212 N)")
gene_boxes <- ps_gene_plot(gene_markers, pathway = target, genes = example_genes, type = "boxplot",
                           use_fdr = FALSE, title = "Member-gene expression", output = "both", label = "p")
save_view(gene_boxes, c("riaz_gene_box", "gene_boxplot"), width = 6.6, height = 3.85, y = "log2(TPM + 1)")

# Read the observed load-adjusted market coordinates from the same patient contrast.
patients <- ps_aggregate_units(fit, metadata, unit = "patient_id")
response <- metadata[, c("patient_id", "response")]
rownames(response) <- response$patient_id
delta <- ps_market_plot(patients, response, group.by = "response", group.1 = "R", group.2 = "N",
                        alpha = FALSE, control_total_load = TRUE, label_format = "pretty",
                        top_per_quadrant = 0, label_unknown_top_n = 0, label_pathways = target,
                        title = "\u0394Share and adjusted Activity", output = "both")
matched <- match(delta$table$Pathway, market$table$Pathway)
coordinates <- c("dShare", "dStrength")
if (anyNA(matched) || !isTRUE(all.equal(delta$table[coordinates],
    market$table[matched, coordinates], tolerance = 1e-12, check.attributes = FALSE))) {
  stop("These observed coordinates do not match the saved Riaz market.")
}
save_view(delta, c("riaz_alloplot", "alloplot_load_on"))

# Rank all input genes by the R minus N mean difference in log2(TPM + 1).
expression <- readRDS(file.path(data_dir, "exp_TPM.rds"))
X <- log2(expression[, sample_ids, drop = FALSE] + 1)
is_r <- metadata$response == "R"
gene_results <- data.frame(gene = rownames(X),
  delta = rowMeans(X[, is_r, drop = FALSE]) - rowMeans(X[, !is_r, drop = FALSE]))
csv(gene_results, "gene_results_complete_rank.csv")
BiocParallel::register(BiocParallel::SerialParam())
for (direction in c("both", "up", "down")) {
  enrichment <- ps_gsea(gene_results, gene_sets, gene_column = "gene", rank_column = "delta",
                        direction = direction, top_n = 10L)
  save_view(enrichment, paste0("gsea_", direction), width = 6.5, height = 5)
}
unknown_gsea <- ps_gsea(fit, gene_sets, pathway = unknown_id, direction = "both", top_n = 10L)
save_view(unknown_gsea, c("riaz_unknown_gsea", "gsea_unknown"), width = 6.5, height = 5)
cat("Saved Riaz walkthrough plots and tables to", output_dir, "\n")
