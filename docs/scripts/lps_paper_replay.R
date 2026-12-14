# Set the working directory to the folder with this script and the four data files.
# Terminal: Rscript lps_paper_replay.R [INPUT_FOLDER] [NEW_OUTPUT_FOLDER]
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (!interactive() && length(args) >= 1L) args[[1L]] else "."
output_dir <- if (!interactive() && length(args) >= 2L) args[[2L]] else {
  tempfile("lps_paper_replay_", tmpdir = getwd())
}

require_match <- function(observed, reference, label) {
  # Use all.equal's relative tolerance of 1e-12 for numeric round-off, including CSV serialization.
  difference <- all.equal(observed, reference, tolerance = 1e-12)
  if (!isTRUE(difference)) {
    stop(label, " differs from the published reference: ",
         paste(difference, collapse = "; "), call. = FALSE)
  }
  message(label, " matches the published reference (tolerance 1e-12).")
}

# Rebuild bone marrow CPM using the saved pooled-TMM effective library sizes.
counts <- as.matrix(read.csv(file.path(input_dir, "expression_counts.csv.gz"),
                             row.names = 1, check.names = FALSE))
metadata <- read.csv(file.path(input_dir, "metadata.csv"), check.names = FALSE)
paper_input <- readRDS(file.path(input_dir, "BM_paper_input.rds"))
effective_sizes <- paper_input$effective_library_size[colnames(counts)]
linear_cpm <- edgeR::cpm(counts, lib.size = effective_sizes, log = FALSE)
linear_cpm <- linear_cpm[rownames(paper_input$linear_cpm), , drop = FALSE]
require_match(linear_cpm, paper_input$linear_cpm, "Bone marrow CPM")

# Fit PathwaySpectra with the paper's settings.
set.seed(12345)
fit <- PathwaySpectra::ps_fit_bulk(linear_cpm, gene_sets = paper_input$hallmark,
                                  species = "mouse", num_cores = 2)
metadata <- metadata[match(rownames(fit$analysis_activity), metadata$sample_id), , drop = FALSE]

# Recalculate the observed-day values from the fitted Activity.
modules <- PathwaySpectra::ps_pathways(fit, "unknown")
days <- sort(unique(metadata$day_after_lps))
observed <- do.call(rbind, lapply(modules, function(module) {
  activity <- fit$analysis_activity[, module]
  day_mean <- vapply(days, function(day) mean(activity[metadata$day_after_lps == day]), numeric(1))
  data.frame(module = module, day_after_lps = days,
             activity_change_sd = (day_mean - day_mean[1L]) / sd(activity))
}))
reference <- read.csv(file.path(input_dir, "observed_activity.csv"), check.names = FALSE)
require_match(observed, reference[names(observed)], "Observed-day Activity")

# Connect the newly fitted values at the seven observed times.
p <- ggplot(observed, aes(day_after_lps, activity_change_sd, colour = module, shape = module)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.8) +
  scale_x_continuous(breaks = sort(unique(observed$day_after_lps))) +
  scale_colour_manual(values = c("#345F9C", "#94588F", grDevices::hcl.colors(length(modules), "Dark 3"))) +
  scale_shape_manual(values = rep_len(c(16, 17), length(modules))) +
  labs(x = "Days after LPS", y = "Activity change from day 0 (SD)") +
  theme_classic(base_size = 9) +
  theme(legend.position = "top", legend.title = element_blank())

if (!dir.create(output_dir, showWarnings = FALSE)) {
  stop("Choose a new writable output folder.", call. = FALSE)
}
# Save through R's temporary folder so Windows graphics can handle non-ASCII output paths.
save_png <- function(plot, filename) {
  image <- tempfile(fileext = ".png")
  on.exit(unlink(image))
  ggplot2::ggsave(image, plot, width = 180, height = 100, units = "mm", dpi = 600, bg = "white")
  if (!file.copy(image, file.path(output_dir, filename))) {
    stop("Could not save ", filename, call. = FALSE)
  }
}
save_png(p, "observed_activity.png")
p_zh <- p + labs(x = "LPS \u5904\u7406\u540e\u7684\u5929\u6570",
                 y = "Activity \u76f8\u5bf9\u7b2c 0 \u5929\u7684\u53d8\u5316\uff08SD\uff09")
if (.Platform$OS.type == "windows") {
  p_zh <- p_zh + theme(axis.title = element_text(family = "Microsoft YaHei"))
}
save_png(p_zh, "observed_activity_zh.png")

print(dim(counts))
print(dim(linear_cpm))
print(observed, row.names = FALSE)
cat("Figures / \u56fe\u4ef6\u4f4d\u7f6e:", normalizePath(output_dir), "\n")
