# Save exp_TPM.rds, metadata.csv and hallmark.rds in your working directory.
##### 1. Fit the Riaz pretreatment samples and aggregate by patient
library(PathwaySpectra)
library(ggplot2)

expression <- readRDS("exp_TPM.rds")
metadata <- read.csv("metadata.csv", colClasses = "character", check.names = FALSE)
hallmark <- readRDS("hallmark.rds")
rownames(metadata) <- metadata$analysis_id
expression <- expression[, rownames(metadata), drop = FALSE]

fit <- ps_fit_bulk(expression, gene_sets = hallmark, log = TRUE,
  seed = 12345L, exclude_nmf_regex = "^(MT-|RPL|RPS)", num_cores = 1L)
patients <- ps_aggregate_units(fit, metadata, unit = "patient_id")
response <- unique(metadata[, c("patient_id", "response")])
rownames(response) <- response$patient_id
target <- "HALLMARK_INTERFERON_GAMMA_RESPONSE"

##### 2. Plot pretreatment Activity for each patient
activity <- response
activity$Activity <- patients$analysis_activity[activity$patient_id, target]
print(tapply(activity$Activity, activity$response, median))

colours <- c(N = "#78ABC5", R = "#B85C7A")
activity_plot <- ggplot(activity, aes(response, Activity, colour = response, fill = response)) +
  geom_boxplot(outlier.shape = NA, width = 0.52, alpha = 0.28, linewidth = 0.52) +
  geom_point(position = position_jitter(width = 0.10, height = 0, seed = 1L),
             size = 1.6, alpha = 0.75, stroke = 0) +
  scale_colour_manual(values = colours, guide = "none") +
  scale_fill_manual(values = colours, guide = "none") +
  scale_x_discrete(labels = c(N = "Nonresponders (n = 39)", R = "Responders (n = 10)")) +
  labs(x = NULL, y = "Activity", title = "IFN-\u03b3 response") +
  theme_yting(base_size = 10)
if (interactive()) print(activity_plot)

##### 3. Compare responders with nonresponders
market <- ps_market_plot(patients, response, group.by = "response", group.1 = "R",
  group.2 = "N", alpha = TRUE, control_total_load = TRUE,
  market_model = "bounded_logit_lm", market_weighting = "energy",
  top_per_quadrant = 0, label_unknown_top_n = 0, label_pathways = target,
  label_size = 3.4, output = "both")
known <- market$table[market$table$role == "known", , drop = FALSE]
market$plot <- market$plot + theme(
  axis.title = element_text(size = 10), axis.text = element_text(size = 9),
  legend.text = element_text(size = 9), plot.title = element_text(size = 10),
  plot.subtitle = element_text(size = 9))
print(known[known$Pathway == target,
  c("Pathway", "dShare", "dStrength", "market_expected", "alpha", "alpha_quadrant")],
  row.names = FALSE, digits = 8)
if (interactive()) print(market$plot)

##### 4. Save the plots and their source tables
png_device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
set.seed(1L)
ggsave("activity.png", activity_plot, width = 5, height = 3.9, dpi = 600,
       device = png_device, bg = "white")
set.seed(1L)
ggsave("market.png", market$plot, width = 5.4, height = 4.2, dpi = 600,
       device = png_device, bg = "white")
write.csv(activity, "activity.csv", row.names = FALSE)
write.csv(known, "market.csv", row.names = FALSE)
