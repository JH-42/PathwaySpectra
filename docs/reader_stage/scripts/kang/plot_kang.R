# Read the 16 fitted sample profiles and the matching donor information.
library(PathwaySpectra)
fit <- readRDS("kang_results/kang_pseudobulk_fit.rds")
units <- read.csv("kang_results/donor_condition_units.csv", row.names = 1,
                  colClasses = c(donor_id = "character", condition = "character"),
                  check.names = FALSE)

# Match donor and condition to the rows of the saved fit.
units <- units[rownames(fit$analysis_activity), , drop = FALSE]

target <- "HALLMARK_INTERFERON_ALPHA_RESPONSE"

# Plot one stimulated-minus-control Activity difference per donor.
paired <- ps_pathway_plot(fit, units, group.by = "condition",
                          group.1 = "stim", group.2 = "ctrl", paired_by = "donor_id",
                          pathways = target, type = "delta")
ggplot2::ggsave("kang_results/paired_activity.png", paired, width = 5, height = 4,
                dpi = 300, bg = "white")

# Run the paired test for all Known pathways together, then read the target row.
known <- names(fit$component_roles)[fit$component_roles == "known"]
tests <- ps_pathway_plot(fit, units, group.by = "condition",
                         group.1 = "stim", group.2 = "ctrl", paired_by = "donor_id",
                         pathways = known, type = "lollipop")
test_table <- attr(tests, "ps_data")
write.csv(test_table, "kang_results/paired_pathway_tests.csv", row.names = FALSE)
print(test_table[test_table$pathway == target, c("pathway", "median_delta", "p_value", "q_value")])

# Compare eight stimulated samples with eight controls. Each point is one Known pathway.
market <- ps_market_plot(fit, units, group.by = "condition", group.1 = "stim", group.2 = "ctrl",
                         alpha = TRUE, output = "both", label_pathways = target,
                         top_per_quadrant = 0, label_unknown_top_n = 0)
ggplot2::ggsave("kang_results/market_alpha.png", market$plot, width = 6, height = 4.5,
                dpi = 300, bg = "white")
write.csv(market$table, "kang_results/market_all_programs.csv", row.names = FALSE)
print(market$table[market$table$Pathway == target,
                   c("Pathway", "dShare", "dStrength", "market_expected", "alpha")])

# Refit with equal mean Activity for the target between the two groups.
cost <- ps_condition_cost(fit, target = target, metadata = units, group.by = "condition",
                          group.1 = "stim", group.2 = "ctrl")
cost_table <- data.frame(target = target, status = cost$status, reason = cost$reason,
                         kappa = cost$delta_point, numerical_lower = cost$delta_interval[["lower"]],
                         numerical_upper = cost$delta_interval[["upper"]])
write.csv(cost_table, "kang_results/condition_cost_target.csv", row.names = FALSE)
print(cost_table)
