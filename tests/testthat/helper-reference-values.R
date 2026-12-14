public_measure_fixture <- function() {
  activity <- rbind(s1 = c(A = 2, B = 6, Unknown = 10),
                    s2 = c(A = 3, B = 1, Unknown = 11))
  display <- activity[2:1, , drop = FALSE]
  rownames(display) <- c("c1", "c2")
  object <- structure(list(analysis_activity = activity, activity = display,
                           component_roles = c(A = "known", B = "known", Unknown = "unknown")),
                      class = c("psobj", "list"))
  markers <- small_markers()$table
  markers <- markers[match(c("tied", "positive"), markers$gene),
                     c("gene", "reference_mean", "comparison_mean", "delta",
                       "median_delta", "direction", "n_reference", "n_comparison")]
  rownames(markers) <- NULL
  cost <- small_condition_cost()
  terms <- ps_condition_gene(cost)
  list(analysis_share = ps_known_coefficient_share(object),
       display_share = ps_known_coefficient_share(object, "display"),
       condition_cost = cost$delta_point,
       condition_gene_sample = terms$delta_gene_sample,
       marker_table = markers)
}
