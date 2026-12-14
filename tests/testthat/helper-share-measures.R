share_measure_fixture <- function() {
  activity <- rbind(s1 = c(2, 1, 3, 9, 80), s2 = c(1, 3, 2, 8, 60),
                    s3 = c(3, 2, 1, 7, 40), s4 = c(0, 0, 2, 6, 20))
  colnames(activity) <- c("A", "B", "Unknown_Test", "Background_noncore", "Unallocated_Residual")
  roles <- stats::setNames(c("known", "known", "unknown", "background", "unallocated"),
                           colnames(activity))
  display <- activity[c(2, 1), , drop = FALSE]
  rownames(display) <- c("c1", "c2")
  metadata <- data.frame(group = c("ref", "ref", "cmp", "cmp"),
                         trait = c(8, 4, 6, 2), row.names = rownames(activity))
  structure(list(activity = display, analysis_activity = activity,
    share = display + 100, analysis_share = activity + 100,
    fit_type = "bulk", analysis_unit = "bulk", analysis_metadata = metadata,
    metadata = metadata, component_roles = roles,
    fit = list(unknown_core = list(Unknown_Test = c("g1", "g2")),
               parameters = list(n_hvg = 2L))), class = c("psobj", "list"))
}

