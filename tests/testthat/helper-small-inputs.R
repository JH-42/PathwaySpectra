small_bulk_input <- function() {
  rows <- 1:48
  expression <- outer(rows, 1:6, function(i, j) 10 + (i * (j + 1L)) %% 19)
  rownames(expression) <- paste0("g", rows)
  colnames(expression) <- paste0("s", 1:6)
  list(
    expression = expression,
    gene_sets = list(A = paste0("g", 1:8), B = paste0("g", 9:16),
                     C = paste0("g", 17:24))
  )
}

fit_small_bulk <- function() {
  input <- small_bulk_input()
  suppressMessages(ps_fit_bulk(input$expression, input$gene_sets, k = 2L))
}

small_condition_cost <- function() {
  dictionary <- diag(2)
  dimnames(dictionary) <- list(c("g1", "g2"), c("A", "B"))
  expression <- matrix(c(2, 3, 4, 5), 2,
                       dimnames = list(rownames(dictionary), c("s1", "s2")))
  input <- list(complete_component_domain = TRUE, dictionary_matrix = dictionary,
                solver_expression = expression, input_scale = "fixture")
  ps_condition_cost(input, target = "A", contrast_weights = c(s1 = -1, s2 = 1))
}

small_alpha <- function() {
  coords <- data.frame(target = c("A", "B", "C"), dShare = c(-1, 0, 1),
                       dStrength = c(-0.4, 0.1, 0.8), n_nonzero = 12L,
                       n_units = 12L)
  ps_alpha_from_coordinates(coords, market_model = "lm", market_weighting = "uniform")
}

small_markers <- function() {
  expression <- rbind(tied = c(1, 4, 2, 3), positive = c(1, 2, 4, 5))
  colnames(expression) <- paste0("s", 1:4)
  metadata <- data.frame(status = rep(c("ref", "cmp"), each = 2L),
                         row.names = colnames(expression))
  object <- structure(list(analysis_expression = expression, fit_type = "bulk",
                           training_scale = "log2(CPM + 1)",
                           analysis_metadata = metadata,
                           fit = list(known_gene_sets = list(A = rownames(expression)))),
                      class = c("psobj", "list"))
  ps_find_markers(object, metadata, group.by = "status", group.1 = "cmp",
                  group.2 = "ref", method = "none", pathway = "A",
                  interval_features = character())
}
