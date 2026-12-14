test_that("two target-member deletions distinguish the axis band from the strength limit", {
  pathways <- LETTERS[1:4]
  genes <- paste0(rep(pathways, each = 2L), 1:2)
  samples <- paste0("s", seq_len(20L))
  treatment <- rep(0:1, each = 10L)
  varying <- rep(c(0, 0.25), times = 10L)
  dictionary <- kronecker(diag(4), matrix(1, nrow = 2L))
  dimnames(dictionary) <- list(genes, pathways)
  other <- rbind(B = 3 + treatment + varying,
                 C = 4 + varying, D = 6 - treatment + varying)
  expression <- rbind(A1 = 2 + treatment + varying, A2 = 2 + varying,
                      other[rep(rownames(other), each = 2L), ])
  dimnames(expression) <- list(genes, samples)
  activity <- t(crossprod(dictionary, expression) / 2)
  metadata <- data.frame(
    group = ifelse(treatment == 1L, "treat", "ctrl"), row.names = samples
  )
  fit <- structure(list(
    origin_api = "ps_fit_bulk", training_scale = "supplied log-expression",
    analysis_expression = expression, analysis_activity = activity,
    analysis_metadata = metadata,
    fit = list(dictionary_matrix = dictionary, raw_activity_matrix = activity,
      component_roles = data.frame(component = pathways, role = "known"))
  ), class = c("psobj", "list"))
  values <- ps_alpha_gene_sensitivity(fit, metadata, pathway = "A",
    genes = c("A1", "A2"), group.by = "group", group.1 = "treat", group.2 = "ctrl",
    output = "table", control_total_load = FALSE,
    market_model = "lm", market_weighting = "uniform")
  status <- setNames(values$status, values$gene)
  expect_identical(status[["A1"]], "near_axis")
  expect_identical(status[["A2"]], "delta_at_limit")

  predict <- .ps_ags_predict_strength
  local_mocked_bindings(.ps_ags_predict_strength = function(x, market) {
    if (length(x) == 1L) NA_real_ else predict(x, market)
  })
  values <- ps_alpha_gene_sensitivity(fit, metadata, pathway = "A",
    genes = c("A1", "A2"), group.by = "group", group.1 = "treat", group.2 = "ctrl",
    output = "table", control_total_load = FALSE,
    market_model = "lm", market_weighting = "uniform")
  expect_identical(values$status, rep("prediction_not_evaluable", 2L))
})
