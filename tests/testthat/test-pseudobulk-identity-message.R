identity_run_fixture <- function(paired = FALSE, pooled = TRUE) {
  fit <- pseudobulk_donors()
  fit$metadata$donor <- if (paired) rep(rep(1:4, 2), each = 2) else fit$membership
  fit$metadata$block <- rep(rep(1:4, 2), each = 2)
  fit$metadata$sample_id <- if (pooled) rep(c("Run1", "Run2"), 8) else rep("Run1", 16)
  fit
}

identity_gene <- function(fit, meta, pair = NULL, method = "welch_t") {
  ps_find_markers(fit, meta, group.by = "group", group.1 = "post", group.2 = "pre",
                  paired_by = pair, method = method, interval_features = character())$table
}

identity_pathway <- function(fit, meta, pair = NULL, test = "welch_t") {
  p <- ps_pathway_plot(fit, meta, group.by = "group", group.1 = "post", group.2 = "pre",
                       paired_by = pair, test = test)
  attr(p, "ps_data")
}

identity_message <- function(expr) {
  err <- tryCatch(expr, error = identity)
  expect_s3_class(err, "error")
  conditionMessage(err)
}

test_that("shared runs explain supplied and saved sample conflicts without permitting a test", {
  for (pooled in c(TRUE, FALSE)) {
    for (paired in c(FALSE, TRUE)) {
      fit <- identity_run_fixture(paired, pooled)
      cells <- fit$metadata
      groups <- cells[c("group", "block")]
      pair <- if (paired) "block" else NULL
      scope <- if (paired) "Multiple pairs" else "Multiple analysis units"
      units <- if (paired) "correctly paired" else "independent"
      for (call in list(identity_gene, identity_pathway)) {
        supplied <- identity_message(call(fit, cells, pair))
        recorded <- identity_message(call(fit, groups, pair))
        expect_match(supplied, "in the supplied sample table", fixed = TRUE)
        expect_match(recorded, "in the sample information saved in fit$metadata", fixed = TRUE)
        for (text in c(supplied, recorded)) {
          expect_match(text, scope, fixed = TRUE)
          expect_match(text, "If you have verified this is a run or library label", fixed = TRUE)
          expect_match(text, paste("biological samples are", units), fixed = TRUE)
          expect_match(text, "pseudobulk aggregation is correct", fixed = TRUE)
          expect_match(text, "copies of the sample table and fit$metadata", fixed = TRUE)
          expect_match(text, "retry without refitting", fixed = TRUE)
          expect_match(text, "resolve sample and donor identity conflicts first", fixed = TRUE)
          expect_identical(grepl("repeated_sample_id|sample_id_maps_to_multiple_pairs", text), FALSE)
        }
      }
      expect_equal(nrow(identity_gene(fit, groups, pair, method = "none")), 1L)
      expect_equal(nrow(identity_pathway(fit, groups, pair, test = "none")), 1L)
    }
  }
})

test_that("correcting confirmed batch labels in both metadata copies preserves valid contrasts", {
  for (paired in c(FALSE, TRUE)) {
    fit <- identity_run_fixture(paired)
    cells <- fit$metadata
    pair <- if (paired) "block" else NULL
    reference <- fit
    reference$metadata$sample_id <- NULL
    clean_cells <- cells
    clean_cells$sample_id <- NULL
    names(cells)[names(cells) == "sample_id"] <- "sequencing_run"
    expect_match(identity_message(identity_gene(fit, cells, pair)), "saved in fit$metadata", fixed = TRUE)
    names(fit$metadata)[names(fit$metadata) == "sample_id"] <- "sequencing_run"
    expect_identical(identity_gene(fit, cells, pair), identity_gene(reference, clean_cells, pair))
    expect_identical(identity_pathway(fit, cells, pair), identity_pathway(reference, clean_cells, pair))
    expect_identical(fit$analysis_metadata, reference$analysis_metadata)
    expect_identical(fit$membership, reference$membership)
  }
})

test_that("phenotype conflicts explain the problem and retain descriptive status and reason", {
  for (pooled in c(TRUE, FALSE)) {
    fit <- identity_run_fixture(pooled = pooled)
    meta <- fit$metadata[c("group", "block")]
    expect_message(result <- ps_phenotype_plot(fit, meta, group.by = "group",
                                               phenotype_type = "categorical", output = "table"),
                   "saved in fit\\$metadata.*Associations are descriptive only")
    expect_identical(unique(result$status), "descriptive_only")
    expect_identical(unique(result$inference_reason), "repeated_sample_id")
    expect_identical(sum(is.finite(result$p_value)), 0L)
  }
})

test_that("actual recorded sample or pooled donor conflicts do not get batch repair advice", {
  fit <- identity_run_fixture()
  fit$metadata$sample_id <- NULL
  meta <- fit$metadata
  fit$analysis_metadata$sample_id[2L] <- fit$analysis_metadata$sample_id[1L]
  for (call in list(identity_gene, identity_pathway)) {
    text <- identity_message(call(fit, meta))
    expect_match(text, "analysis identity recorded in fit$analysis_metadata", fixed = TRUE)
    expect_identical(grepl("without refitting|rename", text), FALSE)
    paired <- identity_message(call(fit, meta, "block"))
    expect_match(paired, "Multiple pairs share the same sample_id", fixed = TRUE)
    expect_false(grepl("paired_by", paired, fixed = TRUE))
  }
  fit <- identity_run_fixture()
  fit$metadata$sample_id <- NULL
  fit$metadata$donor[1L] <- "unrelated-donor"
  meta <- fit$metadata[c("group", "block")]
  for (call in list(identity_gene, identity_pathway)) {
    text <- identity_message(call(fit, meta))
    expect_match(text, "contains more than one donor", fixed = TRUE)
    expect_identical(grepl("without refitting|rename", text), FALSE)
  }
})

test_that("cell types from the same sample need a paired comparison", {
  skip_if_not_installed("Seurat")
  counts <- outer(1:48, 1:80, function(g, i) 5L + (g * (i + 1L)) %% 23L)
  dimnames(counts) <- list(paste0("g", 1:48), paste0("c", 1:80))
  cells <- data.frame(sample_id = rep(paste0("S", 1:4), each = 20),
                      ct = rep(c("Tcell", "Mono"), each = 10, times = 4),
                      row.names = colnames(counts))
  seu <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE), meta.data = cells)
  fit <- suppressMessages(ps_fit_pseudobulk(
    seu, "sample_id", small_bulk_input()$gene_sets, label_column = "ct", k = 2L, verbose = FALSE
  ))
  expect_equal(nrow(fit$analysis_metadata), 8L)
  groups <- list(fit, cells, group.by = "ct", group.1 = "Tcell", group.2 = "Mono")
  markers <- function(...) do.call(ps_find_markers, c(groups, list(method = "welch_t", ...)))
  pathways <- function(...) do.call(ps_pathway_plot, c(groups, list(test = "welch_t", ...)))
  expect_error(markers(), "not independent.*set paired_by")
  expect_error(pathways(), "not independent.*set paired_by")
  expect_true(any(is.finite(markers(paired_by = "sample_id")$table$p_value)))
  p <- pathways(paired_by = "sample_id")
  expect_true(any(is.finite(attr(p, "ps_data")$p_value)))

  note <- character()
  result <- withCallingHandlers(
    ps_phenotype_plot(fit, cells, group.by = "ct", phenotype_type = "categorical", output = "table"),
    message = function(m) {
      note <<- c(note, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("not independent", note)))
  expect_false(any(grepl("paired_by", note)))
  expect_identical(unique(result$status), "descriptive_only")
  expect_false(any(is.finite(result$p_value)))
})
