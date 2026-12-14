test_that("invalid GSEA colors fail before set resolution", {
  ranks <- data.frame(gene = paste0("gene", 1:20), score = seq(-2, 2, length.out = 20))

  expect_error(
    ps_gsea(ranks, gene_sets = list(), gene_column = "gene", rank_column = "score",
            palette = c("steelblue", "not-a-color", "gray")),
    "not-a-color", fixed = TRUE
  )
})

test_that("GSEA accepts each usable endpoint and negative seeds", {
  for (seed in c(-2147483647L, -123L, 2147483647L)) {
    checked <- .ps_g_gsea_integer(seed, "seed")
    expect_identical(checked, seed)
    expect_identical(.ps_g_gsea_with_seed(checked, 1L), 1L)
  }
})

test_that("GSEA rejects values outside the seed range at its public entry point", {
  coords <- data.frame(gene = "a", statistic = 1)
  for (seed in c(-2147483648, 2147483648)) {
    expect_error(ps_gsea(coords, seed = seed),
                 "seed must be between -2147483647 and 2147483647.", fixed = TRUE)
  }
})

test_that("gene enrichment returns finite scores for eligible gene sets", {
  genes <- paste0("g", seq_len(48L))
  stat <- data.frame(gene = genes, score = seq_along(genes) - 24.25)
  sets <- list(top = tail(genes, 8L), bottom = head(genes, 8L))
  if (!requireNamespace("fgsea", quietly = TRUE)) {
    expect_error(ps_gsea(stat, gene_sets = sets, min_size = 4L, seed = 1L),
                 "requires the suggested package 'fgsea'", fixed = TRUE)
    return(invisible(NULL))
  }
  result <- ps_gsea(stat, gene_sets = sets, min_size = 4L, seed = 1L)
  expect_setequal(result$table$pathway, names(sets))
  expect_true(all(is.finite(result$table$NES)))
  scores <- setNames(result$table$NES, result$table$pathway)
  expect_gt(scores[["top"]], 0)
  expect_lt(scores[["bottom"]], 0)
})


test_that("a named enrichment palette includes all directions", {
  ranks <- data.frame(gene = paste0("gene", seq_len(20L)),
                      score = seq(-2, 2, length.out = 20L))
  expect_error(
    ps_gsea(ranks, gene_sets = list(), gene_column = "gene",
            rank_column = "score", palette = c(up = "red")),
    "palette is missing names: down, neutral", fixed = TRUE
  )
})
