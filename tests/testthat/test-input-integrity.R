test_that("the gene ID header can match a selected sample", {
  tab <- data.frame(s1 = c("101", "102"), s1 = c("12", "14"),
                    s2 = c("1", "2"), s3 = "invalid", check.names = FALSE)
  x <- .ps_qb_expression_matrix(tab, tab[[1L]], c("s2", "s1"), .ps_qb_text("en"))
  expected <- cbind(s2 = c(1, 2), s1 = c(12, 14))
  rownames(expected) <- c("101", "102")
  expect_identical(x, expected)
})

test_that("an explicit .rownames gene column takes precedence over row names", {
  skip_if_not_installed("fgsea")
  tab <- data.frame(.rownames = c("a", "b"), score = c(-1, 1),
                    row.names = c("c", "d"))
  sets <- list(small = letters[1:4])
  explicit <- ps_gsea(tab, sets, gene_column = ".rownames")
  fallback <- ps_gsea(tab, sets)
  expect_identical(explicit$ranks, c(b = 1, a = -1))
  expect_identical(fallback$ranks, c(d = 1, c = -1))
  expect_identical(explicit$parameters$gene_from_rownames, FALSE)
  expect_identical(fallback$parameters$gene_from_rownames, TRUE)
})

test_that("GSEA preserves ranks for arrays and matrices with one value per row", {
  skip_if_not_installed("fgsea")
  scaled <- scale(c(2, 4, 3))
  tab <- data.frame(gene = letters[1:3], score = as.numeric(scaled))
  sets <- list(small = letters[1:4])
  expected <- ps_gsea(tab, sets)$ranks
  expect_identical(expected, c(b = 1, c = 0, a = -1))

  tab$score <- scaled
  expect_identical(ps_gsea(tab, sets)$ranks, expected)
  tab$score <- array(as.numeric(scaled), dim = 3L)
  expect_identical(ps_gsea(tab, sets)$ranks, expected)
  tab$score <- as.numeric(scaled)
  tab$gene <- matrix(tab$gene, ncol = 1L)
  expect_identical(ps_gsea(tab, sets)$ranks, expected)
})

test_that("GSEA needs one gene and one score per row", {
  tab <- data.frame(gene = c("a", "b"), score = 1:2)
  expect_error(ps_gsea(tab, gene_column = "score"), "different columns")
  tab$score <- I(matrix(1:4, 2))
  expect_error(ps_gsea(tab), "rank_column must contain one value")
  tab$score <- I(array(1:8, c(2, 2, 2)))
  expect_error(ps_gsea(tab), "rank_column must contain one value")
  tab$gene <- I(matrix(letters[1:4], 2))
  expect_error(ps_gsea(tab), "gene_column must contain one value")
  names(tab) <- c("gene", "gene")
  expect_error(ps_gsea(tab), "duplicate columns")
})

test_that("differences align by exact sample IDs and an unambiguous group", {
  activity <- rbind(s1 = c(A = 2), s2 = c(A = 7))
  meta <- data.frame(arm = c("post", "pre"), row.names = c("s2", "s1"))
  compare <- function(x, meta) {
    ps_diff_plot(list(raw_activity_matrix = x), meta, group.by = "arm",
                 reference.group = "pre")
  }
  expect_equal(compare(activity, meta)$raw$Delta, c(0, 5))
  expect_error(compare(unname(activity), meta), "Matrix sample IDs")
  expect_error(compare(activity, data.frame(arm = meta$arm)), "row names in meta")
  expect_error(compare(activity, cbind(meta, meta)), "unique column names")
  rownames(meta)[1L] <- "s20"
  expect_error(compare(activity, meta), "Missing sample IDs in meta: s2")
})
