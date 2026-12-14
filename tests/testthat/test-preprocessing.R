

test_that("raw counts reject a zero-library cell before fitting", {
  skip_if_not_installed("Seurat")
  input <- matrix(c(5, 4, 0, 0), 2L,
                  dimnames = list(c("g1", "g2"), c("c1", "empty")))
  counts <- methods::as(Matrix::Matrix(input, sparse = TRUE), "generalMatrix")
  seu <- SeuratObject::CreateSeuratObject(counts)
  expect_error(.ps_fap_get_seurat_counts(seu, "RNA", "counts"),
               "zero-library cell: empty")
})
