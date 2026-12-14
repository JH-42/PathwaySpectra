test_that("a local GMT is cleaned once and retains input details", {
  file <- tempfile(fileext = ".gmt")
  writeLines(c("Pathway_B\tdescription\tg4\tg3", "Pathway_A\tdescription\tg2\tg1\tg1"), file)
  on.exit(unlink(file), add = TRUE)
  loaded <- .ps_gs_load_gene_sets(file, source_type = "file")
  expected <- .ps_fap_clean_gene_set_list(loaded)
  resolve <- .ps_fap_resolve_gene_sets
  environment(resolve) <- list2env(list(.ps_fap_clean_gene_set_list = function(...) {
    stop("GMT data were passed through a second cleanup")
  }), parent = environment(resolve))

  expect_identical(resolve(file, "human")$value, expected)
  expect_identical(names(expected), c("Pathway_B", "Pathway_A"))
  expect_identical(expected[["Pathway_A"]], c("g2", "g1"))
})

test_that("conditions preserve the gene-set input error class", {
  input <- small_bulk_input()
  repeated <- stats::setNames(input$gene_sets[1:2], c("same", "same"))
  expect_error(ps_fit_bulk(input$expression, repeated), class = "ps_gene_set_input_error")
})

test_that("GMT separates a trailing delimiter from a missing member", {
  file <- tempfile(fileext = ".gmt")
  on.exit(unlink(file))
  writeLines("SET\tdescription\tg1\tg2\t", file)
  expect_identical(.ps_rgs_read_gmt(file), list(SET = c("g1", "g2")))

  writeLines("SET\tdescription\tg1\t\tg2", file)
  expect_error(.ps_rgs_read_gmt(file), "SET.*row 1.*empty gene")
})
test_that("the default Hallmark preset uses mapped sets and discards empty ones", {
  fixture <- function(species, db_species, collection, subcollection) {
    expect_identical(species, "Homo sapiens")
    expect_identical(db_species, "HS")
    expect_identical(collection, "H")
    data.frame(gs_name = c("B", "A", "A", "C"), gene_symbol = c("g9", "g2", "g1", NA_character_),
      db_version = "test_release")
  }
  local_mocked_bindings(msigdbr = fixture, .package = "msigdbr")
  inferred <- .ps_fap_resolve_gene_sets("hallmark", "human")
  expect_named(inferred$value, c("A", "B"))
  expect_identical(inferred$value[["A"]], c("g1", "g2"))
  expect_identical(inferred$provider, "msigdbr")
  expect_identical(inferred$db_version, "test_release")
  expect_identical(inferred$value[["C"]], NULL)
})

