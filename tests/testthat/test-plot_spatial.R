test_that("spatial plotting explains how to create a spatial fit", {
  object <- structure(list(), class = c("psobj", "list"))
  expect_error(ps_spatial_plot(object, "A"), "ps_fit_spatial", fixed = TRUE)
})

test_that("spatial rejects unsupported measures before reading geometry", {
  object <- share_measure_fixture()
  object$origin_api <- "ps_fit_spatial"
  object$seurat <- structure(list(), class = "Seurat")
  expect_error(ps_spatial_plot(object, "A", measure = "share"), 'Choose "known_share"')
  expect_error(ps_spatial_plot(object, "Unknown_Test", measure = "known_share"),
               "Unsupported component.*Unknown_Test")
  expect_error(ps_spatial_plot(object, "Unallocated_Residual", measure = "all_share"),
               "Unsupported component.*Unallocated_Residual")
})

test_that("a Visium image name without an HD bin token uses standard spots", {
  skip_if_not_installed("SeuratObject")
  coordinates <- data.frame(x = c(1, 2), y = c(2, 4),
                            row.names = c("spot1", "spot2"))
  image <- SeuratObject::CreateFOV(coordinates, type = "centroids",
                                   assay = "Spatial", key = "section_")

  expect_identical(.ps_ps_visium_hd_bin_size(image, "section"), NA_real_)
  expect_identical(.ps_ps_visium_hd_bin_size(image, "section_008um"), 8)
})
