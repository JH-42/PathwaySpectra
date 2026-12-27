##############################################################
############## Plot options and Visium geometry ##############
##############################################################

.ps_ps_spatial_plot_options <- function(dots) {
  allowed <- c("image", "image_scale", "spot_alpha", "border_colour",
               "border_width", "na_colour", "title", "legend_title",
               "boundary", "point_size", "visium_v2_coordinate_order")
  dots <- .ps_fap_check_extra_options(dots, allowed, "ps_spatial_plot")
  defaults <- list(
    image = NULL,
    image_scale = "lowres",
    visium_v2_coordinate_order = "auto",
    spot_alpha = 1,
    border_colour = "#F7F7F7",
    border_width = 0.15,
    na_colour = "#B7BCC4",
    title = NULL,
    legend_title = NULL,
    boundary = NULL,
    point_size = 0.45
  )
  defaults[names(dots)] <- dots
  order <- defaults$visium_v2_coordinate_order
  if (!is.character(order) || length(order) != 1L ||
      !order %in% c("auto", "row_col", "col_row")) {
    stop(
      "visium_v2_coordinate_order must be one of 'auto', 'row_col', or 'col_row'.",
      call. = FALSE
    )
  }
  if (!is.numeric(defaults$spot_alpha) || length(defaults$spot_alpha) != 1L ||
      !is.finite(defaults$spot_alpha) || defaults$spot_alpha < 0 ||
      defaults$spot_alpha > 1) {
    stop("spot_alpha must be one number from 0 to 1.", call. = FALSE)
  }
  if (!is.numeric(defaults$border_width) || length(defaults$border_width) != 1L ||
      !is.finite(defaults$border_width) || defaults$border_width < 0) {
    stop("border_width must be one non-negative number.", call. = FALSE)
  }
  if (!is.numeric(defaults$point_size) || length(defaults$point_size) != 1L ||
      !is.finite(defaults$point_size) || defaults$point_size <= 0) {
    stop("point_size must be one positive number.", call. = FALSE)
  }
  colour_inputs <- c(defaults$border_colour, defaults$na_colour)
  tryCatch(
    grDevices::col2rgb(colour_inputs),
    error = function(e) stop("border_colour and na_colour must be valid colors.",
                             call. = FALSE)
  )
  defaults
}

.ps_ps_spatial_circle_data <- function(centres, radius, vertices = 24L) {
  theta <- seq(0, 2 * pi, length.out = as.integer(vertices) + 1L)
  idx <- rep(seq_len(nrow(centres)), each = length(theta))
  data.frame(
    cell = centres$cell[idx],
    polygon_id = idx,
    x = centres$plot_x[idx] + radius * rep(cos(theta), times = nrow(centres)),
    y = centres$plot_y[idx] + radius * rep(sin(theta), times = nrow(centres)),
    value = centres$value[idx],
    stringsAsFactors = FALSE
  )
}

.ps_ps_visium_array_centres <- function(coordinates, row_column,
                                        scale_factor, width, height,
                                        adapter_label) {
  if (!is.data.frame(coordinates) ||
      !all(row_column %in% colnames(coordinates))) {
    stop(adapter_label, " tissue coordinates must contain ",
         paste(row_column, collapse = " and "), ".", call. = FALSE)
  }
  cells <- rownames(coordinates)
  if (anyNA(cells) || any(!nzchar(cells)) ||
      anyDuplicated(cells)) {
    stop(adapter_label, " tissue-coordinate barcodes must be unique.",
         call. = FALSE)
  }
  fullres_row <- as.numeric(coordinates[[row_column[[1L]]]])
  fullres_col <- as.numeric(coordinates[[row_column[[2L]]]])
  centres <- data.frame(
    cell = cells,
    fullres_row = fullres_row,
    fullres_col = fullres_col,
    plot_x = fullres_col * scale_factor,
    plot_y = height - fullres_row * scale_factor,
    stringsAsFactors = FALSE
  )
  outside <- !is.finite(centres$plot_x) | !is.finite(centres$plot_y) |
    centres$plot_x < 0 | centres$plot_x > width |
    centres$plot_y < 0 | centres$plot_y > height
  if (any(outside)) {
    stop(
      sum(outside), " ", adapter_label,
      " spot/bin centers fall outside the selected raster. ",
      "Check the selected image_scale.",
      call. = FALSE
    )
  }
  centres
}


.ps_ps_visium_v2_indices <- function(object_version) {
  version <- base::package_version(as.character(object_version))
  if (version >= base::package_version("5.3.0")) {
    # Seurat objects updated through the Seurat 5.4 / SeuratObject 5.3
    # coordinate migration store x=imagecol and y=imagerow.
    c("y", "x")
  } else {
    # Seurat objects at object schema <=5.2 store x=imagerow and y=imagecol.
    c("x", "y")
  }
}

.ps_ps_visium_hd_bin_size <- function(image, image_name) {
  labels <- c(image_name, methods::slot(image, "assay"),
              methods::slot(image, "key"))
  labels <- labels[!is.na(labels) & nzchar(labels)]
  parsed <- vapply(labels, function(label) {
    hit <- regmatches(label, regexpr("[0-9]{3}um", label, perl = TRUE))
    if (!length(hit)) return(NA_real_)
    as.numeric(sub("um$", "", hit))
  }, numeric(1L))
  parsed <- parsed[is.finite(parsed) & parsed > 0]

  misc <- if (methods::.hasSlot(image, "misc")) methods::slot(image, "misc") else list()
  misc_keys <- intersect(
    c("bin.size", "bin_size", "bin.size.um", "bin_size_um"), names(misc)
  )
  if (length(misc_keys)) {
    misc_values <- suppressWarnings(as.numeric(unlist(misc[misc_keys],
                                                       use.names = FALSE)))
    parsed <- c(parsed, misc_values[is.finite(misc_values) & misc_values > 0])
  }
  parsed <- unique(parsed)
  if (length(parsed) > 1L) {
    stop("Conflicting Visium HD bin sizes were found in retained metadata.",
         call. = FALSE)
  }
  if (!length(parsed)) NA_real_ else parsed[[1L]]
}

.ps_ps_visium_geometry <- function(image, image_name, image_scale,
                                object_version,
                                visium_v2_coordinate_order = "auto") {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("ps_spatial_plot() requires the Seurat package.", call. = FALSE)
  }
  is_v1 <- inherits(image, "VisiumV1")
  is_v2 <- inherits(image, "VisiumV2")
  raster <- methods::slot(image, "image")
  if (length(dim(raster)) < 2L) {
    stop("The selected Visium image has no evaluable raster.", call. = FALSE)
  }
  coordinates <- Seurat::GetTissueCoordinates(image, scale = NULL)
  scale_factors <- methods::slot(image, "scale.factors")
  image_scale <- match.arg(image_scale, c("lowres", "hires"))
  scale_factor <- scale_factors[[image_scale]]
  if (is.null(scale_factor) || length(scale_factor) != 1L ||
      !is.finite(scale_factor) || scale_factor <= 0) {
    stop("The selected image_scale is absent from the Visium scale factors.",
         call. = FALSE)
  }
  spot_diameter_fullres <- scale_factors[["spot"]]
  if (is.null(spot_diameter_fullres) || length(spot_diameter_fullres) != 1L ||
      !is.finite(spot_diameter_fullres) || spot_diameter_fullres <= 0) {
    stop("The Visium spot/bin diameter is absent from the scale factors.",
         call. = FALSE)
  }
  height <- dim(raster)[1L]
  width <- dim(raster)[2L]

  row_column <- if (is_v1) {
    c("imagerow", "imagecol")
  } else if (visium_v2_coordinate_order == "auto") {
    .ps_ps_visium_v2_indices(object_version)
  } else if (visium_v2_coordinate_order == "row_col") {
    c("x", "y")
  } else {
    c("y", "x")
  }
  class_label <- if (is_v1) "VisiumV1" else "VisiumV2"
  centres <- .ps_ps_visium_array_centres(
    coordinates = coordinates,
    row_column = row_column,
    scale_factor = scale_factor,
    width = width,
    height = height,
    adapter_label = class_label
  )
  spot_radius <- unname(spot_diameter_fullres * scale_factor / 2)
  circle_outside <- centres$plot_x - spot_radius < 0 |
    centres$plot_x + spot_radius > width |
    centres$plot_y - spot_radius < 0 |
    centres$plot_y + spot_radius > height
  if (any(circle_outside)) {
    stop(
      sum(circle_outside), " ", class_label,
      " spot/bin outlines extend outside the selected raster. ",
      "Check the raster extent and coordinate scale.",
      call. = FALSE
    )
  }
  bin_size_um <- if (is_v2) .ps_ps_visium_hd_bin_size(image, image_name) else
    NA_real_
  list(
    image = image,
    raster = raster,
    width = width,
    height = height,
    centres = centres,
    cells = centres$cell,
    # Visium HD capture units are contiguous square bins. Rendering them as
    # squares is geometrically faithful and avoids expanding hundreds of
    # thousands of bins into 24-vertex circle polygons.
    render_mode = if (is.finite(bin_size_um)) "raster_squares" else
      "raster_circles",
    boundary = NA_character_,
    scale_factor = unname(scale_factor),
    image_scale = image_scale,
    spot_radius = spot_radius,
    bin_size_um = bin_size_um,
    visium_v2_coordinate_order = if (is_v2) {
      if (row_column[[1L]] == "x") "row_col" else "col_row"
    },
    visium_v2_coordinate_order_source = if (is_v2) {
      if (visium_v2_coordinate_order == "auto") "auto" else "explicit"
    }
  )
}

##########################################################
############## Field of view and image type ##############
##########################################################

.ps_ps_fov_display_extent <- function(values) {
  r <- range(values, finite = TRUE)
  if (length(r) != 2L || any(!is.finite(r))) {
    stop("FOV geometry contains no finite display coordinates.", call. = FALSE)
  }
  span <- diff(r)
  pad <- if (span > 0) span * 0.02 else max(1, abs(r[[1L]]) * 0.02)
  r + c(-pad, pad)
}

.ps_ps_fov_geometry <- function(image, boundary = NULL) {
  if (!requireNamespace("Seurat", quietly = TRUE) ||
      !requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("FOV plotting requires Seurat and SeuratObject.", call. = FALSE)
  }
  available <- SeuratObject::Boundaries(image)
  if (!length(available)) {
    stop("The selected FOV has no centroid or segmentation boundary.",
         call. = FALSE)
  }
  boundary <- boundary %||% SeuratObject::DefaultBoundary(image)
  if (!is.character(boundary) || length(boundary) != 1L ||
      !boundary %in% available) {
    stop("boundary must name one retained FOV boundary: ",
         paste(available, collapse = ", "), ".", call. = FALSE)
  }
  boundary_object <- image[[boundary]]
  is_centroid <- inherits(boundary_object, "Centroids")
  is_segmentation <- inherits(boundary_object, "Segmentation")
  if (!is_centroid && !is_segmentation) {
    stop(
      "The selected FOV boundary is neither Centroids nor Segmentation; ",
      "no coordinate transform will be guessed.", call. = FALSE
    )
  }
  coordinates <- Seurat::GetTissueCoordinates(
    boundary_object, full = is_segmentation
  )
  if (!is.data.frame(coordinates) ||
      !all(c("x", "y", "cell") %in% colnames(coordinates))) {
    stop("FOV coordinates must contain x, y and cell.", call. = FALSE)
  }
  coordinates$cell <- as.character(coordinates$cell)
  invalid <- is.na(coordinates$cell) | !nzchar(coordinates$cell) |
    !is.finite(coordinates$x) | !is.finite(coordinates$y)
  if (any(invalid)) {
    stop("FOV coordinates contain missing or non-finite geometry.",
         call. = FALSE)
  }
  coordinates$source_x <- as.numeric(coordinates$x)
  coordinates$source_y <- as.numeric(coordinates$y)
  # This fixed mapping mirrors Seurat 5.3 ImageDimPlot(flip_xy = TRUE).
  coordinates$plot_x <- coordinates$source_y
  coordinates$plot_y <- coordinates$source_x
  cells <- unique(coordinates$cell)
  if (is_centroid && (nrow(coordinates) != length(cells))) {
    stop("FOV centroid identifiers must be unique.", call. = FALSE)
  }
  coordinates$polygon_id <- match(coordinates$cell, cells)
  list(
    image = image,
    raster = NULL,
    width = NA_real_,
    height = NA_real_,
    centres = if (is_centroid) coordinates else NULL,
    polygons = if (is_segmentation) coordinates else NULL,
    cells = cells,
    render_mode = if (is_centroid) "coordinate_points" else
      "coordinate_polygons",
    boundary = boundary,
    scale_factor = NA_real_,
    image_scale = NA_character_,
    spot_radius = NA_real_,
    bin_size_um = NA_real_,
    xlim = .ps_ps_fov_display_extent(coordinates$plot_x),
    ylim = .ps_ps_fov_display_extent(coordinates$plot_y)
  )
}

.ps_ps_spatial_geometry <- function(seurat, image_name, image_scale,
                                 boundary = NULL,
                                 visium_v2_coordinate_order = "auto") {
  image <- seurat@images[[image_name]]
  if (visium_v2_coordinate_order != "auto" && !inherits(image, "VisiumV2")) {
    stop("visium_v2_coordinate_order applies only to VisiumV2 images.",
         call. = FALSE)
  }
  if (inherits(image, "VisiumV1") || inherits(image, "VisiumV2")) {
    return(.ps_ps_visium_geometry(
      image, image_name, image_scale, object_version = seurat@version,
      visium_v2_coordinate_order = visium_v2_coordinate_order
    ))
  }
  if (inherits(image, "FOV")) {
    return(.ps_ps_fov_geometry(image, boundary = boundary))
  }
  stop(
    "Unsupported spatial image class: ", paste(class(image), collapse = "/"),
    ". Supported classes are VisiumV1, VisiumV2 (including official HD bins), ",
    "and FOV with Centroids or Segmentation.", call. = FALSE
  )
}

###################################################
############## Spatial pathway plots ##############
###################################################

#' @title Plot a PathwaySpectra result with retained spatial geometry
#' @noMd
#' @description Supports retained Seurat \code{VisiumV1}, version-aware \code{VisiumV2},
#' official Visium HD bins, and \code{FOV} objects containing \code{Centroids} or
#' \code{Segmentation}. Visium HD capture units are rendered as square bins.
#' The color scale shows the selected component's raw Activity by default.
#' With \code{"known_share"}, it shows the percentage of total Known Activity.
#' With \code{"all_share"}, the denominator includes both Known and retained
#' Unknown Activity.
#' For an \code{FOV} without a raster, the plot shows cell centroids or outlines.
#' Partial barcode intersections and unsupported image classes stop with an error.
#' @param psobj A spatial \code{psobj} returned by \code{ps_fit_spatial()} or
#' \code{ps_project_spatial()}.
#' @param pathway One exact pathway or component name.
#' @param measure Raw Activity (\code{"activity"}, default), the paper's Share
#'   (\code{"known_share"}, percentage of total Known Activity), or
#'   \code{"all_share"} (percentage of total Known and retained Unknown Activity),
#'   at each spatial location. Background and Unallocated are outside both Share measures.
#' @param palette Optional continuous color vector. Catalog selectors
#' (\code{"color1"} through \code{"color10"}) are rejected for this continuous
#' scale.
#' @param ... Named display controls: \code{image}, \code{image_scale}
#' (\code{"lowres"} or \code{"hires"}), \code{boundary}, \code{point_size},
#' \code{spot_alpha},
#' \code{border_colour}, \code{border_width}, \code{na_colour}, \code{title},
#' and \code{legend_title}. For VisiumV2 only, \code{visium_v2_coordinate_order}
#' controls how the coordinate getter's \code{x} and \code{y} are interpreted.
#' The default, \code{"auto"}, uses the Seurat object schema. Use
#' \code{"row_col"} when \code{x} is the full-resolution pixel row and
#' \code{y} is the column, or \code{"col_row"} when \code{x} is the column
#' and \code{y} is the row. Choose an explicit order from the coordinate
#' record. Raster scaling and bounds checks are the same for every order.
#' @return A \code{ggplot}. The \code{ps_data} attribute gives the values and
#' coordinates used in the plot. The \code{ps_spatial_info} attribute gives
#' the selected image, its scale, and how the coordinates were interpreted.
#' For VisiumV2, the effective order is recorded in
#' \code{visium_v2_coordinate_order} and its source (\code{"auto"} or
#' \code{"explicit"}) in \code{visium_v2_coordinate_order_source}.
#' @export
#' @examples
#' if (interactive() && requireNamespace("Seurat", quietly = TRUE)) {
#'   archive <- tempfile(fileext = ".zip")
#'   inputs <- tempfile("pathwayspectra-lps-")
#'   utils::download.file(
#'     "https://jh-42.github.io/PathwaySpectra/data/lps-help.zip",
#'     archive, mode = "wb"
#'   )
#'   utils::unzip(archive, exdir = inputs)
#'   counts <- as.matrix(read.csv(file.path(inputs, "expression.csv"),
#'     row.names = 1, check.names = FALSE))
#'   sets <- readRDS(file.path(inputs, "gene_sets.rds"))
#'   # Use count columns as toy cells to illustrate projection.
#'   counts <- Matrix::Matrix(counts, sparse = TRUE)
#'   training <- Seurat::CreateSeuratObject(counts[, 1:6])
#'   fit <- ps_fit_sc(training, gene_sets = sets, species = "mouse",
#'     supercell = FALSE, k = 2L)
#'   spots <- Seurat::CreateSeuratObject(counts[, 7:8], assay = "Spatial")
#'   coordinates <- data.frame(x = c(0, 1), y = c(0, 1),
#'     row.names = colnames(spots))
#'   spots[["section"]] <- SeuratObject::CreateFOV(coordinates,
#'     type = "centroids", assay = "Spatial", key = "section_")
#'   projection <- ps_project_spatial(fit, spots)
#'   pathway <- ps_pathways(projection, "known")[[1L]]
#'   p <- ps_spatial_plot(projection, pathway, image = "section")
#'   if (capabilities("cairo")) {
#'     file <- tempfile(fileext = ".pdf")
#'     ggplot2::ggsave(file, p, device = grDevices::cairo_pdf)
#'     unlink(file)
#'   }
#' }
ps_spatial_plot <- function(psobj, pathway,
                            measure = c("activity", "known_share", "all_share"),
                            palette = NULL, ...) {
  if (!inherits(psobj, "psobj") ||
      !isTRUE(psobj$origin_api %in% c("ps_fit_spatial", "ps_project_spatial"))) {
    stop(
      "psobj must come from ps_fit_spatial() or ps_project_spatial().",
      call. = FALSE
    )
  }
  if (!inherits(psobj$seurat, "Seurat")) {
    stop("The spatial psobj has no retained Seurat object.", call. = FALSE)
  }
  measure <- if (missing(measure)) "activity" else .ps_ks_plot_measure(measure)
  if (!is.character(pathway) || length(pathway) != 1L || is.na(pathway) ||
      !nzchar(pathway)) {
    stop("pathway must be one exact non-empty component name.", call. = FALSE)
  }
  .ps_ks_check_plot_components(psobj, pathway, measure)
  values_matrix <- .ps_ks_plot_values(psobj, measure, unit = "display")
  if (is.null(values_matrix) || is.null(rownames(values_matrix)) ||
      is.null(colnames(values_matrix))) {
    stop("The selected spatial measure is unavailable or unnamed.", call. = FALSE)
  }
  if (!pathway %in% colnames(values_matrix)) {
    stop(
      "pathway was not found for ", measure, ". Available names include: ",
      paste(utils::head(colnames(values_matrix), 8L), collapse = ", "), ".",
      call. = FALSE
    )
  }
  pars <- .ps_ps_spatial_plot_options(list(...))
  if (.ps_ph_is_catalog_palette(palette)) {
    stop("palette='color1'...'color10' is for discrete views; supply a continuous gradient for spatial plots.",
         call. = FALSE)
  }
  palette <- palette %||% c("navy", "firebrick")
  if (!is.character(palette) || length(palette) < 2L || anyNA(palette) ||
      any(!nzchar(palette))) {
    stop("palette must contain at least two valid colors.", call. = FALSE)
  }
  tryCatch(
    grDevices::col2rgb(unname(palette)),
    error = function(e) stop("palette contains an invalid color.", call. = FALSE)
  )

  image_names <- names(psobj$seurat@images)
  if (!length(image_names)) {
    stop("The spatial psobj has no retained image or coordinate geometry.",
         call. = FALSE)
  }
  image_name <- pars$image
  if (is.null(image_name)) {
    if (length(image_names) != 1L) {
      stop(
        "The spatial object contains multiple images; name one with image='...'.",
        call. = FALSE
      )
    }
    image_name <- image_names[[1L]]
  }
  if (!is.character(image_name) || length(image_name) != 1L ||
      !image_name %in% image_names) {
    stop("image must name one retained spatial image: ",
         paste(image_names, collapse = ", "), ".", call. = FALSE)
  }

  geometry <- .ps_ps_spatial_geometry(
    psobj$seurat, image_name = image_name, image_scale = pars$image_scale,
    boundary = pars$boundary,
    visium_v2_coordinate_order = pars$visium_v2_coordinate_order
  )
  missing_scores <- setdiff(geometry$cells, rownames(values_matrix))
  if (length(missing_scores)) {
    stop(
      length(missing_scores),
      " image barcodes have no matching score row for the selected image.",
      call. = FALSE
    )
  }
  cell_values <- stats::setNames(
    as.numeric(values_matrix[geometry$cells, pathway]), geometry$cells
  )
  legend_title <- pars$legend_title %||%
    if (identical(measure, "activity")) "Activity" else paste0(.ps_ks_plot_label(measure), " (%)")
  plot_title <- pars$title %||% .ps_ph_short_component_names(pathway)
  plot_data <- geometry$polygons %||% geometry$centres
  plot_data$value <- unname(cell_values[plot_data$cell])
  mode <- geometry$render_mode
  raster <- mode %in% c("raster_circles", "raster_squares")
  if (raster) {
    p <- ggplot2::ggplot() +
      ggplot2::annotation_raster(
        geometry$raster, xmin = 0, xmax = geometry$width,
        ymin = 0, ymax = geometry$height, interpolate = TRUE
      )
    xlim <- c(0, geometry$width)
    ylim <- c(0, geometry$height)
    if (mode == "raster_circles") {
      circles <- .ps_ps_spatial_circle_data(plot_data, radius = geometry$spot_radius)
      layer <- ggplot2::geom_polygon(
        data = circles,
        ggplot2::aes(x = .data$x, y = .data$y, group = .data$cell, fill = .data$value),
        alpha = pars$spot_alpha, colour = pars$border_colour, linewidth = pars$border_width
      )
    } else {
      layer <- ggplot2::geom_tile(
        data = plot_data,
        ggplot2::aes(x = .data$plot_x, y = .data$plot_y, fill = .data$value),
        width = 2 * geometry$spot_radius, height = 2 * geometry$spot_radius,
        alpha = pars$spot_alpha, colour = pars$border_colour, linewidth = pars$border_width
      )
    }
    labels <- ggplot2::labs(title = plot_title)
  } else {
    xlim <- geometry$xlim
    ylim <- geometry$ylim
    if (mode == "coordinate_points") {
      p <- ggplot2::ggplot(
        plot_data, ggplot2::aes(x = .data$plot_x, y = .data$plot_y, fill = .data$value)
      )
      layer <- ggplot2::geom_point(
        shape = 21, size = pars$point_size, alpha = pars$spot_alpha,
        colour = pars$border_colour, stroke = pars$border_width
      )
    } else {
      p <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(x = .data$plot_x, y = .data$plot_y, group = .data$polygon_id, fill = .data$value)
      )
      layer <- ggplot2::geom_polygon(
        alpha = pars$spot_alpha, colour = pars$border_colour, linewidth = pars$border_width
      )
    }
    labels <- ggplot2::labs(
      title = plot_title, subtitle = if (mode == "coordinate_points") "Cell centroids" else "Cell outlines"
    )
  }
  p <- p + layer + ggplot2::coord_fixed(
    xlim = xlim, ylim = ylim, expand = FALSE, clip = "on"
  ) + labels
  p <- p +
    ggplot2::scale_fill_gradientn(
      colours = unname(palette), na.value = pars$na_colour,
      name = legend_title, labels = .ps_ph_format_number
    ) +
    .ps_ph_plot_theme() +
    ggplot2::theme(
        legend.box.spacing = grid::unit(.8, "mm"),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank()
    )
  info <- list(
    image = image_name,
    image_class = class(geometry$image)[[1L]],
    seurat_object_version = as.character(psobj$seurat@version),
    render_mode = geometry$render_mode,
    boundary = geometry$boundary,
    image_scale = geometry$image_scale,
    scale_factor = geometry$scale_factor,
    bin_size_um = geometry$bin_size_um,
    n_units = length(geometry$cells)
  )
  if (inherits(geometry$image, "VisiumV2")) {
    info$visium_v2_coordinate_order <- geometry$visium_v2_coordinate_order
    info$visium_v2_coordinate_order_source <-
      geometry$visium_v2_coordinate_order_source
  }
  attr(p, "ps_data") <- plot_data
  attr(p, "ps_spatial_info") <- info
  p
}
