###################################################
############## Plot colors and theme ##############
###################################################

#' PathwaySpectra colors
#'
#' The named category colors are used by the Hallmark program mapping.
#' Request a number of category colors to select the first colors from the
#' 50-color catalog. The Unknown palette is a color ramp.
#'
#' @param name One of `"category"`, `"grey"`, `"accent"`, `"diverging"`,
#'   `"quadrant"` or `"unknown"`.
#' @param n For category, a number of catalog colors from 1 to 50. If omitted,
#'   return the named Hallmark category colors. For unknown, the number of
#'   colors in the ramp, 30 by default.
#' @return A character vector of colors, named for the semantic mappings.
#' @examples
#' yting_palette("category")
#' yting_palette("category", n = 4)
#' yting_palette("unknown", n = 4)
#' @export
yting_palette <- function(name = c("category", "grey", "accent", "diverging", "quadrant", "unknown"),
                          n = NULL) {
  name <- match.arg(name)
  if (name == "category" && !is.null(n)) {
    return(.ps_pr_catalog_colors(n = n))
  }
  cols <- .ps_palettes[[name]]
  if (name == "unknown") {
    if (is.null(n)) n <- 30L
    if (!.ps_u_is_positive_integer(n)) {
      stop("n must be a positive integer.", call. = FALSE)
    }
    return(grDevices::colorRampPalette(cols)(as.integer(n)))
  }
  if (!is.null(n)) {
    stop("n is only used for the category and unknown palettes.", call. = FALSE)
  }
  cols
}

.ps_pr_catalog_colors <- function(palette = "color1", n = 50L, names = NULL) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 ||
      n != floor(n)) {
    stop("n must be one integer between 1 and 50.", call. = FALSE)
  }
  values <- .ps_palette_sets[[palette]]
  if (n > length(values)) {
    stop("All curated PathwaySpectra categorical palettes provide 50 fixed colors.",
         call. = FALSE)
  }
  n <- as.integer(n)
  out <- values[seq_len(n)]
  if (!is.null(names)) base::names(out) <- names
  out
}

#' Publication theme for PathwaySpectra plots
#'
#' Boxed axes, black text, unshaded facet strips, and a top legend.
#'
#' @param base_size Base font size in points. Defaults to eight.
#' @param base_family Base font family.
#' @param ... Additional settings passed to `ggplot2::theme()`.
#' @return A ggplot2 theme.
#' @examples
#' ggplot2::ggplot(iris, ggplot2::aes(Sepal.Length, Petal.Length)) +
#'   ggplot2::geom_point() + theme_yting()
#' @export
theme_yting <- function(base_size = 8, base_family = "", ...) {
  .ps_ph_plot_theme(base_size = base_size, base_family = base_family) +
    ggplot2::theme(plot.tag = ggplot2::element_text(size = 8, face = "bold")) +
    ggplot2::theme(...)
}

.ps_ph_plot_theme <- function(base_size = 8, base_family = "") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = "black"),
      axis.text = ggplot2::element_text(colour = "black", size = ggplot2::rel(.80)),
      axis.title = ggplot2::element_text(colour = "black", size = ggplot2::rel(.90)),
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = .35),
      axis.ticks.length = grid::unit(.8, "mm"),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = .35),
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "plain", size = ggplot2::rel(1),
        hjust = .5, lineheight = .9, margin = ggplot2::margin(0, 0, .15, 0, "pt")),
      plot.subtitle = ggplot2::element_text(colour = "black", size = ggplot2::rel(.82),
        hjust = .5, lineheight = .9, margin = ggplot2::margin(0, 0, .15, 0, "pt")),
      legend.position = "top", legend.justification = "left", legend.box = "horizontal",
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = grid::unit(1, "mm"),
      legend.spacing.x = grid::unit(1, "mm"),
      legend.spacing.y = grid::unit(.5, "mm"),
      legend.key.size = grid::unit(2.2, "mm"),
      legend.title = ggplot2::element_text(size = ggplot2::rel(.82)),
      legend.text = ggplot2::element_text(size = ggplot2::rel(.80)),
      legend.key = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = "black", size = ggplot2::rel(.82)),
      plot.margin = ggplot2::margin(3, 3, 3, 3, unit = "pt"),
      legend.key.spacing.x = grid::unit(.5, "mm"),
      legend.key.spacing.y = grid::unit(.5, "mm")
    )
}

##############################################################
############## Pathway labels and color mapping ##############
##############################################################

# Display labels are separate from the pathway IDs used in the table.
.ps_rmar_market_labels <- function(ids, label_format = c("pretty", "id")) {
  ids <- as.character(ids)
  if (match.arg(label_format) == "id") return(ids)
  names_short <- c(
    TNFA_SIGNALING_VIA_NFKB = "TNF-\u03B1/NF-\u03BAB",
    INTERFERON_GAMMA_RESPONSE = "IFN-\u03B3 response",
    INTERFERON_ALPHA_RESPONSE = "IFN-\u03B1 response",
    IL6_JAK_STAT3_SIGNALING = "IL6\u2013JAK\u2013STAT3",
    IL2_STAT5_SIGNALING = "IL2\u2013STAT5",
    ALLOGRAFT_REJECTION = "Allograft rejection",
    INFLAMMATORY_RESPONSE = "Inflammatory response",
    EPITHELIAL_MESENCHYMAL_TRANSITION = "EMT",
    PI3K_AKT_MTOR_SIGNALING = "PI3K\u2013AKT\u2013mTOR", MTORC1_SIGNALING = "mTORC1",
    KRAS_SIGNALING_UP = "KRAS signaling up", KRAS_SIGNALING_DN = "KRAS signaling dn",
    E2F_TARGETS = "E2F targets", G2M_CHECKPOINT = "G2M checkpoint",
    MYC_TARGETS_V1 = "MYC targets V1", MYC_TARGETS_V2 = "MYC targets V2",
    OXIDATIVE_PHOSPHORYLATION = "OXPHOS", UNFOLDED_PROTEIN_RESPONSE = "UPR",
    UV_RESPONSE_UP = "UV response up", UV_RESPONSE_DN = "UV response dn",
    TGF_BETA_SIGNALING = "TGF-\u03B2", WNT_BETA_CATENIN_SIGNALING = "WNT\u2013\u03B2-catenin",
    ESTROGEN_RESPONSE_EARLY = "Estrogen early", ESTROGEN_RESPONSE_LATE = "Estrogen late",
    REACTIVE_OXYGEN_SPECIES_PATHWAY = "ROS", P53_PATHWAY = "p53",
    PANCREAS_BETA_CELLS = "Pancreas \u03B2 cells", FATTY_ACID_METABOLISM = "Fatty acid metab.",
    BILE_ACID_METABOLISM = "Bile acid metab.", XENOBIOTIC_METABOLISM = "Xenobiotic metab.",
    HEME_METABOLISM = "Heme metab.", CHOLESTEROL_HOMEOSTASIS = "Cholesterol",
    DNA_REPAIR = "DNA repair", MITOTIC_SPINDLE = "Mitotic spindle",
    PROTEIN_SECRETION = "Protein secretion", APICAL_JUNCTION = "Apical junction",
    APICAL_SURFACE = "Apical surface", NOTCH_SIGNALING = "Notch",
    HEDGEHOG_SIGNALING = "Hedgehog", ANDROGEN_RESPONSE = "Androgen", SPERMATOGENESIS = "Spermatogenesis",
    MYOGENESIS = "Myogenesis", ADIPOGENESIS = "Adipogenesis", ANGIOGENESIS = "Angiogenesis",
    HYPOXIA = "Hypoxia", GLYCOLYSIS = "Glycolysis", APOPTOSIS = "Apoptosis",
    COAGULATION = "Coagulation", COMPLEMENT = "Complement", PEROXISOME = "Peroxisome"
  )
  keys <- sub("^(HALLMARK|KEGG|REACTOME|GOBP|GOMF|GOCC)_", "", ids)
  labels <- gsub("_", " ", keys, fixed = TRUE)
  hallmark <- startsWith(ids, "HALLMARK_") & keys %in% names(names_short)
  labels[hallmark] <- unname(names_short[keys[hallmark]])
  modules <- grepl("^Unknown[ _]Core[ _]0*[0-9]+$", ids, ignore.case = TRUE)
  labels[modules] <- paste("Unknown module", as.integer(sub(".*[ _]", "", ids[modules])))
  labels[ids %in% "Unknown_total"] <- "Unknown modules"
  labels[ids %in%
    c("Other_known_pathways", "Other known pathways",
    "Other Known pathways")] <- "Other Known pathways"
  # Distinguish different databases without changing repeated occurrences of one ID.
  first <- !duplicated(ids)
  keys <- labels[first]
  collisions <- keys[duplicated(keys)]
  clash <- labels %in% collisions
  labels[clash] <- ids[clash]
  labels
}

.ps_ph_is_catalog_palette <- function(palette) {
  is.character(palette) && length(palette) == 1L && !is.na(palette) &&
    palette %in% names(.ps_palette_sets)
}

.ps_ph_palette_for <- function(levels, palette = NULL, default = NULL) {
  levels <- unique(as.character(levels))
  if (!length(levels)) return(character())
  if (is.null(palette)) {
    if (is.null(default))
      return(.ps_pr_catalog_colors(palette = "color1", n = length(levels), names = levels))
    if (is.null(names(default)) || !all(levels %in% names(default))) {
      stop("Internal default palette must be named for every displayed class.",
           call. = FALSE)
    }
    return(default[levels])
  }
  if (.ps_ph_is_catalog_palette(palette)) {
    return(.ps_pr_catalog_colors(palette = palette, n = length(levels), names = levels))
  }
  if (!is.character(palette) || anyNA(palette) || any(!nzchar(palette))) {
    stop("palette must be a non-empty character vector of color values.", call. = FALSE)
  }
  if (!is.null(names(palette)) && all(nzchar(names(palette)))) {
    missing <- setdiff(levels, names(palette))
    if (length(missing)) {
      stop("palette is missing names: ", paste(missing, collapse = ", "), ".",
           call. = FALSE)
    }
    return(palette[levels])
  }
  if (length(palette) < length(levels)) {
    stop("palette supplies fewer values than the number of displayed classes.",
         call. = FALSE)
  }
  stats::setNames(palette[seq_along(levels)], levels)
}

# Keep colors tied to their classes even when a class is absent from the plot.
.ps_ph_map_role_colors <- function(levels, palette = NULL, default,
                                     semantic_levels = names(default)) {
  semantic_levels <- as.character(semantic_levels)
  levels <- semantic_levels[semantic_levels %in% unique(as.character(levels))]
  if (.ps_ph_is_catalog_palette(palette)) {
    stop("Catalog palettes (color1 to color10) are for categories. ",
         "Name colors by class or supply them in this order: ",
         paste(semantic_levels, collapse = ", "), ".", call. = FALSE)
  }
  if (is.null(palette)) return(.ps_ph_palette_for(levels, default = default))
  if (!is.null(names(palette))) {
    if (anyNA(names(palette)) || any(!nzchar(names(palette))) ||
        anyDuplicated(names(palette))) {
      stop("Use a unique, non-empty class name for each named color.",
           call. = FALSE)
    }
    return(.ps_ph_palette_for(levels, palette = palette))
  }
  if (!is.character(palette) || anyNA(palette) || any(!nzchar(palette)) ||
      length(palette) < length(semantic_levels)) {
    stop("Supply one color for each class in this order: ",
         paste(semantic_levels, collapse = ", "), ". You can also name the colors by class.",
         call. = FALSE)
  }
  stats::setNames(palette[seq_along(semantic_levels)], semantic_levels)[levels]
}

#############################################
############## Palette catalog ##############
#############################################

# `color1` is the PathwaySpectra categorical palette.
# The remaining palettes preserve colors from named published figures and,
# where fewer than 50 source colors exist, add documented source-anchored
# extensions. They are not continuous, sequential, or diverging scales.

.ps_palette_sets <- list(
  color1 = c(
    "#B94E78", "#537CC3", "#D7AD54", "#54B6E4", "#5A7C35",
    "#008C96", "#C36E55", "#66BC92", "#795B43", "#3F5E78",
    "#B1883B", "#465F91", "#D39A57", "#3D8095", "#98813E",
    "#5B63A5", "#B47C3C", "#91A8CC", "#D48967", "#4D91A3",
    "#A77A59", "#7C9FD0", "#C39B42", "#62A6B1", "#9B6047",
    "#8DC9B0", "#6C5789", "#D09A7C", "#83ACD0", "#9E526D",
    "#7DBBA4", "#4A667C", "#C8715B", "#876994", "#667D47",
    "#A45A88", "#748F55", "#BB7096", "#496F55", "#E0A0B5",
    "#C35D6F", "#A58BC2", "#3E907E", "#7766A3", "#5CB7AE",
    "#2E8572", "#8A6FB0", "#6EA17B", "#3E765F", "#D986A5"
  ),
  color2 = c(
    "#4E695B", "#5B3006", "#233C5B", "#597FC6", "#F8C755",
    "#BE4C26", "#C3D1DA", "#63A686", "#F4CEC3", "#362027",
    "#6F723F", "#F6831B", "#AEAEB0", "#9C6469", "#001A9A",
    "#A39E78", "#DE5A07", "#8EB5D7", "#A31001", "#314937",
    "#72AF5A", "#781B15", "#EEA172", "#628088", "#8A4E1C",
    "#EBC3A7", "#6793A4", "#60545A", "#BBB788", "#D9A996",
    "#537E41", "#BE6E23", "#4E2927", "#465F32", "#2B5777",
    "#D5ABAB", "#C7E0C6", "#FCDB97", "#784D47", "#656E68",
    "#E16040", "#F4BA81", "#869A94", "#1F1515", "#FF7F55",
    "#7ECDAD", "#1E8F64", "#406B9C", "#F4AD3A", "#8C6527"
  ),
  color3 = c(
    "#5583FF", "#FFD300", "#0000FF", "#005300", "#FF0000",
    "#1E1428", "#78F6DF", "#AB1E66", "#BD808C", "#5AC5F4",
    "#75D29C", "#567D09", "#F4BC7D", "#B42FA1", "#2EC4AD",
    "#62252E", "#BF695E", "#FF00B6", "#54693D", "#4C4CB9",
    "#F67D13", "#E7E685", "#F6556E", "#21C457", "#592F02",
    "#A1A2F0", "#A96015", "#AA0505", "#009FFF", "#ACAA3E",
    "#30303C", "#C0153E", "#C0835D", "#000033", "#CC9F16",
    "#E51E7A", "#00FF00", "#946950", "#8A13CC", "#477C60",
    "#9A4D42", "#7173C1", "#05613D", "#AD586B", "#91CC29",
    "#AE38FA", "#06192B", "#FE7DB3", "#246FAE", "#00FFBE"
  ),
  color4 = c(
    "#000080", "#31A354", "#AC43BD", "#F3C2B6", "#C7EA46",
    "#8EE4FB", "#686868", "#AA0805", "#570428", "#969696",
    "#9C9EDE", "#268295", "#FD8D3C", "#8C6D31", "#96A580",
    "#622A0F", "#00567A", "#E7CB94", "#FF0800", "#AD1555",
    "#E7BA52", "#393B79", "#CE6DBD", "#12805D", "#D6616B",
    "#5267C4", "#A74E1B", "#C64B8C", "#9D972C", "#461951",
    "#6BAED6", "#E7969C", "#7F5D4A", "#7B4173", "#484901",
    "#3182BD", "#7DD0AC", "#B98718", "#DBCEFB", "#843C39",
    "#B5CF6B", "#A0768D", "#637939", "#B1886E", "#C2DAFB",
    "#DE9ED6", "#76709B", "#F1765A", "#C7C7C7", "#CEDB9C"
  ),
  color5 = c(
    "#CB3F7A", "#6EEAC5", "#4E2DA6", "#A1AF1B", "#115D52",
    "#D1BFEC", "#239EB3", "#AC4B23", "#2371D0", "#F6BB86",
    "#D56366", "#8B5172", "#C67225", "#27C3C7", "#FEC8BA",
    "#8563A8", "#FC7E9D", "#27BB97", "#156B85", "#67F14F",
    "#B089B9", "#8F32CE", "#939B63", "#9B636A", "#A1DEF0",
    "#ED2BB1", "#11E38C", "#49BDE5", "#BB8B76", "#1A4681",
    "#5C869F", "#80B376", "#FC9F7E", "#812050", "#518A73",
    "#BFA277", "#86A8C0", "#7D444C", "#70408A", "#FACF68",
    "#F491E6", "#FF6347", "#42AB2E", "#2D7D7F", "#8F92C6",
    "#B2D27A", "#5152D4", "#B69227", "#A93692", "#D00745"
  ),
  color6 = c(
    "#1D6D1F", "#C82565", "#38B5FC", "#A67649", "#F3D426",
    "#286579", "#DBC6F7", "#1DFEE1", "#7B9188", "#F5CDAF",
    "#D6061A", "#B1941D", "#EB1FCB", "#716A98", "#5EBF72",
    "#13B6B0", "#FFB2BE", "#506356", "#2381C5", "#6533ED",
    "#FA62A0", "#90A479", "#BA5416", "#646BFB", "#F283E3",
    "#9F6F7A", "#6A7440", "#B8D1F7", "#F2BD80", "#A764A5",
    "#9698DC", "#D59E9A", "#CAF243", "#4F8C9D", "#2F5BB1",
    "#318B68", "#735B20", "#20F53D", "#F6932E", "#8C3BA0",
    "#7F5447", "#B1B753", "#83E3F0", "#B06BF0", "#FD5917",
    "#6C9921", "#B1A186", "#97B8C4", "#C3E8AE", "#E36F6F"
  ),
  color7 = c(
    "#8B6297", "#82A6A9", "#E290F7", "#F4899C", "#334BAC",
    "#92204B", "#FAAB5C", "#DF4815", "#304A4F", "#7A89E4",
    "#E12690", "#24647D", "#24A8BC", "#472E5E", "#BED4DD",
    "#FA3F71", "#FF7021", "#66737B", "#D01754", "#AD5500",
    "#6B5E7A", "#75C1FE", "#89909C", "#44445F", "#CF743E",
    "#9170C2", "#2F94BA", "#D76D5C", "#C36ED7", "#A6ACDD",
    "#606CB2", "#A22A7B", "#38CBE1", "#F79071", "#8B1B9F",
    "#F81DC8", "#A1B1C1", "#4D5460", "#CE3030", "#619DDF",
    "#6F4675", "#207683", "#8D8ABC", "#8DC1D8", "#A54AB9",
    "#B593C8", "#1470B1", "#C67B05", "#7351A2", "#E273B7"
  ),
  color8 = c(
    "#F195AF", "#0D67A6", "#76B4FC", "#F7D40F", "#8D5D02",
    "#75BB3F", "#CE3071", "#8C75C0", "#FEB497", "#D85454",
    "#8D5BC1", "#1B8C41", "#B6BB2A", "#FFA9A9", "#D76131",
    "#F0BB71", "#B478DD", "#DF6990", "#C94C35", "#D79670",
    "#7D8DCF", "#D26BCA", "#D59A1C", "#A9642D", "#049D66",
    "#AC5762", "#AF4603", "#A48027", "#F58562", "#FFB81B",
    "#39BE8E", "#A8AAF0", "#D7DE2A", "#5C9927", "#4C60A3",
    "#EE7F7F", "#F18A27", "#26BEF1", "#884A9E", "#B4A642",
    "#427803", "#5084BD", "#CB853C", "#D7DC7D", "#9B533D",
    "#B346AB", "#DCC46D", "#2B9BC4", "#BB725E", "#20AF52"
  ),
  color9 = c(
    "#02609E", "#BF8425", "#A12B69", "#262738", "#967FB7",
    "#BED4F5", "#A72104", "#F989A3", "#550713", "#9E6B63",
    "#8AB4EA", "#0D255A", "#7072C7", "#864A3E", "#CE7D6D",
    "#EAA127", "#C05086", "#93ACAB", "#722401", "#157E8C",
    "#96C9DA", "#530331", "#9A5B02", "#FBBC7E", "#4B55A5",
    "#F1536E", "#0D8BBB", "#F57F20", "#B8E1D9", "#6E26AA",
    "#FF4D9A", "#935867", "#410465", "#EA7839", "#842E41",
    "#45478E", "#80B19E", "#7C93B3", "#786292", "#58E4FB",
    "#B73441", "#192093", "#C35A00", "#5EAACD", "#4B515E",
    "#930A21", "#2B7BD0", "#D74E33", "#874FC2", "#FAA18F"
  ),
  color10 = c(
    "#585F79", "#C96D9E", "#6F2505", "#CED97E", "#9174E1",
    "#A06908", "#F9C1EF", "#31144A", "#BC8A82", "#A5345B",
    "#9390C6", "#D5981B", "#AC676A", "#775CAD", "#4DC0F7",
    "#ECD317", "#9D5897", "#F086D9", "#213617", "#723280",
    "#7D1A23", "#5986C9", "#24236F", "#7E4B49", "#88740D",
    "#D8CEE9", "#035F80", "#EC766C", "#BB75C8", "#CE7220",
    "#4F07AA", "#4066B1", "#192243", "#A2B3ED", "#955935",
    "#56445D", "#BC9CC5", "#9DA845", "#25345F", "#217EA6",
    "#AF906F", "#384B85", "#555D42", "#F5B696", "#221B5E",
    "#583604", "#FAA2B9", "#DEC07D", "#7E738F", "#A6552A"
  )
)

.ps_palettes <- list(
  grey = c("#1A1A1A", "#4D4D4D", "#8C8C8C", "#BDBDBD", "#E6E6E6"),
  accent = c(focus = "#BE5A7E", tracked = "#7E6AA3", method = "#7A86B8"),
  diverging = c("#7CCBCB", "#BEE5E5", "#FFFFFF", "#F8D3E1", "#F0A6C3"),
  category = c(Immune = "#4D4D4D", Signaling = "#4A6A95", Proliferation = "#A28949",
               Development = "#7CB98A", Metabolic = "#95C5BC", `DNA damage` = "#B78EBA",
               `Cell component` = "#8C8C8C", Pathway = "#AA6D5B"),
  quadrant = c(`Double Down` = "#C0553C", `Value Trap` = "#B0813E",
               `Clean Cut` = "#345F9C", `Cash Drag` = "#5B8FA8"),
  unknown = c("#5C5C1F", "#7B7B2A", "#969633")
)

############################################
############## Program colors ##############
############################################

.ps_known_colors <- unique(c(
  "#C0553C", "#345F9C", "#4C9A5C", "#94588F", "#B0813E", "#1E8E9E",
  .ps_palette_sets$color1
))

.ps_pr_label_text_color <- function(hex) {
  absent <- is.na(hex)
  hex[absent] <- "#FFFFFF"
  rgb <- grDevices::col2rgb(hex) / 255
  linear <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  luminance <- as.numeric(crossprod(c(0.2126, 0.7152, 0.0722), linear))
  # 0.03310477 is the relative luminance of #333333.
  dark <- (luminance + 0.05) / (0.03310477 + 0.05)
  white <- 1.05 / (luminance + 0.05)
  ifelse(white > dark, "#FFFFFF", "#333333")
}

.ps_hallmark_categories <- list(
  Immune = c(
    "ALLOGRAFT_REJECTION", "COAGULATION", "COMPLEMENT", "INTERFERON_ALPHA_RESPONSE",
    "INTERFERON_GAMMA_RESPONSE", "IL6_JAK_STAT3_SIGNALING", "INFLAMMATORY_RESPONSE"
  ),
  Signaling = c(
    "IL2_STAT5_SIGNALING", "KRAS_SIGNALING_DN", "KRAS_SIGNALING_UP", "MTORC1_SIGNALING",
    "NOTCH_SIGNALING", "PI3K_AKT_MTOR_SIGNALING", "HEDGEHOG_SIGNALING",
    "TGF_BETA_SIGNALING", "TNFA_SIGNALING_VIA_NFKB", "WNT_BETA_CATENIN_SIGNALING"
  ),
  Proliferation = c(
    "E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS_V1", "MYC_TARGETS_V2", "P53_PATHWAY",
    "MITOTIC_SPINDLE"
  ),
  Development = c(
    "ADIPOGENESIS", "ANGIOGENESIS", "EPITHELIAL_MESENCHYMAL_TRANSITION", "MYOGENESIS",
    "SPERMATOGENESIS", "PANCREAS_BETA_CELLS"
  ),
  Metabolic = c(
    "BILE_ACID_METABOLISM", "CHOLESTEROL_HOMEOSTASIS", "FATTY_ACID_METABOLISM",
    "GLYCOLYSIS", "HEME_METABOLISM", "OXIDATIVE_PHOSPHORYLATION", "XENOBIOTIC_METABOLISM"
  ),
  `DNA damage` = c("DNA_REPAIR", "UV_RESPONSE_DN", "UV_RESPONSE_UP"),
  `Cell component` = c("APICAL_JUNCTION", "APICAL_SURFACE", "PEROXISOME"),
  Pathway = c(
    "ESTROGEN_RESPONSE_EARLY", "ESTROGEN_RESPONSE_LATE", "ANDROGEN_RESPONSE", "APOPTOSIS",
    "HYPOXIA", "PROTEIN_SECRETION", "REACTIVE_OXYGEN_SPECIES_PATHWAY",
    "UNFOLDED_PROTEIN_RESPONSE"
  )
)

.ps_pr_program_category <- function(x) {
  map <- stats::setNames(rep(names(.ps_hallmark_categories), lengths(.ps_hallmark_categories)),
                         paste0("HALLMARK_", unlist(.ps_hallmark_categories, use.names = FALSE)))
  out <- unname(map[x])
  out[is.na(out)] <- "Pathway"
  out[grepl("^Unknown($|[_-]Module([_-]|$))", x, ignore.case = TRUE)] <- "Unknown"
  out[x %in% c("Other", "Other Known")] <- "Other"
  stats::setNames(out, x)
}

.ps_pr_program_colors <- function(x, stack_ids = NULL) {
  cls <- .ps_pr_program_category(x)
  pal <- yting_palette("category")
  out <- unname(pal[cls])
  for (cat in names(.ps_hallmark_categories)) {
    keys <- paste0("HALLMARK_", .ps_hallmark_categories[[cat]])
    idx <- match(x, keys)
    hit <- !is.na(idx)
    out[hit] <- grDevices::colorRampPalette(c(pal[[cat]], "#F2F2F2"))(4L)[(idx[hit] - 1L) %% 4L + 1L]
  }
  out[cls == "Unknown"] <- yting_palette("grey")[[4L]]
  out[cls == "Other"] <- yting_palette("grey")[[5L]]
  names(out) <- x
  if (length(stack_ids)) out[stack_ids] <- .ps_pr_stack_colors(out[stack_ids])
  # Set the UPR tint last so the other stack colors keep their order.
  out[x == "HALLMARK_UNFOLDED_PROTEIN_RESPONSE"] <- "#E6AE9B"
  out
}

# Keep distinct Hallmark tints and reserve gray for pooled categories.
.ps_pr_stack_colors <- function(colors) {
  if (!length(colors)) return(colors)
  custom <- !startsWith(names(colors), "HALLMARK_")
  replace <- custom | colors == "#F2F2F2" | duplicated(colors)
  if (!any(replace)) return(colors)
  available <- setdiff(.ps_known_colors, colors[!replace])
  colors[replace] <- rep_len(available, sum(replace))
  colors
}

.ps_pr_unknown_colors <- function(x) {
  if (!length(x)) return(stats::setNames(character(), character()))
  id <- suppressWarnings(as.integer(sub("^Unknown[_-](?:Core|Module)[_-]([0-9]+).*$", "\\1", x, ignore.case = TRUE, perl = TRUE)))
  good <- !is.na(id) & id > 0L
  id[!good] <- match(x[!good], unique(x[!good])) + if (any(good)) max(id[good]) else 0L
  # Existing muted categorical colors, with a stable five-hue prefix.
  first <- c(2L, 7L, 6L, 34L, 3L)
  bank <- .ps_palette_sets$color1[c(first, setdiff(seq_along(.ps_palette_sets$color1), first))]
  cols <- bank[(id - 1L) %% length(bank) + 1L]
  stats::setNames(cols, x)
}
