##############################################
############## Gene set loading ##############
##############################################

# Gene IDs are matched exactly. Preserve case and punctuation, without
# alias conversion, so the same identifiers reach every input route.
.ps_gs_load_gene_sets <- function(source,
                           source_type = c("file", "msigdb"),
                           organism = c("human", "mouse"),
                           collection = NULL,
                           subcollection = NULL,
                           gene_id_type = c("symbol", "ensembl")) {
  source_type <- match.arg(source_type)
  gene_id_type <- .ps_gs_match_gene_id_type(gene_id_type)
  organism <- match.arg(organism)

  if (source_type == "file") {
    out <- .ps_rgs_prepare_gene_sets(.ps_rgs_read_gmt(source))
    attr(out, "input_source_type") <- source_type
    return(out)
  }

  species <- if (organism == "human") "Homo sapiens" else "Mus musculus"
  fetch <- msigdbr::msigdbr
  api <- names(formals(fetch))
  args <- list(species = species)
  if ("db_species" %in% api) args$db_species <- "HS"
  if ("collection" %in% api) {
    args$collection <- collection
    args$subcollection <- subcollection
  } else {
    args$category <- collection
    args$subcategory <- subcollection
  }
  requested <- paste(c(collection, subcollection), collapse = "/")
  msigdb_data <- tryCatch(do.call(fetch, args), error = function(e) {
    stop("Could not load MSigDB ", requested, " for ", species, ": ",
         conditionMessage(e), call. = FALSE)
  })
  gene_id_column <- if (gene_id_type == "ensembl") "ensembl_gene" else "gene_symbol"
  if (!gene_id_column %in% colnames(msigdb_data)) {
    stop("MSigDB ", requested, " for ", species,
         " has no output gene ID column '", gene_id_column, "'.", call. = FALSE)
  }
  sets <- msigdb_data$gs_name
  if (!length(sets) || anyNA(sets) || any(!nzchar(trimws(sets)))) {
    stop("MSigDB ", requested, " for ", species,
         " returned no gene sets or missing set names.", call. = FALSE)
  }
  ids <- msigdb_data[[gene_id_column]]
  missing_id <- is.na(ids) | !nzchar(trimws(ids))
  set_names <- sort(unique(sets), method = "radix")
  gene_sets_list <- split(ids[!missing_id], factor(sets[!missing_id], levels = set_names))
  gene_sets_list <- gene_sets_list[lengths(gene_sets_list) > 0L]
  gene_sets_list <- lapply(gene_sets_list, sort, method = "radix")
  attr(gene_sets_list, "msigdb_provenance") <- list(
    provider = "msigdbr", provider_version = as.character(getNamespaceVersion("msigdbr")),
    db_version = if ("db_version" %in% names(msigdb_data)) unique(msigdb_data$db_version) else NA_character_
  )
  message(paste(c("Loaded", length(gene_sets_list), "gene sets from MSigDB",
                  collection, subcollection[nzchar(subcollection)],
                  "using", gene_id_type, "IDs"), collapse = " "))
  gene_sets_list
}

.ps_gs_match_gene_id_type <- function(gene_id_type) {
  if (identical(gene_id_type, c("symbol", "ensembl"))) gene_id_type <- "symbol"
  if (is.character(gene_id_type) && length(gene_id_type) == 1L && !is.na(gene_id_type)) {
    id <- tolower(trimws(gene_id_type))
    if (id %in% c("symbol", "ensembl")) return(id)
  }
  stop("gene_id_type must be 'symbol' or 'ensembl'.", call. = FALSE)
}

.ps_gs_find_msigdb_set <- function(key, collection, subcollections) {
  available <- msigdbr::msigdbr_collections
  args <- if ("db_species" %in% names(formals(available))) list(db_species = "HS") else list()
  info <- tryCatch(do.call(available, args), error = function(e) {
    stop("Could not resolve MSigDB preset '", key, "': ", conditionMessage(e), call. = FALSE)
  })
  top <- if ("gs_collection" %in% names(info)) info$gs_collection else info$gs_cat
  sub <- if ("gs_subcollection" %in% names(info)) info$gs_subcollection else info$gs_subcat
  selected <- subcollections[subcollections %in% sub[top %in% collection]]
  if (!length(selected)) {
    stop("MSigDB preset '", key, "' needs ", collection, "/",
         paste(subcollections, collapse = " or "), " in the installed human MSigDB resource.",
         call. = FALSE)
  }
  selected[[1L]]
}

###########################################################
############## Membership and module overlap ##############
###########################################################

# Keep member and pathway order, including sets with no matching genes.
.ps_gs_map <- function(sets, universe) {
  if (!length(sets)) return(sets)
  sets <- lapply(sets, function(x) unique(as.character(x)))
  members <- unlist(sets, use.names = FALSE)
  if (!length(members)) return(sets)
  group <- rep.int(seq_along(sets), lengths(sets))
  keep <- members %in% universe
  out <- split(members[keep], factor(group[keep], levels = seq_along(sets)))
  names(out) <- names(sets)
  out
}

.ps_gs_membership <- function(sets, universe) {
  index <- match(unlist(sets, use.names = FALSE), universe)
  if (anyNA(index)) {
    stop("Full comparison/output core must already lie on the discovery universe.")
  }
  Matrix::sparseMatrix(
    i = index, j = rep.int(seq_along(sets), lengths(sets)),
    x = rep(1, length(index)), dims = c(length(universe), length(sets))
  )
}

.ps_gs_overlap <- function(known, modules, universe) {
  modules <- lapply(modules, unique)
  known_matrix <- .ps_gs_membership(known, universe)
  module_matrix <- .ps_gs_membership(modules, universe)
  hits <- as.matrix(Matrix::crossprod(known_matrix, module_matrix))
  dimnames(hits) <- list(names(known), names(modules))
  hits
}

# A candidate matches Known only when the same set passes both pair criteria.
.ps_gs_match_unknown_modules <- function(nmf_gene_sets, known_gene_sets,
                                         overlap_threshold, stat_threshold, gene_universe) {
  total_genes <- length(gene_universe)
  if (!is.character(gene_universe) || !length(gene_universe) || anyNA(gene_universe) ||
      any(!nzchar(gene_universe)) || anyDuplicated(gene_universe)) {
    stop("gene_universe must be a unique complete discovery gene axis.")
  }
  for (sets in list(nmf_gene_sets, known_gene_sets)) {
    if (!is.list(sets) || (length(sets) && (is.null(names(sets)) || anyNA(names(sets)) ||
        any(!nzchar(names(sets))) || anyDuplicated(names(sets))))) {
      stop("Novelty sets require unique complete stable IDs.")
    }
    if (any(vapply(sets, function(g) !is.character(g) || anyNA(g) || any(!nzchar(g)), logical(1)))) {
      stop("Novelty gene IDs must be complete character vectors.")
    }
  }

  known <- .ps_gs_map(known_gene_sets, gene_universe)
  known <- known[lengths(known) > 0L]
  novel_gene_sets <- list()
  top_subsets <- list()
  hit_table <- .ps_gs_overlap(known, nmf_gene_sets, gene_universe)
  for (module in names(nmf_gene_sets)) {
    core <- unique(nmf_gene_sets[[module]])
    if (!length(core)) next
    top_subsets[[module]] <- core
    hits <- hit_table[, module]
    overlap <- hits / pmin(length(core), lengths(known))
    known_size <- lengths(known)
    p <- stats::phyper(hits - 1, known_size, total_genes - known_size,
                      length(core), lower.tail = FALSE)
    q <- stats::p.adjust(p, method = "BH")
    if (!any(overlap >= overlap_threshold & q < stat_threshold)) {
      novel_gene_sets[[module]] <- core
    }
  }
  message(sprintf("retained %d novel Unknown candidates", length(novel_gene_sets)))
  attr(novel_gene_sets, "top_subset") <- top_subsets[names(novel_gene_sets)]
  novel_gene_sets
}

#########################################################################
############## Gene set preparation and Reactome reduction ##############
#########################################################################

# Match gene IDs as written. A gene can belong to more than one set.
.ps_rgs_prepare_gene_sets <- function(value) {
  if (!is.list(value) || !length(value) || is.null(names(value))) {
    stop("Gene sets require a non-empty named list.", call. = FALSE)
  }
  original_id <- names(value)
  if (anyNA(original_id) || any(!nzchar(trimws(original_id)))) {
    stop("Gene-set IDs must be complete non-empty strings.", call. = FALSE)
  }
  if (any(vapply(value, function(g) {
    !is.character(g) || anyNA(g) || any(!nzchar(trimws(g)))
  }, logical(1)))) {
    stop("Gene IDs must be non-empty character strings with no missing values.",
         call. = FALSE)
  }
  raw_n <- lengths(value)
  out <- lapply(value, unique)
  n <- lengths(out)
  content <- vapply(out, function(g) digest::digest(sort(g), algo = "sha256"), character(1))
  duplicate_id <- duplicated(original_id) | duplicated(original_id, fromLast = TRUE)
  duplicate_content <- duplicated(content) | duplicated(content, fromLast = TRUE)
  status <- rep("RETAINED", length(out))
  status[n == 0L] <- "REJECTED_EMPTY"
  status[duplicate_id] <- "REJECTED_DUPLICATE_ID"
  qa <- data.frame(input_index = seq_along(value), original_id, stable_id = original_id,
    raw_gene_N = raw_n, unique_gene_N = n, within_set_duplicate_gene_N = raw_n - n,
    empty_set = n == 0L, duplicate_id, duplicate_content, status, stringsAsFactors = FALSE)
  fail <- function(message) .ps_u_stop_error(message, "ps_gene_set_input_error", input_qa = qa)
  if (any(duplicate_id)) fail("Gene-set names must be unique.")
  if (any(n == 0L)) fail("Each gene set must contain at least one gene.")
  attr(out, "input_qa") <- qa
  attr(out, "input_policy") <- list(
    min_size = 0L, max_size = Inf, empty_policy = "error", duplicate_name_policy = "error",
    trim_ids = FALSE, across_set_content_deduplication = FALSE, case_conversion = FALSE,
    alias_conversion = FALSE
  )
  out
}

.ps_rgs_read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(lines)) lines[1L] <- sub("^\ufeff", "", lines[1L])
  result <- vector("list", length(lines))
  id <- character(length(lines))
  for (i in seq_along(lines)) {
    fields <- strsplit(paste0(lines[i], "\t.__GMT_END__"), "\t", fixed = TRUE)[[1]]
    fields <- fields[-length(fields)]
    if (length(fields) < 2L) {
      stop("GMT row ", i, " must contain name and description columns.", call. = FALSE)
    }
    id[i] <- fields[1L]
    members <- fields[-c(1L, 2L)]
    # A trailing tab may occur when a GMT is exported as a delimited table.
    last <- utils::tail(which(nzchar(members)), 1L)
    members <- if (length(last)) members[seq_len(last)] else character()
    if (any(!nzchar(trimws(members)))) {
      stop("GMT gene-set '", id[i], "' on row ", i, " contains an empty gene ID.",
           call. = FALSE)
    }
    result[[i]] <- members
  }
  names(result) <- id
  result
}

.ps_rgs_hash_gene_sets <- function(value) {
  # The hash includes pathway names and the order of pathways and genes.
  digest::digest(lapply(value, unname), algo = "sha256")
}

.ps_r_reduce_reactome <- function(known) {
  keys <- vapply(known, function(genes) paste(sort(genes, method = "radix"), collapse = "\n"), "")
  groups <- split(seq_along(known), match(keys, unique(keys)))
  aliases <- lapply(groups, function(group) sort(names(known)[group], method = "radix"))
  names(aliases) <- vapply(aliases, paste, "", collapse = " + ")
  known <- known[vapply(groups, `[`, integer(1), 1L)]
  names(known) <- names(aliases)
  ordered <- order(lengths(known), names(known), method = "radix")
  members <- unlist(known[ordered], use.names = FALSE)
  genes <- unique(members)
  # Positive row weights preserve the column dependencies.
  binary <- matrix(0, nrow = length(genes), ncol = length(known))
  binary[cbind(match(members, genes), rep(seq_along(ordered), lengths(known[ordered])))] <- 1
  basis <- qr(binary, LAPACK = FALSE)
  kept <- ordered[basis$pivot[seq_len(basis$rank)]]
  list(known = known[sort(kept)], merged_groups = aliases[lengths(aliases) > 1L],
       removed = names(known)[setdiff(ordered, kept)])
}

##########################################################
############## Gene set sources for fitting ##############
##########################################################

.ps_fap_validate_species <- function(species) {
  match.arg(species, c("human", "mouse"))
}

.ps_fap_clean_gene_set_list <- function(x) {
  prior_qa <- attr(x, "input_qa", exact = TRUE)
  if (is.list(x) && !length(x) && !is.null(prior_qa))
    .ps_u_stop_error("All gene sets were excluded. The fit needs at least one gene set.",
      "ps_gene_set_input_error", input_qa = prior_qa)
  out <- .ps_rgs_prepare_gene_sets(x)
  if (!is.null(prior_qa)) attr(out, "upstream_input_qa") <- prior_qa
  out
}

.ps_fap_resolve_gene_sets <- function(gene_sets, species, gene_id_type = "symbol",
                                         gene_id_type_declared = !missing(gene_id_type),
                                         gsea = FALSE) {
  species <- .ps_fap_validate_species(species)
  gene_id_type_declared <- isTRUE(gene_id_type_declared)
  gene_id_type <- .ps_gs_match_gene_id_type(gene_id_type)
  requested_id <- if (gene_id_type_declared) gene_id_type else NA_character_
  local_id <- list(
    gene_id_type = requested_id,
    id_type_basis = if (gene_id_type_declared) "user_declared" else "default_unverified"
  )
  presets <- list(
    hallmark = "H",
    kegg = c("C2", "CP:KEGG_LEGACY", "CP:KEGG"),
    reactome = c("C2", "CP:REACTOME")
  )
  if (gsea) {
    presets <- c(presets, list(
      "go:bp" = c("C5", "GO:BP", "BP"),
      "go:mf" = c("C5", "GO:MF", "MF"),
      "go:cc" = c("C5", "GO:CC", "CC")
    ))
  }
  if (is.list(gene_sets)) {
    value <- .ps_fap_clean_gene_set_list(gene_sets)
    return(c(list(
      value = value, source_type = "list", source = "named_list",
      collection = NA_character_, subcollection = NA_character_, species = species,
      sha256 = .ps_rgs_hash_gene_sets(value)
    ), local_id))
  }
  if (!is.character(gene_sets) || length(gene_sets) != 1L ||
      is.na(gene_sets) || !nzchar(trimws(gene_sets))) {
    stop(
      "gene_sets must be one preset name, a local GMT path, or a named list.",
      call. = FALSE
    )
  }
  gene_sets <- trimws(gene_sets)
  key <- tolower(gene_sets)
  if (gsea) {
    key <- gsub("[[:space:]]*:[[:space:]]*", ":", key)
    key <- sub("^go_(bp|mf|cc)$", "go:\\1", key)
  }
  if (key %in% names(presets)) {
    info <- presets[[key]]
    collection <- info[[1L]]
    subcollection <- if (length(info) > 1L) {
      .ps_gs_find_msigdb_set(key, collection, info[-1L])
    } else NULL
    value <- .ps_gs_load_gene_sets(
      source = "msigdb", source_type = "msigdb", organism = species,
      collection = collection, subcollection = subcollection,
      gene_id_type = gene_id_type
    )
    provider <- attr(value, "msigdb_provenance", exact = TRUE)
    value <- .ps_fap_clean_gene_set_list(value)
    return(c(list(
      value = value, source_type = "msigdb", source = key,
      collection = collection, subcollection = subcollection %||% NA_character_,
      species = species, sha256 = .ps_rgs_hash_gene_sets(value),
      gene_id_type = gene_id_type,
      id_type_basis = "msigdbr_column"
    ), provider))
  }
  path <- normalizePath(gene_sets, winslash = "/", mustWork = FALSE)
  if (!file.exists(path)) {
    stop(
      "Unknown gene_sets preset or missing GMT file: ", gene_sets,
      ". Presets: ", paste(names(presets), collapse = ", "), ".",
      call. = FALSE
    )
  }
  if (!grepl("\\.gmt$", path, ignore.case = TRUE)) {
    stop("A local gene_sets file must use the .gmt extension.", call. = FALSE)
  }
  value <- .ps_gs_load_gene_sets(path, source_type = "file")
  # Record GMT member counts before and after removing within-set duplicates.
  raw_qa <- attr(value, "input_qa", exact = TRUE)
  prepared_qa <- raw_qa
  prepared_qa$raw_gene_N <- prepared_qa$unique_gene_N
  prepared_qa$within_set_duplicate_gene_N <- integer(nrow(prepared_qa))
  attr(value, "input_qa") <- prepared_qa
  attr(value, "input_source_type") <- NULL
  attr(value, "upstream_input_qa") <- raw_qa
  c(list(
    value = value, source_type = "file", source = path,
    collection = NA_character_, subcollection = NA_character_, species = species,
    sha256 = .ps_rgs_hash_gene_sets(value)
  ), local_id)
}

.ps_fap_gene_set_source <- function(gene_sets_info) {
  list(gene_sets = gene_sets_info[setdiff(names(gene_sets_info), "value")])
}

.ps_fap_note_gene_id_filter <- function(gene_sets_info, exclude_nmf_regex) {
  if (identical(gene_sets_info$gene_id_type, "ensembl") &&
      identical(exclude_nmf_regex, .ps_core_defaults$exclude_nmf_regex)) {
    text <- paste(
      "Ensembl IDs are matched verbatim.",
      "The default symbol-prefix filter does not exclude mitochondrial or ribosomal genes",
      "from Unknown module discovery when the gene IDs are Ensembl IDs."
    )
    message(text)
    gene_sets_info$nmf_exclusion_note <- text
  }
  gene_sets_info
}
