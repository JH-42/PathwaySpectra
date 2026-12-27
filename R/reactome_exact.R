######################################################
############## Exact Reactome reduction ##############
######################################################

# Break pivot frequency ties by lexical order of the gene index.
.ps_r_layout <- function(known) {
  if (!is.list(known) || !length(known) || is.null(names(known)) ||
      anyNA(names(known)) || any(!nzchar(names(known))) || anyDuplicated(names(known)) ||
      any(!lengths(known)) || !all(vapply(known, is.character, logical(1))) ||
      anyNA(unlist(known, use.names = FALSE))) {
    stop("Reactome elimination requires a nonempty named list of nonempty gene sets.", call. = FALSE)
  }
  genes <- unlist(known, use.names = FALSE)
  gene_ids <- unique(genes)
  coded <- unname(split(match(genes, gene_ids), rep.int(seq_along(known), lengths(known))))
  coded <- lapply(coded, function(x) sort.int(unique(x)))
  keys <- vapply(coded, paste, "", collapse = " ")
  groups <- split(seq_along(known), match(keys, unique(keys)))
  aliases <- lapply(groups, function(group) sort(names(known)[group], method = "radix"))
  names(aliases) <- vapply(aliases, paste, "", collapse = " + ")
  first <- vapply(groups, `[`, 1L, 1L)
  merged <- stats::setNames(known[first], names(aliases))
  membership <- coded[first]
  ordered <- order(lengths(merged), names(merged), method = "radix")
  frequency <- tabulate(unlist(membership, use.names = FALSE), nbins = length(gene_ids))
  row_order <- order(frequency, as.character(seq_along(gene_ids)), method = "radix")
  priority <- integer(length(row_order))
  priority[row_order] <- seq_along(row_order)
  list(merged = merged, aliases = aliases, membership = membership, ordered = ordered,
       gene_ids = gene_ids, frequency = frequency, priority = priority)
}

.ps_r_gcd <- function(a, b) {
  while (b != 0) {
    # A rounded quotient can overshoot by one. Both products and corrections are exact here.
    r <- a - floor(a / b) * b
    if (r < 0) r <- r + b
    if (r >= b) r <- r - b
    a <- b
    b <- r
  }
  a
}

.ps_r_content <- function(a, b) {
  numbers <- abs(c(a, b))
  if (any(numbers == 1)) return(1)
  common <- numbers[[1L]]
  for (x in numbers[-1L]) {
    common <- .ps_r_gcd(common, x)
    if (common == 1) break
  }
  common
}

.ps_r_axpy <- function(a, b, am, bm) {
  # Products <= 2^51 and their sums <= 2^52 remain exact integer doubles.
  if (max(0, abs(a$value)) * abs(am) > 2^51 ||
      max(0, abs(b$value)) * abs(bm) > 2^51) {
    stop(errorCondition("The exact base-R integer bound was exceeded.",
                        class = "ps_reactome_exact_range"))
  }
  apos <- match(b$index, a$index)
  unmatched <- is.na(apos)
  x <- a$value * am
  y <- b$value * bm
  x[apos[!unmatched]] <- x[apos[!unmatched]] + y[!unmatched]
  index <- c(a$index, b$index[unmatched])
  value <- c(x, y[unmatched])
  nz <- value != 0
  list(index = index[nz], value = value[nz])
}

.ps_r_eliminate <- function(layout, audit) {
  basis <- vector("list", length(layout$gene_ids))
  keep <- rep(FALSE, length(layout$merged))
  updates <- 0L
  selected_pivot <- integer(length(layout$merged))
  relations <- if (audit) vector("list", length(layout$merged)) else NULL
  for (j in layout$ordered) {
    members <- layout$membership[[j]]
    column <- list(index = members, value = rep(1, length(members)))
    relation <- list(index = j, value = 1)
    while (length(column$index)) {
      pos <- which.min(layout$priority[column$index])
      row <- column$index[[pos]]
      stored <- basis[[row]]
      if (is.null(stored)) {
        if (column$value[[pos]] < 0) {
          column$value <- -column$value
          relation$value <- -relation$value
        }
        basis[[row]] <- list(column = column, relation = relation, pivot = column$value[[pos]])
        selected_pivot[[j]] <- row
        keep[[j]] <- TRUE
        break
      }
      v <- column$value[[pos]]
      p <- stored$pivot
      common <- .ps_r_gcd(p, abs(v))
      column <- .ps_r_axpy(column, stored$column, p / common, -v / common)
      relation <- .ps_r_axpy(relation, stored$relation, p / common, -v / common)
      common <- .ps_r_content(column$value, relation$value)
      if (common > 1) {
        column$value <- column$value / common
        relation$value <- relation$value / common
      }
      updates <- updates + 1L
    }
    if (!keep[[j]]) {
      own <- match(j, relation$index)
      stopifnot(!is.na(own), relation$value[[own]] > 0,
                all(keep[relation$index[-own]]))
      if (audit) relations[[j]] <- data.frame(
        set = names(layout$merged)[relation$index[-own]],
        numerator = -relation$value[-own],
        denominator = rep(relation$value[[own]], length(relation$index) - 1L),
        stringsAsFactors = FALSE
      )
    }
  }
  answer <- list(known = layout$merged[keep],
                 merged_groups = layout$aliases[lengths(layout$aliases) > 1L],
                 removed = names(layout$merged)[layout$ordered[!keep[layout$ordered]]])
  if (!audit) return(answer)
  selected <- layout$ordered[keep[layout$ordered]]
  list(result = answer, method = "r_exact_fraction_free", fallback = FALSE,
       selected_positions = which(keep[layout$ordered]), selected = names(layout$merged)[selected],
       pivot = data.frame(
         set = names(layout$merged)[selected],
         member = layout$gene_ids[selected_pivot[selected]],
         token = selected_pivot[selected],
         frequency = layout$frequency[selected_pivot[selected]]),
       removed_relations = stats::setNames(relations[!keep], names(layout$merged)[!keep]),
       updates = updates)
}

# Use the existing package reducer as a fallback only for an explicit integer-range guard.
.ps_r_reduce_exact <- function(known, fallback = NULL, audit = FALSE) {
  layout <- .ps_r_layout(known)
  evaluated <- tryCatch(.ps_r_eliminate(layout, audit), ps_reactome_exact_range = identity)
  if (!inherits(evaluated, "ps_reactome_exact_range")) return(evaluated)
  if (!is.function(fallback)) stop(evaluated)
  warning("Exact Reactome reduction exceeded the base-R integer bound. Using QR.", call. = FALSE)
  ans <- fallback(known)
  if (!audit) return(ans)
  list(result = ans, method = "r_qr", fallback = TRUE, reason = conditionMessage(evaluated))
}
