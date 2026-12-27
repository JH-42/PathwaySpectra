#########################################################
############## Dictionary preflight checks ##############
#########################################################

# Keep at most one Reactome reduction and one checked dictionary per process.
.ps_fd_cache <- new.env(parent = emptyenv())

.ps_fd_cached <- function(slot, key, compute) {
  cache <- .ps_fd_cache
  entry <- cache[[slot]]
  if (!is.null(entry) && identical(entry$key, key)) return(entry$value)
  value <- compute()
  cache[[slot]] <- list(key = key, value = value)
  value
}

.ps_fd_checked_dictionary <- function(sets, genes, alpha) {
  .ps_fd_cached("dictionary", list(sets, genes, alpha), function() {
    dictionary <- .ps_da_build_dictionary(sets, genes, overlap_alpha = alpha)
    .ps_fd_check_dictionary_rank(dictionary)
    dictionary
  })
}

# The margin applies to the rank test only. The fitted matrix is unchanged.
.ps_fd_full_rank <- function(dictionary) {
  if (nrow(dictionary) < ncol(dictionary)) return(FALSE)
  gram <- Matrix::crossprod(dictionary)
  diagonal <- Matrix::diag(gram)
  if (any(!is.finite(diagonal)) || min(diagonal) <= 0) return(FALSE)
  scaling <- Matrix::Diagonal(x = 1 / sqrt(diagonal))
  normalized <- Matrix::forceSymmetric(scaling %*% gram %*% scaling)
  tolerance <- max(dim(dictionary)) * .Machine$double.eps
  margin <- max(Matrix::rowSums(abs(normalized))) *
    (64 * tolerance + 4 * tolerance^2 * max(diagonal) / min(diagonal))
  if (!is.finite(margin) || margin >= 1) return(FALSE)
  Matrix::Cholesky(normalized, LDL = FALSE, super = FALSE, Imult = -margin)
  TRUE
}

.ps_fd_check_dictionary_rank <- function(dictionary) {
  passed <- tryCatch(
    .ps_fd_full_rank(dictionary),
    warning = function(w) FALSE,
    error = function(e) FALSE
  )
  if (passed) return("normalized_cholesky")
  preflight_singular <- svd(as.matrix(dictionary), nu = 0, nv = 0)$d
  preflight_tolerance <- max(dim(dictionary)) * max(preflight_singular) *
    .Machine$double.eps
  if (sum(preflight_singular > preflight_tolerance) != ncol(dictionary)) {
    # Equal membership after filtering can make two named pathways identical.
    members <- lapply(seq_len(ncol(dictionary)), \(i) which(dictionary[, i] != 0))
    duplicate <- duplicated(members) | duplicated(members, fromLast = TRUE)
    if (any(duplicate) && !is.null(colnames(dictionary))) {
      stop("The dictionary is rank deficient. Identical detected gene sets: ",
           paste(colnames(dictionary)[duplicate], collapse = ", "), ".", call. = FALSE)
    }
    stop("The dictionary is rank deficient. ",
         sum(preflight_singular > preflight_tolerance), " of ", ncol(dictionary), " columns are independent. ",
         "See the Reactome details in ?ps_fit_bulk. ",
         "Nested collections such as GO cannot be fit directly when their columns are linearly dependent.", call. = FALSE)
  }
  "svd"
}
