args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L || !args[1L] %in% c("--local", "--download")) {
  stop("Usage: Rscript prepare_kang_input.R --local|--download GEO_DIRECTORY OUTPUT_DIRECTORY")
}
if (!requireNamespace("Matrix", quietly = TRUE)) stop("Matrix is required", call. = FALSE)
if (!requireNamespace("openssl", quietly = TRUE)) stop("openssl is required", call. = FALSE)
mode <- args[1L]
geo_dir <- args[2L]
out <- args[3L]
options(timeout = max(600L, getOption("timeout")))
cli <- commandArgs(FALSE)
script <- sub("^--file=", "", grep("^--file=", cli, value = TRUE))
manifest <- read.csv(file.path(dirname(script), "geo_batch2_files.csv"),
                     stringsAsFactors = FALSE, check.names = FALSE)
sha <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  as.character(openssl::sha256(con))
}
if (mode == "--download") dir.create(geo_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (j in seq_len(nrow(manifest))) {
  row <- manifest[j, ]
  dest <- file.path(geo_dir, row$filename)
  if (!file.exists(dest)) {
    if (mode != "--download") stop("Missing local input: ", dest)
    temp <- tempfile(tmpdir = geo_dir)
    status <- download.file(row$url, temp, mode = "wb", method = "libcurl")
    if (status != 0L || file.size(temp) != row$bytes || sha(temp) != row$sha256) {
      stop("Downloaded bytes do not match the recorded research input: ", row$filename)
    }
    if (!file.rename(temp, dest)) stop("Cannot finalize download: ", dest)
  }
  if (file.size(dest) != row$bytes || sha(dest) != row$sha256) stop("Input mismatch: ", dest)
}
read_tsv <- function(name, ...) {
  con <- gzfile(file.path(geo_dir, name), "rt")
  on.exit(close(con))
  read.delim(con, ..., stringsAsFactors = FALSE, check.names = FALSE, quote = "", comment.char = "")
}
read_mtx <- function(name) {
  con <- gzfile(file.path(geo_dir, name), "rt")
  on.exit(close(con))
  methods::as(Matrix::readMM(con), "CsparseMatrix")
}
genes <- read_tsv("GSE96583_batch2.genes.tsv.gz", header = FALSE, col.names = c("ensembl", "symbol"))
md <- read_tsv("GSE96583_batch2.total.tsne.df.tsv.gz", row.names = 1)
conditions <- c("ctrl", "stim")
libraries <- c("GSM2560248", "GSM2560249")
matrix_files <- c("GSM2560248_2.1.mtx.gz", "GSM2560249_2.2.mtx.gz")
bars <- lapply(libraries, function(lib) read_tsv(paste0(lib, "_barcodes.tsv.gz"), header = FALSE)[[1L]])
merged_barcodes <- unlist(bars, use.names = FALSE)
aliases <- make.unique(merged_barcodes, sep = "")
lib_per_cell <- rep(libraries, lengths(bars))
condition_per_cell <- rep(conditions, lengths(bars))
raw_ids <- paste(lib_per_cell, merged_barcodes, sep = "|")
keep <- which(md$multiplets == "singlet")
meta <- data.frame(cell_id = raw_ids[keep], donor_id = as.character(md$ind[keep]),
                   condition = condition_per_cell[keep],
                   sample_id = paste(md$ind[keep], condition_per_cell[keep], sep = "_"),
                   cell_type = md$cell[keep], geo_library = lib_per_cell[keep],
                   barcode = merged_barcodes[keep], metadata_alias = aliases[keep],
                   stringsAsFactors = FALSE)
counts_by_library <- vector("list", length(libraries))
symbols <- unique(genes$symbol)
sum_by_symbol <- Matrix::sparseMatrix(i = match(genes$symbol, symbols), j = seq_along(genes$symbol),
                                      x = 1, dims = c(length(symbols), nrow(genes)))
for (j in seq_along(libraries)) {
  raw <- read_mtx(matrix_files[j])
  sel <- which(md$multiplets[lib_per_cell == libraries[j]] == "singlet")
  raw <- raw[, sel, drop = FALSE]
  x <- sum_by_symbol %*% raw
  rownames(x) <- symbols
  colnames(x) <- paste(libraries[j], bars[[j]][sel], sep = "|")
  counts_by_library[[j]] <- x
}
counts <- do.call(cbind, counts_by_library)
pairs <- with(meta, table(donor_id, factor(condition, levels = conditions)))
out_files <- file.path(out, c("kang_counts.rds", "kang_cell_metadata.csv", "donor_condition_counts.csv"))
if (any(file.exists(out_files))) stop("Choose a fresh output directory. Existing prepared files are preserved.")
saveRDS(counts, out_files[1L], compress = "gzip", version = 3L)
write.csv(meta, out_files[2L], row.names = FALSE, na = "")
write.csv(as.data.frame.matrix(pairs), out_files[3L], row.names = TRUE)
cat("GEO bytes:", sum(manifest$bytes), "\nGene rows:", nrow(genes), "to", nrow(counts),
    "\nCells:", nrow(md), "to", ncol(counts), "\nConditions and cell counts:\n")
print(pairs)
cat("Missing cell_type among singlets:", sum(is.na(meta$cell_type)),
    "\nEach cell preserved its total UMI count after summing rows with identical symbols.\n")
for (name in out_files) cat(basename(name), file.size(name), sha(name), "\n")
print(sessionInfo())
