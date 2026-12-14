# Recreate the paired PBMC count matrix from public GEO files and a fixed symbol map.
# Rscript prepare_gse196793_paired.R OUTPUT_DIR MAP_CSV [DOWNLOAD_CACHE]
prepare_gse196793_paired <- function(output_dir, map_file, cache = file.path(output_dir, "download")) {
  if (file.exists(output_dir)) stop("Choose a new output directory.")
  dir.create(output_dir, recursive = TRUE)
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  base <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196793/"
  files <- c("suppl/GSE196793_htseq_counts.txt.gz", "matrix/GSE196793_series_matrix.txt.gz")
  paths <- file.path(cache, basename(files))
  for (i in seq_along(files)) {
    if (!file.exists(paths[i])) download.file(paste0(base, files[i]), paths[i], mode = "wb")
  }
  raw <- read.delim(paths[1], check.names = FALSE)
  con <- gzfile(paths[2], "rt")
  on.exit(close(con))
  series <- readLines(con)
  field <- function(key) {
    x <- grep(paste0("^!Sample_", key, "\t"), series, value = TRUE)[1L]
    strsplit(gsub('"', "", x), "\t")[[1]][-1L]
  }
  ids <- field("title")
  samples <- data.frame(sample_id = ids, participant_id = paste0("P", sub("-.*", "", ids)),
    visit = ifelse(grepl("-0$", ids), "Pre", paste0("Day", sub(".*-", "", ids))),
    gsm = field("geo_accession"))
  stopifnot(!anyDuplicated(ids), !anyDuplicated(names(raw)[-1L]),
    setequal(ids, names(raw)[-1L]), !anyDuplicated(raw[[1L]]))
  samples <- samples[match(names(raw)[-1L], ids), , drop = FALSE]
  samples <- samples[samples$visit %in% c("Pre", "Day3"), , drop = FALSE]
  stopifnot(nrow(samples) == 56L, all(table(samples$participant_id, samples$visit) == 1L))
  # The map uses org.Hs.eg.db 3.17.0, ENSEMBL to SYMBOL, multiVals = "asNA".
  # Retain unambiguous mappings and sum counts for repeated gene symbols.
  map <- read.csv(map_file, colClasses = "character", check.names = FALSE)
  index <- match(map$ensembl_gene_id, raw[[1L]])
  stopifnot(!anyNA(index), !anyDuplicated(index), !anyNA(map$symbol))
  counts <- rowsum(as.matrix(raw[index, samples$sample_id]), map$symbol, reorder = FALSE)
  write.csv(data.frame(symbol = rownames(counts), counts, check.names = FALSE),
    file.path(output_dir, "expression.csv"), row.names = FALSE)
  write.csv(samples, file.path(output_dir, "metadata.csv"), row.names = FALSE)
  invisible(output_dir)
}
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% c(2L, 3L)) stop("Supply OUTPUT_DIR MAP_CSV [DOWNLOAD_CACHE].")
  options(timeout = 600)
  do.call(prepare_gse196793_paired, as.list(args))
}
