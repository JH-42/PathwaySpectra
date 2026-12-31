quick_bulk_test_inputs <- function(exposure = "counts", independent_per_group = 3L,
                                   missing_sample = FALSE, discordant_metadata = FALSE,
                                   fractional = exposure == "cpm_tpm") {
  fixture <- small_bulk_input()
  columns <- c(seq_len(independent_per_group), 3L + seq_len(independent_per_group))
  x <- fixture$expression[, columns, drop = FALSE]
  if (fractional) x[1L, 1L] <- x[1L, 1L] + 0.5
  if (exposure == "log2") x <- log2(x + 1)
  ids <- colnames(x)
  meta <- data.frame("Study ID" = ids, Group = rep(c("Pre", "Post"), each = independent_per_group),
                     Subject = rep(seq_len(independent_per_group), 2L), check.names = FALSE)
  if (missing_sample) meta[[1L]][1L] <- "sample-without-expression"
  if (discordant_metadata) meta$Group[-1L] <- "Post"
  directory <- tempfile("quick-bulk-")
  dir.create(directory)
  expression <- file.path(directory, "expression.csv")
  metadata <- file.path(directory, "metadata.tsv")
  utils::write.csv(data.frame(gene = rownames(x), x), expression, row.names = FALSE)
  utils::write.table(meta[rev(seq_len(nrow(meta))), ], metadata, sep = "\t", row.names = FALSE)
  list(input = x, args = list(expression = expression, metadata = metadata,
       sample_column = "Study ID", group.by = "Group", group.2 = "Pre", group.1 = "Post",
       paired_by = NULL, input_type = exposure, species = "human", gene_id_type = "symbol",
       gene_sets = fixture$gene_sets, output_dir = file.path(directory, "results"), language = "en"))
}

