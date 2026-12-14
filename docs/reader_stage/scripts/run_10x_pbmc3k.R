# PathwaySpectra tutorial
# Run from your learning folder.

##### 1. load packages
library(PathwaySpectra)
library(Seurat)

##### 2. read exp
data_dir <- "data/pbmc3k"
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
archive <- file.path(data_dir, "pbmc3k_filtered_gene_bc_matrices.tar.gz")
url <- "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"
options(timeout = 900)
if (!file.exists(archive)) download.file(url, archive, mode = "wb")
tools::md5sum(archive) # f76d73bf7a582aaf32b798bcae9574d3
untar(archive, exdir = data_dir)
matrix_dir <- file.path(data_dir, "filtered_gene_bc_matrices/hg19")
counts <- Read10X(matrix_dir)
dim(counts)

##### 3. read meta
meta <- read.csv("pbmc3k_metadata.csv", row.names = "cell_id", check.names = FALSE)
meta <- meta[colnames(counts), , drop = FALSE]
table(meta$sample_id, meta$donor_id)

##### 4. prepare and filter cells
seu <- CreateSeuratObject(counts = counts, project = "PBMC3k", meta.data = meta)
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
qc_columns <- c("orig.ident", "nCount_RNA", "nFeature_RNA", "sample_id", "percent.mt")
qc_before <- seu[[]][, qc_columns]
seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
qc_after <- seu[[]][, qc_columns]
dim(seu)

##### 5. PathwaySpectra fit
set.seed(42)
psobj <- ps_fit_sc(seu, gene_sets = "hallmark", species = "human", supercell = FALSE,
                   sample_column = "sample_id", seed = 42, num_cores = 2)

##### 6. save rds
out <- "output/pbmc3k"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
saveRDS(seu, file.path(out, "seurat_input.rds"))
saveRDS(psobj, file.path(out, "ps_result.rds"))
saveRDS(psobj$gene_sets_source$value, file.path(out, "gene_sets_used.rds"))
gene_set_fields <- c("source", "provider", "provider_version", "db_version", "sha256")
write.csv(as.data.frame(psobj$provenance$gene_sets[gene_set_fields]),
          file.path(out, "GENE_SETS_PROVENANCE.csv"), row.names = FALSE)
write.csv(data.frame(barcode = rownames(psobj$activity), psobj$activity, check.names = FALSE),
          file.path(out, "activity.csv"), row.names = FALSE)
known_share <- ps_known_coefficient_share(psobj, unit = "display")
write.csv(data.frame(barcode = rownames(known_share), known_share, check.names = FALSE),
          file.path(out, "known_share_percent.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
genes <- read.delim(file.path(matrix_dir, "genes.tsv"), header = FALSE, check.names = FALSE)
features <- data.frame(original_id = genes[[1]], original_symbol = genes[[2]],
                       reader_symbol = rownames(counts), seurat_feature = rownames(seu))
write.csv(features, file.path(out, "feature_map.csv"), row.names = FALSE)
files <- c("matrix.mtx", "genes.tsv", "barcodes.tsv")
hashes <- data.frame(file = files, md5 = unname(tools::md5sum(file.path(matrix_dir, files))))
write.csv(hashes, file.path(out, "import_file_md5.csv"), row.names = FALSE)
write.csv(data.frame(barcode = rownames(qc_before), qc_before, check.names = FALSE),
          file.path(out, "qc_before.csv"), row.names = FALSE)
write.csv(data.frame(barcode = rownames(qc_after), qc_after, check.names = FALSE),
          file.path(out, "qc_after.csv"), row.names = FALSE)
