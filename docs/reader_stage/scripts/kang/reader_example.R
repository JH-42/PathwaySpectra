# 1. Load the packages.
library(PathwaySpectra)
library(Seurat)

# 2. Read raw UMI counts. Genes are rows and cells are columns.
counts <- readRDS("input/kang_counts.rds")

# 3. Read the cell metadata in the same order as the count matrix columns.
cells <- read.csv("input/kang_cell_metadata.csv", row.names = "cell_id",
                  colClasses = "character", check.names = FALSE)
print(identical(colnames(counts), rownames(cells)))
samples <- unique(cells[c("sample_id", "donor_id", "condition")])
print(table(samples$donor_id, samples$condition))

# 4. Put the raw counts and their cell metadata in one Seurat object.
seu <- CreateSeuratObject(counts = counts, meta.data = cells, project = "KangPBMC")

# 5. Fit one expression profile per donor and condition with the saved dictionary.
hallmark_path <- "pinned_hallmark_symbol.rds"
if (!file.exists(hallmark_path)) hallmark_path <- file.path("..", hallmark_path)
hallmark <- readRDS(hallmark_path)
fit <- ps_fit_pseudobulk(seu, sample_column = "sample_id",
                         gene_sets = hallmark, species = "human")

# 6. Save the fit and its 16-row sample table for plotting.
units <- fit$analysis_metadata
index <- match(units$sample_id, samples$sample_id)
units$donor_id <- samples$donor_id[index]
units$condition <- samples$condition[index]
print(table(units$donor_id, units$condition))
dir.create("kang_results", showWarnings = FALSE)
saveRDS(fit, "kang_results/kang_pseudobulk_fit.rds")
write.csv(units, "kang_results/donor_condition_units.csv")
