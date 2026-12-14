# Run this file with expression.csv and metadata.csv together in the same folder.
# In RStudio, choose expression.csv when prompted.
# In a terminal: Rscript lps_quick_start.R "path/to/expression.csv".
library(PathwaySpectra)
library(edgeR)

png_device <- if (requireNamespace('ragg', quietly = TRUE)) ragg::agg_png else 'png'

# Read the raw counts and sample information.
if (interactive()) {
  input_file <- file.choose()
} else {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L)
    stop('Usage: Rscript lps_quick_start.R "path/to/expression.csv"', call. = FALSE)
  input_file <- args[[1L]]
}
work_dir <- dirname(input_file)
counts <- as.matrix(read.csv(input_file,row.names=1,check.names=FALSE,colClasses='character'))
storage.mode(counts) <- 'double'
metadata <- read.csv(file.path(work_dir,'metadata.csv'),colClasses='character',check.names=FALSE)

# Put the sample information in the same order as the expression matrix columns.
metadata <- metadata[match(colnames(counts), metadata$sample_id), , drop = FALSE]
rownames(metadata) <- metadata$sample_id

group <- factor(metadata$group, levels = c('d0', 'd0.5'))
print(table(group))

# Filter genes within the design and normalize the retained counts to linear CPM.
dge <- DGEList(counts)
keep <- filterByExpr(dge, group = group)
cat('Input genes:',nrow(counts),'; retained:',sum(keep),'\n')
dge <- dge[keep,,keep.lib.sizes=FALSE]
dge <- calcNormFactors(dge,method='TMM')
exp <- cpm(dge,log=FALSE)

# Fit the mouse Hallmark pathways.
cat('msigdbr version:',as.character(packageVersion('msigdbr')),'\n')
mh <- if ('collection' %in% names(formals(msigdbr::msigdbr))) {
  msigdbr::msigdbr(species='Mus musculus',collection='H')
} else {
  msigdbr::msigdbr(species='Mus musculus',category='H')
}
gene_sets <- split(mh$gene_symbol,mh$gs_name)
psobj <- ps_fit_bulk(exp,gene_sets=gene_sets,species='mouse',log=TRUE,seed=1,num_cores=1)
print(length(ps_pathways(psobj,'known')))
print(setdiff(names(gene_sets),ps_pathways(psobj,'known')))

# Save the fit and the sample table.
work_dir <- file.path(work_dir,paste0('PS_results_',format(Sys.time(),'%Y%m%d_%H%M%S')))
if (!dir.create(work_dir, showWarnings = FALSE)) {
  stop("Choose a new output directory: ", work_dir)
}
saveRDS(psobj,file.path(work_dir,'ps_result.rds'))
saveRDS(gene_sets,file.path(work_dir,'gene_sets_used.rds'))
saveRDS(mh,file.path(work_dir,'msigdbr_source.rds'))
writeLines(capture.output(sessionInfo()),file.path(work_dir,'sessionInfo.txt'))
write.csv(metadata,file.path(work_dir,'aligned_metadata.csv'),row.names=FALSE)
write.csv(data.frame(gene_id = rownames(counts), retained = keep),
          file.path(work_dir, 'gene_filter.csv'), row.names = FALSE)
write.csv(dge$samples, file.path(work_dir, 'TMM_factors.csv'))

# First look: effect sizes only; fitted Activity coefficients; explicit mean difference.
p_effect <- ps_pathway_plot(psobj,metadata,group.by = 'group', group.2 = 'd0', group.1 = 'd0.5',test='none',diff_stat='mean',top_n=8)
p_effect <- p_effect + ggplot2::theme(
  axis.text = ggplot2::element_text(size = 8), axis.title = ggplot2::element_text(size = 9),
  plot.title = ggplot2::element_text(size = 11), plot.subtitle = ggplot2::element_text(size = 9),
  legend.text = ggplot2::element_text(size = 8), legend.title = ggplot2::element_text(size = 8))
print(p_effect)
ggplot2::ggsave(file.path(work_dir,'pathway_effects.png'),p_effect, width=5.5, height=4,dpi=600,
  device=png_device,bg='white')
write.csv(attr(p_effect,'ps_data'),file.path(work_dir,'pathway_effects.csv'),row.names=FALSE)
# Optional exploratory p-values. Set use_fdr=TRUE for the BH-corrected view.
p_limma <- ps_pathway_plot(psobj,metadata,group.by = 'group', group.2 = 'd0', group.1 = 'd0.5',test='limma',use_fdr=TRUE,diff_stat='mean')
ggplot2::ggsave(file.path(work_dir,'lps_limma_BH.png'),p_limma,width=5.4,height=3.9,dpi=600,
  device=png_device,bg='white')
write.csv(attr(p_limma,'ps_data'),file.path(work_dir,'lps_limma_table.csv'),row.names=FALSE)
# See all eight mice for two predetermined inflammation-related programs.
p_individual <- ps_pathway_plot(psobj,metadata,group.by='group',group.2='d0',group.1='all_others',type='delta',
 pathways=c('HALLMARK_TNFA_SIGNALING_VIA_NFKB','HALLMARK_INTERFERON_GAMMA_RESPONSE'),plot_type='boxplot')
ggplot2::ggsave(file.path(work_dir,'lps_individual_mice.png'),p_individual,width=6.6,height=3.9,dpi=600,
  device=png_device,bg='white')
cat('Saved PS result, metadata, effect-size and optional BH outputs in:',work_dir,'\n')
print(psobj)
