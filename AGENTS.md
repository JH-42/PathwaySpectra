# PathwaySpectra 1.1.2: guide for AI agents

Read this file before helping a user analyze data with PathwaySpectra (PS). Full details are in `docs/AI-context.html` (Chinese: `docs/AI-context_CN.html`) and the tutorial in `docs/docs/en/`.

PS fits Known pathways from a gene-set dictionary, Unknown modules learned from the data by NMF and a Background component jointly to an expression matrix with non-negative least squares. Pathways compete for the same expression signal in this joint fit.

## 1. What to get from the user

Ask only for what is missing. Do not infer these from the numbers or the file headers.

1. Expression unit and its processing history: raw counts, linear CPM/TPM, FPKM, or log2(CPM/TPM + 1).
2. Species (`human` or `mouse`) and gene ID type. Built-in dictionaries take `gene_id_type = "symbol"` or `"ensembl"`. A custom GMT must use the same IDs as the matrix row names, so check the actual overlap. Matching is exact. Keep Ensembl version suffixes (ENSG00000141510.17) and letter case as they are. Check the exact overlap with the dictionary IDs and report it to the user. Do not strip or rename IDs yourself. Use a dictionary with the same IDs as the matrix, or ask the user to confirm an explicit mapping before any ID is changed.
3. What each column represents, pairing and batches. For existing groups, confirm the group column, reference and comparison. For a high versus low comparison, confirm the gene IDs or numeric trait and the cutoff rule.
4. Which gene sets to use. The `ps_quick_bulk()` dialog offers `"hallmark"` and `"kegg"` (KEGG Legacy). In R, it also accepts a named list. For `"reactome"` or a GMT file path, prepare the matrix as described below and use `ps_fit_bulk()`.

If the sample IDs in the metadata and the expression columns do not match one to one, report the metadata-only and the expression-only sample IDs, stop, and ask the user how to resolve them. Do not intersect, rename or drop samples silently.

Duplicated gene IDs stop the fit by default (`duplicate_genes = "error"`). First confirm with the user that the duplicates are the same gene. The options are `"sum"` (linear input with `log = TRUE` only, and for raw counts sum before filtering and TMM) and `"max_mean"` (keeps the row with the highest mean). Record which option you used.

## 2. Choose the entry point by data type

| Data | Call |
|---|---|
| Bulk samples from CSV files, including two-group comparisons | `ps_quick_bulk()` |
| Group a fitted bulk cohort by gene expression or a numeric trait | `ps_group_bulk()` |
| Bulk matrix in R, results per sample, no groups | `ps_fit_bulk()` (takes no metadata) |
| Single cell, Seurat object, group comparison across donors | `ps_fit_pseudobulk(seuobj, sample_column = ...)` |
| Single cell, Seurat object, description | `ps_fit_sc()` (fits SuperCells by default and can display results on cells) |
| Spatial, Seurat object with counts and spatial coordinates | `ps_fit_spatial()` |

Input scale:

| User's data | Before fitting | `ps_fit_bulk(log =)` | `ps_quick_bulk(input_type =)` |
|---|---|---|---|
| Raw integer counts | edgeR filtering, `calcNormFactors(method = "TMM")`, `cpm(log = FALSE)`. `ps_fit_bulk()` does not convert counts. | `TRUE` | `"counts"` (runs these steps automatically) |
| Linear CPM or TPM | nothing | `TRUE` | `"cpm_tpm"` |
| FPKM | convert to TPM per sample over the complete quantified gene set, before any filtering | `TRUE` | `"cpm_tpm"` after conversion |
| log2(CPM + 1) or log2(TPM + 1) | nothing | `FALSE` | `"log2"` |

Log-transform expression once. Do not supply Z-scores or negative values as expression input. Do not TMM-normalize TPM or FPKM.

Raw counts with `ps_fit_bulk()`

Use all samples selected for fitting. Set `grp` to the observed group labels in column order. For automatic grouping from a gene or phenotype, set `grp <- rep("all", ncol(counts))`. This matches `ps_quick_bulk()`, which filters counts before calculating the high and low groups.

```r
y <- edgeR::DGEList(counts, group = grp)
y <- y[edgeR::filterByExpr(y, group = grp), , keep.lib.sizes = FALSE]
y <- edgeR::calcNormFactors(y, method = "TMM")
cpm <- edgeR::cpm(y, log = FALSE)
psobj <- ps_fit_bulk(cpm, gene_sets = "hallmark", species = "human",
                     gene_id_type = "symbol", log = TRUE, seed = 1, num_cores = 1)
```

For FPKM, first ask whether the table covers the complete quantified gene set. If it was filtered, ask for the full table. Then convert per sample with `tpm <- sweep(fpkm, 2, colSums(fpkm), "/") * 1e6` and fit with `log = TRUE`.

## 3. A two-group example that runs end to end

File paths, column names and group labels below are placeholders. Take them from the user.

```r
library(PathwaySpectra)
res <- ps_quick_bulk(
  expression = "input/expression.csv",   # first column gene IDs, other columns sample IDs, UTF-8
  metadata = "input/metadata.csv",
  sample_column = "sample_id",
  group.by = "group", group.2 = "control", group.1 = "treated",  # effect = treated - control
  paired_by = NULL,                       # or the column that identifies pairs
  input_type = "counts", species = "human",
  gene_id_type = "symbol", gene_sets = "hallmark")
psobj <- res$psobj
meta <- res$metadata

p <- ps_pathway_plot(psobj, metadata = meta, group.by = "group",
                     group.2 = "control", group.1 = "treated")
mk <- ps_find_markers(psobj, metadata = meta, group.by = "group",
                      group.2 = "control", group.1 = "treated")      # limma by default
g <- ps_gene_plot(mk, pathway = ps_pathways(psobj, "known")[1])
a <- ps_market_plot(psobj, metadata = meta, group.by = "group",
                    group.2 = "control", group.1 = "treated",
                    alpha = TRUE, output = "both")
cc <- ps_condition_cost(psobj, target = "HALLMARK_INTERFERON_GAMMA_RESPONSE",
                        metadata = meta, sample_col = "sample_id", group.by = "group",
                        group.2 = "control", group.1 = "treated")
ps_condition_pathway(cc, view = "absolute")
st <- ps_share_stack_plot(psobj$fit, meta = meta, group.by = "group")
ggplot2::ggsave("share.pdf", st$allpath, device = grDevices::cairo_pdf)
```

- `ps_quick_bulk()` fits all samples by default. Use `fit_samples` to select samples before count filtering and TMM. When grouping counts by an existing column, supply a label for every selected sample. The dialog saves the full fit with `seed = 1`, Activity, Share, aligned metadata and `run_record.R` before offering a single plot, batch export or finish. The two groups and complete pairs restrict the comparison only.
- For another comparison, reopen a trusted `ps_result.rds` from the same menu or use `ps_quick_bulk(fit_rds = ...)`. Edit a copy of `aligned_metadata.csv` to change groups. Check sample IDs against the fit. Choose **New analysis** to include samples missing from the fit. Keep the original RDS and plot folder together for replay. See [Reuse a fit](docs/articles/quick-bulk-en.html#reuse-fit).
- Scripted calls with groups return the three basic plots by default. With more than 50 Known pathways, the default also includes grouped Share bars. Use `plots = "stack"` for a stacked overview. `plots = character()` saves a new fit without plotting. The batch dialog preselects Share and Activity quadrants (δ) below 10 compared samples, or Share and excess return quadrants (α) from 10 onward. Check `output_summary.txt` for skips and `market_alpha.csv` for estimability. For paired data, batch quadrants compare groups using only complete pairs, without adjusting for pairing. Single-plot mode prompts you to use batch export or choose an unpaired design.
- In every two-group call, `group.1` is the comparison, `group.2` is the reference, and effects are `group.1 - group.2`. Read the labels from the call itself, not from what the names suggest. With `group.1 = "placebo", group.2 = "drug"` the effect is placebo − drug, so a positive effect means placebo is higher.
- For optional tests on Quick bulk sample plots, set `sample_test` to `"wilcoxon"`, `"welch_t"` or `"limma"` and `sample_fdr = TRUE` for BH q values. For `ps_pathway_plot(type = "delta")`, use `test` and `use_fdr` instead. Both default to descriptive output on sample plots. For an unpaired test, fill in all donor or patient IDs if you supply an ID column. Use one two-group contrast with at least two independent samples per group or three complete pairs. Pathway tests adjust across all evaluable Known pathways and separately across retained Unknown modules. Quick bulk member-gene tests adjust across the tested members of the selected pathway.
- For independent groups, the default `ps_pathway_plot()` lollipop shows the median difference in Activity (`group.1 - group.2`) with unadjusted Wilcoxon P. Effect sizes (`median_delta`, `delta`, `cohens_d`, `hedges_g`) and BH-adjusted `q_value` are in `attr(p, "ps_data")`. For pairs, pass `paired_by`. `ps_market_plot()` has no `paired_by`.
- `ps_share_stack_plot()` takes the fitted result list `psobj$fit`, not `psobj`, and returns a named list of plots. Save one named plot, such as `st$allpath`. With the Known denominator, the default is grouped bars above 50 Known pathways and stacked bars otherwise. Use `display = "stack"` or `display = "ledger"` to override it. Both select the top eight by mean Share with equal weight per group.
- Descriptive use without tests: `ps_find_markers(method = "none")` and `ps_pathway_plot(test = "none")`. Single-cell group tests need pseudobulk units, because cells from one donor are not independent replicates. When every donor is sampled under both conditions, make one donor × condition sample column, pass it as `sample_column`, and compare with `paired_by` set to the donor column. Pseudobulk by donor alone merges the two conditions.

### High and low groups from a fitted cohort

Use one independent cohort. Supply either `gene` or `phenotype`, and include every fitted sample in the metadata. For example, given a full bulk fit and a sample table with a numeric age column:

```r
groups <- ps_group_bulk(fit, metadata, phenotype = "age", sample_column = "sample_id")
table(groups$ps_group, useNA = "ifany")
```

- For one gene, use `gene = "IFNG"` to group by its fitted expression. For several genes, pass a character vector or comma-separated IDs. Each retained gene must match exactly. The default `score_method = "mean_z"` averages per-gene Z-scores across genes for each sample. Use `"mean_expression"` to average fitted expression directly. Omit `score_method` for a single gene or trait.
- The default `split_method = "tertiles"` sets Low at or below the lower third and High above the upper third. Alternatives are `"median"`, `"quartiles"`, `"cutoff"` with a numeric `cutoff`, and `"detected"` for one gene. Report the cutoffs and group sizes. Keep middle and missing values in the fit with `ps_group = NA`. Each group needs at least two samples.
- `ps_group_bulk()` returns metadata with `ps_group` and `ps_value` without refitting. For a guided export, use `ps_quick_bulk(fit_rds = "ps_result.rds", phenotype = "age")` with the matching `aligned_metadata.csv`. Read `grouping.csv` for labels and scores. The contrast is High minus Low. Omit `group.by`, `group.1`, `group.2` and `paired_by` when deriving groups.
- Reusing a fit preserves its original filtering design. If a grouping gene belongs to a pathway under study, flag the overlap when interpreting that association.

## 4. The four quantities

- **Activity**: the fitted coefficient of each component per analysis unit, `psobj$analysis_activity`.
- **Share**: one Known pathway's percentage of the total Known Activity in that unit, `ps_known_coefficient_share(psobj)`. Group differences in Share are in percentage points. `psobj$share` is a different allocation table that also involves Unknown, Background and the unallocated residual. Do not report it as Share.
- **Excess return (α)**: by default, the observed association of load-adjusted Activity with the phenotype (Cliff's δ) minus the association expected at the pathway's change in Share. The expectation comes from a market fit over the eligible Known pathways, which by default includes the target itself. On the α plot the x axis is ΔShare and the y axis is α. Q1 to Q4 follow the signs (+,+), (−,+), (−,−), (+,−) and are labeled Double Down, Clean Cut, Cash Drag and Value Trap. A point within the tolerance of either axis (default 0.01) has `alpha_quadrant = "boundary"`. Report its α and ΔShare as they are, say it is in the boundary band, give no quadrant and keep the recorded `alpha_status`. α needs at least `max(10, 0.05 × N)` nonzero raw coefficients across the compared units, so 4 against 4 cannot pass the default support rule. When α cannot be estimated (for example `too_sparse`), report the returned `alpha_status` and give no number. α is a point estimate, not a significance test and not a causal effect.
- **Condition cost (κ)**: the increase in residual error when the target pathway's group contrast is constrained (by default to zero) and all coefficients, including the target's per sample, are refit with the same dictionary and input. Use the original full fit, not a patient-aggregated view. Report κ only when the status is `ok` (others: `unresolved`, `infeasible`, `failed`). `ps_condition_pathway(cc)` lists the non-target components whose group contrast rises. `view = "absolute"` shows both directions with signed effects.
- For `ps_quick_bulk(plots = "cc_rank")`, rank Known pathways by default. Add `cc_rank_scope = "known_unknown"` to include retained Unknown modules. Check `role` in the combined CSV. Background is excluded and α still uses eligible Known pathways. `cc_rank_top_n` limits the plot. `cc_rank_prefilter` limits CC calculations to the largest absolute differences in mean Activity.
- To annotate every retained Unknown module, use `ps_quick_bulk(plots = "gsea", gsea_module = "all")` with `fgsea` installed. The default uses the fitted gene sets. Set `gsea_gene_sets = "go:bp"` for GO Biological Process. GSEA ranks genes by module loading and adjusts FDR within each module.
- Start with `unknown_gsea_summary.csv`. If `top_term` is `NA`, check `significant`. A count of 0 means no evaluable term had FDR < 0.05. An `NA` count means it could not be determined. See `status` and `output_summary.txt`.

## 5. Rules for the agent

- Run R and check the exit status before saying anything ran. Report the real output paths. A package that fails to install can still leave Rscript with exit status 0, so confirm with `library(PathwaySpectra)`.
- Ask before installing or upgrading anything. Installation is in `docs/docs/en/01-installation.html`. A source install needs C and C++ compilers and make. On Windows use the matching Rtools. On macOS use Xcode Command Line Tools. Install dependencies from within R as shown in the tutorial.
- Some versions of limma and edgeR need `statmod` for robust gene tests in `ps_find_markers()`. If needed, use `BiocManager::install(c("limma", "statmod"), ask = FALSE, update = FALSE)` for the default or `BiocManager::install(c("edgeR", "statmod"), ask = FALSE, update = FALSE)` for `method = "edger"`. Count preprocessing alone needs only edgeR.
- Never overwrite input files. Write to a new folder.
- To reproduce a tutorial example, use the gene sets and seed supplied with that example. `ps_fit_bulk()` defaults to `seed = 12345`. The guided `ps_quick_bulk()` workflow uses `seed = 1`. Record the seed, ordered gene sets, sample column order, input scale, gene ID handling, duplicate-gene option, package version and `sessionInfo()`.
- Retained Unknown modules are learned by NMF and fitted jointly with Known pathways and Background. Give one a biological name only when independent annotation supports it.
