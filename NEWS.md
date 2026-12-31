# PathwaySpectra 1.1.3

- `ps_find_markers()` and `ps_pathway_plot()` keep the requested comparison
  direction under custom R contrasts. limma returns test results even when
  a single feature is eligible. Failed Welch tests now give a reason.
- `ps_market_plot()` preserves ties after adjusting for total Activity.
  Previously, changing the sample order could change Cliff’s delta and α.
- `ps_alpha_gene_sensitivity()` checks that the supplied marker results
  use the same expression values. Removing a gene can leave too few
  positive observations to estimate α. These cases are marked `too_sparse`.
- `ps_find_markers()` and `ps_pathway_plot()` check the original donor and
  sample IDs even if you supply new metadata. Error messages now identify
  pseudobulk samples that lack a sample ID or contain cells from several donors.
  If the saved fit links a unit to one sample, the message includes the
  sample ID, as in `PB00001 (L01)`.
  You can still plot group differences for these samples.
- Duplicate column names and IDs that differ only in surrounding whitespace
  now stop the analysis. Missing numeric IDs stay missing.
- If several pseudobulk samples share a `sample_id`, check what it records.
  If it holds sequencing batches and another column identifies the samples,
  rename the batch column in both the sample table and `fit$metadata`.
  You can then repeat the comparison without refitting.
- Composition plots and exports preserve pathways that share a name
  with a sample column or a pooled category.
- `ps_gsea()` accepts a gene column named `.rownames` and requires one
  ranking score per row.
- In `ps_quick_bulk()`, you can reselect files, group or phenotype columns
  and expression units. If matching to a built-in gene set collection fails,
  you can choose the species or gene ID type again. You can also resize
  individual plots before saving.
- `ps_quick_bulk()` asks you to check log2 values above 20 or all-integer
  CPM or TPM values. Scripts warn and keep the units you chose.
- `ps_quick_bulk()` identifies group labels that differ only in surrounding
  whitespace and asks you to correct them. It never merges the groups.
  Regrouping never changes the gene filter. New counts fits record the
  grouping used for filtering and report it if you change grouping columns.
- `ps_quick_bulk()` remembers which samples you excluded when you choose
  another expression file. New samples are selected by default.
- For long lists, `ps_quick_bulk()` dialogs show the count and up to ten
  examples. The R console shows the full list.
- `ps_quick_bulk()` reads the correct sample column even when its name
  matches the gene ID header. For raw counts grouped by a metadata column,
  it lists selected samples missing a group. Fill in the labels or use
  `fit_samples` to select samples by ID. Outside the sample ID column,
  unquoted `NA` means missing in a CSV. Write `"NA"` for a group named NA.
- `ps_phenotype_plot()` and `ps_condition_cost()` treat numeric `NaN` as
  missing and keep the text label `"NaN"` as a category.
- Marker and pathway tests check recorded donor IDs for the samples
  being compared. Paired tests skip incomplete pairs and need at least
  three complete pairs. If a separate donor ID column is present, a
  missing ID in any retained pair stops the test.
- Cell and spot projections keep placeholder IDs distinct from real
  samples. This also applies to cells with missing sample IDs displayed
  after a pseudobulk fit.
- SuperCell allocates targets across large samples without integer overflow.
- `ps_condition_cost()` and `ps_condition_pathway()` require unique column
  names and one role per component in the role table.
- `ps_pathways()` checks for duplicate column names in the role table
  when you filter by role. `ps_project_bulk()` checks before projection.
- Jobs started together with the same random seed now mark their solver
  processes separately to avoid stopping each other’s solvers.

# PathwaySpectra 1.1.2

- SuperCell uses R’s default random number generators. Optional Louvain
  clustering now derives a fixed seed for each group from `seed`. Results
  may differ if you use Louvain or previously used nondefault generators.
  Fitting restores your session’s original settings and seed.
- The package reports likely species or gene identifier mismatches and
  identifies gene sets with identical detected members.
- `ps_alpha_from_coordinates()` excludes Unknown modules when scoring
  coordinates from a market plot. Large groups no longer cause integer
  overflow in Cliff’s delta.
- `ps_fit_sc()` reports samples left out of the fit after SuperCell filtering.
  SuperCell plots preserve spaces and punctuation in metadata column names.
- `ps_pathway_plot()` reports the direction of the displayed difference
  for both means and medians.
- `ps_quick_bulk()` stops when an encoding error would truncate an input
  file. Replaying an analysis preserves cutoff precision.
- Guided bulk analysis plots groups defined by gene expression or phenotype.
  In `ps_quick_bulk()`, paired comparisons omit samples with blank or `NA`
  pair IDs. With incomplete patient IDs, guided unpaired comparisons keep
  the descriptive plots and skip tests requiring independent samples.
  Paired plots omit P values if a donor appears in multiple pairs or a
  `patient_id` or `sample_id` column not used for pairing has missing values.
  Skipping a test for one comparison preserves your test choice for the next
  single plot.
- Unpaired tests require complete, unique IDs in the samples being compared.
  Checks for repeated IDs and inconsistent pair IDs now recognize
  leading and trailing full-width and nonbreaking spaces.
  PathwaySpectra checks columns such as `sample_id`, `donor`, `mouse_id` and
  `subject`. Pseudobulk plots check the original cell-level IDs even when
  the sample table uses sample names as placeholders for patient IDs.
  For paired samples, specify `paired_by` in `ps_pathway_plot()` or
  `ps_find_markers()`. With missing or repeated IDs, `ps_phenotype_plot()`
  shows associations without P values. Samples with no phenotype are ignored.
- `ps_quick_bulk()` reports missing or repeated IDs in the console and in
  `output_summary.txt` when it omits P values from a phenotype plot.
- `ps_phenotype_plot()` keeps numeric traits such as age numeric when
  matching cells to SuperCells.
- `ps_quick_bulk()` and `ps_share_stack_plot()` default to grouped bars
  for Known Share when the fit has more than 50 Known pathways. Stacked
  bars remain available. Both use the same ranking by mean Share, giving
  each group equal weight.
- Individual and batch exports use compact layouts that wrap long pathway
  names and leave room for legends, P values and FDR labels. Unpaired
  sample plots show the reference group on the left.
- `ps_share_stack_plot()` distinguishes pathways in custom dictionaries,
  respects factor order and omits samples with missing group labels.
  Grouped bars use color to distinguish groups.

# PathwaySpectra 1.1.1

## Guided bulk analysis

- With `export` installed, both save options in the single-plot preview
  now include an editable `plot.pptx` alongside the PNG and PDF.
- Fixed a display issue in RGui on Windows that could leave the sample
  selection window blank in `ps_quick_bulk()`.
- Tk dialogs now give long titles more room and show the OK and Cancel
  buttons in a consistent order.
- RGui now shows progress messages while the analysis runs.
- On macOS, clicking OK without selecting an item from a menu now prompts
  you to make a selection.
- If you leave the gene or cutoff field blank, the dialog prompts you to
  enter a value.
- If you cancel a change of groups or select an invalid grouping column
  during plot preview, you can continue with the previous comparison.
- PathwaySpectra now uses `normLibSizes()` for TMM normalization when available to avoid a rename notice from edgeR.

# PathwaySpectra 1.1.0

## Grouping bulk samples

- Use `ps_group_bulk()` or the `ps_quick_bulk()` dialog to group samples by
  gene expression or a numeric trait. The default comparison uses the upper
  and lower thirds of the fitted cohort.
- For multiple genes, the score is the mean of their per-gene Z-scores.
  Use `score_method = "mean_expression"` to average expression on the fitted
  scale. The guided workflow saves scores, cutoffs and groups in `grouping.csv`.
- When you switch from a plot with a partial sample table to automatic
  grouping, `ps_quick_bulk()` checks for missing samples against the full
  saved fit.

## Condition cost rankings

- In batch export, rank Known pathways alone (the default) or include
  retained Unknown modules with `cc_rank_scope = "known_unknown"`.
  The combined CSV identifies each type in `role`. Background stays out
  of the ranking. The set of pathways used for α is unchanged.

## Unknown module annotation

- Annotate one module or all retained Unknown modules in the batch dialog.
  The default uses the gene sets from the fit and the module with the
  highest mean Activity across both groups.
- In `ps_quick_bulk()`, set `plots = "gsea"` and `gsea_module = "all"`
  to get a summary in `unknown_gsea_summary.csv` and separate results
  for each module. Use `gsea_gene_sets = "go:bp"` for GO Biological Process.

## Installation and dialogs

- `ps_find_markers()` now explains when robust gene tests need `statmod`
  with some versions of limma or edgeR.
- On supported macOS desktops, `ps_quick_bulk()` uses native dialogs for
  file and menu selection without requiring XQuartz.
- Installing from source requires C and C++ compilers and make.

## Reproducibility and performance

- HALS runs on one thread with a fixed summation order. R generates both
  initial matrices from the chosen seed. Bulk log2 transformation uses
  Alexei Sibidanov’s [CORE-MATH](https://core-math.gitlabpages.inria.fr/)
  implementation.
- Refitting can change Unknown modules, Activity, α and condition cost
  even with the same seed. Keep the saved fit and package version for
  reproducibility. Opening a saved fit does not refit the model.
- BPP remains the default NNLS solver. Set
  `options(PathwaySpectra.experimental_sparse_active = TRUE)` to try the
  sparse solver. It uses the same final KKT check. If the sparse solver
  fails, PathwaySpectra retries all NNLS blocks with BPP and records the
  reason.
- Named NMF algorithm strings such as `params["nmf_algo"]` now select the
  same solver and thread settings as plain strings.
- Gene mapping and module overlap calculations use batched lookups and
  sparse matrices. Dictionary checks reuse results for identical inputs.

# PathwaySpectra 1.0.0.1

- `ps_pathway_plot(type = "delta")` now keeps all requested pathways in
  `ps_data`. The `top_n` setting limits the number of panels shown.
- `ps_quick_bulk(plots = "cc_rank")` now calculates condition cost for all
  eligible Known pathways by default. The plot shows the eight highest
  certified costs. Use `cc_rank_top_n` to change the display count or
  `cc_rank_prefilter` to select candidates by absolute difference in mean
  Activity. The CSV lists all Known pathways, including those without a rank.
- `ps_quick_bulk()` now includes all eligible Known pathway pairs in both
  correlation tables and plots the ECDF of all finite absolute correlations.
  The heatmap shows up to eight pathways with the largest absolute
  differences in mean Activity.
- The `ps_quick_bulk()` single-plot dialog preserves the selected groups,
  pairing column, and pathway when available.
- `ps_render_market(view = "quadrant")` uses the focus color for highlighted
  items when no explicit color applies. Set `x_tolerance` and `y_tolerance`
  to redraw custom boundary bands from existing coordinates.
- `ps_share_stack_plot()` uses the saved closed allocation for the Unknown
  panel and `denominator = "closed"`.

# PathwaySpectra 1.0.0

Initial release.

- `ps_fit_bulk()`, `ps_fit_pseudobulk()`, `ps_fit_sc()`, and
  `ps_fit_spatial()` jointly fit Known pathways, Unknown modules, and a
  Background component to bulk, single-cell, and spatial expression data.
- `ps_project_bulk()`, `ps_project_sc()`, and `ps_project_spatial()` score
  samples, cells, or spots with a fitted dictionary.
- `ps_known_coefficient_share()` returns Share, each Known pathway's
  Activity as a percentage of the total Known Activity in each unit.
- `ps_condition_cost()` estimates condition cost for a group comparison.
  `ps_condition_gene()` reports signed gene contributions.
- With `alpha = TRUE`, `ps_market_plot()` reports excess return (alpha) for
  eligible Known pathways. Pathways with estimable alpha outside the
  boundary band are assigned to one of four quadrants.
- `ps_quick_bulk()` compares two groups from CSV files and saves the fit as
  `ps_result.rds`. It offers four-quadrant and condition cost plots
  with optional PowerPoint export.
