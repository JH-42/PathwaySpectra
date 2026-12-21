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
