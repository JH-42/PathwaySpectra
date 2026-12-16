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
- `ps_share_stack_plot()` uses the saved closed allocation in current fits
  for the Unknown panel and `denominator = "closed"`. It can still read the
  allocation from older fits.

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
