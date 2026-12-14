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
