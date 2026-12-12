# Figures

Build all: `bash paper/figures/make_all.sh` (after `bash env/setup.sh`). Each script reads only files in `results/`,
writes `figN_name.pdf` (vector, except the point cloud in fig 2a) and a 200 dpi `figN_name.png` preview.
Shared style, policy names, colours: `figstyle.py`. No plotted number is typed in a script. Widths: fig 1 to 5 are full
width (17 cm). Fonts 6.3 to 9 pt at print size. No titles inside figures. Policy colours also differ in marker, line
style or hatch, so they read in greyscale. Greys for "No panel" and "Random genes" are deliberate reference colours.

Policy names used in all figures: No panel, Random genes, Expression only, K-value, K-value top half by expression
(K with the expression filter), Fewest short reads (the genes with the lowest short-read depth), Posterior variance,
Posterior variance at the size of the value panel (matched size), Value first read, Value capacity grid (the
capacity-grid rule). Short labels in panels with little room: Top K, K, filter, Few short reads, Post. var.,
Post. var., matched, Value, first, Value, grid.

## fig1_overview (`make_fig1_overview.py`)
- Inputs: none. A schematic with no numbers.
- Caption facts: (a) a short read joins the class of all isoforms that can produce it. (b) long reads start at the 3' end
  and are full length or truncated; a truncated read fits several isoforms. (c) a fixed long-read budget is spent on a
  chosen set of genes (the panel); the other genes keep short reads only.

## fig2_rankings (`make_fig2_rankings.py`)
- Inputs: `results/rankings/gencode50_structure.tsv.gz` (columns `rank_K`, `rank_voi_structure`, `rank_deficient`),
  `agreement.tsv` (columns `a`, `b`, `set`, `spearman`, `top{100,500,2000}_overlap`, `top{k}_expected_random`),
  `regimes.tsv` (threshold 0.25; columns `diverging_rank_deficient`, `diverging_full_rank_trunc_sensitive`,
  `diverging_other`, `n_genes`).
- a: percentile rank by K (miniQuant code) against percentile rank by the structure-only first-read value, 35,205 GENCODE
  v50 genes; hexagon shade is log gene count; black points are rank-deficient genes (share printed in the legend).
- b: share of the top 100, 500, 2,000 genes that both rankings contain, with the share expected by chance (black
  ticks). Four comparisons: GENCODE v50 K against structure-only value; K562 (Ensembl 91, expressed genes) K against
  structure-only value, expression-aware value, capture index (100 reads at median expression).
- c: share of genes whose percentile rank differs by 0.25 or more, split into rank-deficient, truncation-sensitive
  and other (the other class includes the depth effect). Percentages are of all genes in the comparison.
- Caveat for the caption: value ranks are model values at a fixed prior, full-length share and depth, not simulation results.

## fig3_simulation (`make_fig3_simulation.py`)
- Inputs: `results/sim/main/scenarios_by_metric.tsv` (columns `policy`, `panel_size`, `budget`, `measure`=sq, `metric`,
  `mean`, `lo`, `hi`), `results/sim/added/scenarios.tsv` (the fewest-short-reads rows of panel a),
  `results/sim/added/paired.tsv` (columns `design`, `policy`=voi_capacity, `versus`, `panel_size`, `budget`, `metric`,
  `rel_reduction`, `rel_lo`, `rel_hi`).
- a: mean squared usage error (equal weight per gene) against panel size at 108,100 long reads, 95% intervals over 40
  replicates; the dashed line is no panel.
- b, c: relative error reduction of the capacity-grid value panel against top K (b) and against the genes with the
  fewest short reads (c) at 108,100 long reads, with equal weight per gene, with expression weights and reweighted to
  all expressed genes, for panels of 50, 200 and 500 genes. Paired 95% intervals.
- d: the equal-weight reduction against the genes with the fewest short reads at 108,100 long reads, by the source of
  the design data: the same replicate (40 replicates), an independent replicate and a second replicate of the same
  cell line (16 replicates each).

## fig4_sgnex (`make_fig4_sgnex.py`)
- Inputs: `results/sgnex/added/by_setting.tsv` (gain by policy, panel size and budget, with 95% t-intervals over the
  six test configurations), `results/sgnex/added/paired.tsv` (value panel minus each other policy, paired t-intervals),
  `results/sgnex/added/by_line.tsv` (the same differences by cell line), `truth_quality.tsv` (`comparison`=
  truth_half_vs_half, `stratum`, `mean_sq`), `sequin_check.tsv` (`comparison`, `mean_sq`).
- a: equal-weight gain (short-read-only error minus error with long reads, squared usage) against long reads for panels
  of 500 genes, mean over the six test configurations with 95% t-intervals. Only cells where all six configurations were
  fed are drawn, so a line ends where a configuration could not supply the full budget.
- b: paired difference of the value panel minus each other policy at 500 genes and 5,000 reads, with 95% t-intervals;
  points are the cell-line means (HCT116, K562, MCF7).
- c: expression-weighted gain in the same cell, with 95% intervals.
- d: the error floor of the truth. Sequin genes: error of the short-read estimate, of the pooled long-read truth and of
  the test long reads against the known sequin mix (one point per sample carrying sequins). Right: disagreement between
  two halves of the truth replicates by depth third (one point per configuration). Black bars are means.

## fig5_stopping (`make_fig5_stopping.py`)
- Inputs: `results/stopping/regret_by_rule.tsv` (`k`, `target`, `rule`, `fisher_rel_mean`, `fisher_rel_lo`,
  `fisher_rel_hi`, `N_over_Nstar_median`).
- a to c: relative regret on the Fisher-form loss against the oracle stop of each replicate, for panels of 50, 200 and
  500 genes, at five price levels labelled by the nominal oracle stop (reads per panel gene; the replicate's own oracle
  stop differs, see `results/stopping/calibration.tsv`). Log scales; mean over 30 replicates with 95% intervals. The black dashed
  line is the oracle restricted to the batch grid, the floor for the batch rules.
- d: median ratio of the stopping point to the oracle stop for panels of 200 genes (pilot-only omitted).
- The rule "run to the largest depth" is not drawn (regret above the axis range at most targets, source rows `run_to_end`).
