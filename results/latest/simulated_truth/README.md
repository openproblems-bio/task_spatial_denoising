# Boards against the true expression (STpuppeteer simulations)

**Data.** STpuppeteer simulations on the Xenium kidney crop (`stpuppeteer_kidney_leak<L>_seed<s>`):
leakage L = 0, 5, 10, 20 and 40% of each cell's molecules counted in a neighbour, seeds 1-3, each
clean and with the benchmark's 20% simulated spillover: 15 datasets per board, 30 in all. Run on 11
December at the big run's settings (500 cells, `scripts/run_benchmark/ci_paramsets.yaml`): seed 1
from `main` at 38cdd73, seeds 2 and 3 (#82) from `main` at 92582f8 (same methods). The simulation's true expression per
cell and gene (`layers['true_mu']`, the expected count before the Gamma-Poisson noise and the
leakage) is rebuilt exactly from the stored simulation parameters
(`scripts/create_resources/stpuppeteer_leakage_truth.py`; see `docs/dataset_provenance.md`). These
datasets are not part of the main boards.

**Scoring.** The same code and figure as the main boards: `scripts/run_benchmark/score_boards.py
--truth true_mu`. The seven metrics are the main boards' ones, with the true expression (scaled to
the total of the held-out counts) in place of the held-out counts as the truth:

- MCV Poisson and MCV over 15 neighbours: the Poisson loss against the true expression, minus the
  true expression's own loss;
- spatial and within-type contrast: the calibration slope against the true contrast, exact
  (`|log beta|`, `beta = sum(P C*) / sum(P^2)`; docs/contrast_metrics.md);
- marker leakage and own-marker retention: each boundary cell's true share of other types' markers
  and true amount of its own. The markers are chosen from the data, as on the main boards: the
  simulated types' true mean profiles differ by less than 3-fold except for one type, so the same
  rule on the true expression finds too few markers;
- cell-cell geometry: correlation with the true cell-cell inner products.

No noise correction is applied (the truth has no noise), and the truth is normalised by its own
depth, so the true expression scores exactly 1 on every metric. Scaling as on the main boards:
shuffled 0, no denoising 0.5, true expression 1. **The held-out counts** (`perfect_denoising`,
"held-out counts (10% sample)") are a control here: a sparse 10% sample of each cell, far from the
truth, not the ideal. The columns after the metrics are the leakage levels, each the mean over the 3
seeds (and the 7 metrics). Runtime and peak memory come from the Nextflow traces of the two runs.

    uv run scripts/run_benchmark/score_boards.py <bigrun2b>,<bigrun3s> . \
      'stpuppeteer_kidney_leak\d+_seed\d+(_spillover20)?' --truth true_mu --trace <trace>,<trace>

**Reconstruction** (each board is also drawn from no denoising, `*_from_baseline.png`):

[![Simulated truth, reconstruction](leaderboard_reconstruction.png)](leaderboard_reconstruction.svg)

**Spillover removal** (20% of the training molecules moved to neighbours):

[![Simulated truth, spillover](leaderboard_spillover.png)](leaderboard_spillover.svg)

## Files

- `leaderboard_{reconstruction,spillover}[_from_baseline].{png,svg}` and `.tsv`: the boards. The
  tables add each method's standard deviation across the 3 seeds (`*_sd_seeds`: of the overall
  score, of each metric and of each leakage level's score).
- `raw_scores.tsv`, `scaled_scores.tsv`, `runtime_memory.tsv`: as for the main boards.
- `heldout/`: the same 30 simulations scored on the main boards' held-out metrics (plain
  `score_boards.py`).
- `rank_comparison.tsv`: per board and metric, the Spearman correlation of the 22 methods' scores
  against the truth with those against the held-out counts, on the same simulations and on the
  main boards' real datasets (`scripts/run_benchmark/compare_simulated_truth.py`).
- `four_metrics/`: the earlier secondary board (`scripts/run_benchmark/score_simulated_truth.py`, now
  on seeds 1-3): cell and gene correlation, log RMSE and misplaced share on log-normalised profiles.

## Findings

- **Ranking.** Against the truth: biPCA 0.86, DCA 0.81, scVI 0.79, expression kNN smoothing 0.78,
  MAGIC 0.77, resolVI 0.76, truncated SVD 0.74 (reconstruction); nearly the same order on the
  spillover board (0.81 to 0.68). Spatial kNN smoothing, MIST and DenoIST with molecules (0.31-0.47)
  are below no denoising (0.54), as on the held-out boards.
- **Agreement with the held-out metrics, metric by metric** (Spearman over 22 methods,
  reconstruction / spillover):

  | metric | same simulations, held-out truth | main boards, real data |
  |---|---|---|
  | overall | 0.97 / 0.97 | 0.86 / 0.85 |
  | MCV Poisson | 0.98 / 0.97 | 0.88 / 0.85 |
  | MCV, 15 neighbours | 0.87 / 0.89 | 0.89 / 0.89 |
  | spatial contrast | 0.96 / 0.93 | 0.88 / 0.85 |
  | within-type contrast | 0.82 / 0.80 | 0.83 / 0.85 |
  | marker leakage | 0.94 / 0.94 | 0.64 / 0.75 |
  | own-marker retention | 0.85 / 0.96 | 0.65 / 0.55 |
  | cell-cell geometry | 0.96 / 0.93 | 0.50 / 0.41 |

  On the same data, the held-out counts rank the methods much as the truth does on every metric.
  The contrast metrics are the calibration slope since 11 December
  ([docs/contrast_metrics.md](../../docs/contrast_metrics.md)). With the earlier noise-corrected
  correlation they agreed least, at 0.72 / 0.62 (spatial) and 0.27 / 0.43 (within type), and the
  overall board at 0.83 / 0.78 (0.62 / 0.64 with the real-data boards). The held-out boards' scores
  are lower overall (biPCA 0.71 against the held-out counts, 0.86 against the truth): the held-out
  counts are noisy, so even a perfect prediction would not reach 1 there.
- **Leakage level.** No method improves with leakage as a leakage correction would: from 0 to 40%
  leakage most methods lose 0.01-0.11 (biPCA 0.89 to 0.80), and no denoising 0.55 to 0.51. Sanity
  and MIST score a little higher at 40% than at 0%; for Sanity that is its seed variation (below).
- **Seeds.** Scores vary little across seeds (standard deviation of the overall score at most 0.03),
  except Sanity (0.17 reconstruction, 0.13 spillover): on 3 of the 5 seed-2 reconstruction datasets
  (leakage 5, 10 and 20%) its prediction is far off (MCV Poisson 0.43 against 0.09 on the others).
- **Caveats.** One tissue, 500-cell crops, 3 seeds; the simulated leakage moves molecules to
  neighbours, which may not match how DenoIST models contamination.
