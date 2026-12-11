# Experimental board: scores against the true expression (STpuppeteer simulations)

**Data.** Fifteen STpuppeteer simulations on the Xenium kidney crop (`stpuppeteer_kidney_leak<L>_seed<s>`,
leakage L = 0, 5, 10, 20 and 40% of each cell's molecules counted in a neighbour; seeds 1, 2 and 3),
each clean and with the benchmark's 20% simulated spillover: 30 datasets, run on 11 December at the
big run's settings (500 cells, `scripts/run_benchmark/ci_paramsets.yaml`), seed 1 from `main` at
38cdd73, seeds 2 and 3 (#82) from `main` at 92582f8 (same methods). The
simulation's true expression per cell and gene (`layers['true_mu']`, the expected count before the
Gamma-Poisson noise and the leakage) is rebuilt exactly from the stored simulation parameters
(`scripts/create_resources/stpuppeteer_leakage_truth.py`; see `docs/dataset_provenance.md`).

**Scoring.** `scripts/run_benchmark/score_simulated_truth.py`: every profile normalised to the same
depth per cell and log1p-transformed; four distances to the truth (cell correlation, gene
correlation, log RMSE, misplaced share = the share of a cell's expression in the wrong genes),
scaled per dataset as on the main boards (shuffled 0, no denoising 0.5, the truth 1). Here
`perfect_denoising` is the held-out counts, a sparse 10% sample of the cell, so it scores far below
no denoising. These datasets are not part of the main boards.

Files: `leaderboard_simulated_truth.{png,tsv}`, `scaled_scores.tsv`, `raw_scores.tsv`,
`by_leakage.tsv` (scaled, per leakage level), `by_leakage_raw.tsv` (raw distances per leakage
level), `rank_comparison.tsv` (ranks here and on the main held-out boards), and `heldout/`: the
same 30 datasets scored on the main boards' held-out metrics with `score_boards.py`.

![Simulated truth leaderboard](leaderboard_simulated_truth.png)

## Findings

- **Ranking.** Against the true expression: biPCA 0.82, MAGIC 0.80, DCA 0.77, resolVI 0.77, scVI
  0.76, SAVER 0.74 (reconstruction; spillover similar). With seed 1 alone the scores were within
  0.01 of these. Expression-space smoothing and low-rank
  methods come out well ahead of no denoising, much further than on the held-out boards.
- **Agreement with the held-out boards.** Spearman correlation of the 22 methods' ranks, truth vs
  held-out metrics on the same 30 simulations: 0.51 (reconstruction), 0.49 (spillover) (seed 1
  alone: 0.54 and 0.52); truth vs the main boards over all 89 real datasets: 0.38 and 0.36. Both orderings put biPCA, MAGIC, DCA, scVI
  and SAVER in the upper half. The held-out metrics rate spatial smoothing, STAGATE and resolVI much
  lower (0.30-0.44 vs 0.56-0.76 against the truth): their contrast and geometry metrics penalise
  neighbouring cells becoming alike, which the truth here barely does, since the simulated
  expression varies smoothly within cell types.
- **Leakage level** (numbers from seed 1; seeds 2 and 3 agree within 0.01 on the scaled scores). No method's score improves with leakage in the way a leakage correction
  would. Without denoising, the misplaced share falls slightly from 0.38 to 0.34 between 0 and 40%
  leakage (the added molecules lower the counting noise, and leaked molecules mostly come from
  similar neighbours), and the best methods get slightly worse (biPCA 0.11 to 0.15).
- **DenoIST** (seed 1) with molecule positions removes 23% of the counts at 0% leakage and 27% at 40%;
  the radius-1 variant 31% and 44%. So the removal grows only a little with the true leakage, and it
  is far above it at low leakage; the profiles it leaves are further from the truth than the input
  (misplaced share 0.55-0.58 vs 0.34-0.38), and it scores near the shuffled control. At cell
  centroids it removes 0-2% and stays at no denoising. Proseg removes little here and sits just
  above no denoising (0.54).
- **Caveats.** Three seeds of one simulation design, one tissue, 500-cell crops; the simulated leakage moves molecules to
  neighbours, which may not match how DenoIST models contamination.
