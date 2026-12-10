# Latest benchmark results

**Run:** all methods on the six test datasets hosted by OpenProblems (Xenium 2, Visium 2,
Slide-tags 1, MERFISH 1), each also with 20% simulated spillover, on the team's cloud machine,
branch `board-run`, 10 December 2026. DenoIST and MIST run on the genes with the most counts
(`scripts/run_benchmark/ci_paramsets.yaml`). Scored with `scripts/run_benchmark/score_boards.py`.

## Reconstruction

Methods denoise the training counts as they are.

![Reconstruction leaderboard](leaderboard_reconstruction.png)

## Spillover removal

Before the methods saw them, 20% of each cell's training molecules were moved to its neighbours
(on Xenium, the molecules nearest to another cell are reassigned to it). The held-out molecules
were split off before that, so they are free of the simulated spillover.

![Spillover leaderboard](leaderboard_spillover.png)

## How to read them

**The truth.** On both boards, every metric compares each cell with its own held-out molecules,
an independent sample of the same cell, as molecular cross-validation does:

| Metric | Compared with each cell's held-out molecules |
|---|---|
| MCV Poisson | its predicted counts (Poisson loss) |
| MCV, 15 neighbours | the same after pooling it with its 14 nearest neighbours |
| Spatial contrast | its difference from its 10 nearest neighbours (correlation, noise-corrected), on profiles normalised to the same depth per cell |
| Within-type contrast | the same against neighbours of its own type |
| Marker leakage | at a cell-type boundary, its share of other types' markers |
| Own-marker retention | at a cell-type boundary, its amount of its own type's markers |

**The scale.** Per dataset and metric, shuffled profiles score 0, no denoising (the training
counts as they are) 0.5 (the red line on each bar) and the held-out counts 1. The held-out counts'
score is a ceiling no method can reach, as they also match their own sampling noise; what matters
is how far a method gets above no denoising. The overall score is the mean of the six metrics; an
assay's the same over its datasets.

**Colour.** For the marker metrics, blue means a method has, on average, fewer foreign or own
markers than the held-out counts (removed), orange more (leakage added, own markers inflated).

**The controls.** No denoising: the training counts. Held-out counts: the target itself. Observed
counts: training plus held-out, so they contain the target. Shuffled: profiles given to the wrong
cells. On the spillover board, also the training counts before the spillover, as a reference.

## Files

| File | Contents |
|---|---|
| `leaderboard_*.png`, `leaderboard_*.svg` | the figures (300 dpi, and vector) |
| `leaderboard_*.tsv` | the scaled scores in the figures |
| `scaled_scores.tsv` | every scaled score (dataset, board, method, metric) |
| `raw_scores.tsv` | every raw distance before scaling |

**Updating.** In a repository where `scripts/run_benchmark/run_test_local.sh` has run (it keeps
the predictions in Nextflow's `work/` directory):

    uv run scripts/run_benchmark/score_boards.py <repository> results/latest

The previous leaderboard, on 43 datasets with the earlier scoring, is in
[`results/2026-12-09_43_datasets`](../2026-12-09_43_datasets/README.md).
