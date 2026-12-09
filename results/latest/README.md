# Latest benchmark results

![Leaderboard](leaderboard.png)

**Run:** the Benchmark workflow on `main` at commit de1c400, 9 December 2026
([run 48254181427](https://github.com/openproblems-bio/task_spatial_denoising/actions/runs/48254181427)):
16 test datasets (the hosted test datasets plus crops of 2,500 cells), each also run with 20%
simulated spillover, so 32 in all. DenoIST and MIST are run on the 500 genes with the most counts.
It does not yet include DenoIST with molecule positions, molecule-level spillover, or the datasets
under review.

**How to read it.** As on the OpenProblems website, each score is scaled per dataset and metric
between the worst and the best control method (0 and 1, clipped), then averaged: per metric over
datasets, per assay over the metrics and datasets of that assay, and overall over everything. The
controls are shown below the methods. Only the metrics that rank methods are included; the scores
of all metrics are in `scores.tsv`.

**Spillover columns (orange).** The same scores on the 16 datasets with 20% of each cell's
training molecules moved to its neighbours: the overall score, and marker leakage alone. They are
not part of the overall ranking. The held-out molecules are left unchanged, so a method that removes
the moved molecules scores higher. Marker leakage shows this; molecular cross-validation barely
does.

| File | Contents |
|---|---|
| `leaderboard.png`, `leaderboard.svg` | the figure |
| `leaderboard.tsv` | the scaled scores in the figure |
| `scores.tsv` | every raw score of the run (dataset, method, metric, value) |

**Updating.** From the scores of a run (the `benchmark-results` artifact of a Benchmark run, or a
run on a cloud machine):

    uv run scripts/run_benchmark/plot_leaderboard.py <scores.tsv> results/latest

then copy `scores.tsv` here and update the run above.
