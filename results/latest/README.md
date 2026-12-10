# Latest benchmark results

![Leaderboard](leaderboard.png)

**Run:** on the team's cloud machine (`scripts/run_benchmark/cloud/bench.sh`), branch
`more-datasets` at commit 09b188b, 9 December 2026: 43 test datasets across 11 assays (the hosted
test datasets plus crops of 2,500 neighbouring cells per section, smaller sections whole), with
no failed runs. DenoIST and MIST are run on the 500 genes with the most counts. It does not include
DenoIST with molecule positions or molecule-level spillover. The spillover columns come from an earlier run (below).

**How to read it.** As on the OpenProblems website, each score is scaled per dataset and metric
between the worst and the best control method (0 and 1, clipped), then averaged: per metric over
datasets, per assay over the metrics and datasets of that assay, and overall over everything. The
controls are shown below the methods. Only the metrics that rank methods are included; the scores
of all metrics are in `scores.tsv`.

**Spillover columns (orange).** Each method's overall score and marker leakage on datasets with
20% of each cell's training molecules moved to its neighbours, outside the overall ranking. Until
the cloud run of all 43 datasets with spillover is done, they come from the 16 datasets of the
earlier Benchmark run on `main` ([run 48254181427](https://github.com/openproblems-bio/task_spatial_denoising/actions/runs/48254181427),
commit de1c400), whose scores for the `_spillover20` datasets are added to `scores.tsv`.

| File | Contents |
|---|---|
| `leaderboard.png`, `leaderboard.svg` | the figure |
| `leaderboard.tsv` | the scaled scores in the figure |
| `scores.tsv` | every raw score of the run (dataset, method, metric, value) |

**Updating.** From the scores of a run (the `benchmark-results` artifact of a Benchmark run, or a
run on a cloud machine):

    uv run scripts/run_benchmark/plot_leaderboard.py <scores.tsv> results/latest

then copy `scores.tsv` here and update the run above.
