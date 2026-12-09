# Latest benchmark results

![Leaderboard](leaderboard.png)

**Run:** the Benchmark workflow on `main` at commit 1c7e6f7, 8 December 2026
([run 48027959149](https://github.com/openproblems-bio/task_spatial_denoising/actions/runs/48027959149)):
16 test datasets (the hosted test datasets plus crops of 2,500 cells), DenoIST and MIST on the
500 genes with the most counts. It predates `alra_no_rescale`, `truncated_svd` and the new
datasets and metrics under review.

**How to read it.** As on the OpenProblems website, each score is scaled per dataset and metric
between the worst and the best control method (0 and 1, clipped), then averaged: per metric over
datasets, per assay over the metrics and datasets of that assay, and overall over everything. The
controls are shown below the methods. Only the metrics that rank methods are included; the scores
of all metrics are in `scores.tsv`.

| File | Contents |
|---|---|
| `leaderboard.png`, `leaderboard.svg` | the figure |
| `leaderboard.tsv` | the scaled scores in the figure |
| `scores.tsv` | every raw score of the run (dataset, method, metric, value) |

**Updating.** From the scores of a run (the `benchmark-results` artifact of a Benchmark run, or a
run on a cloud machine):

    uv run scripts/run_benchmark/plot_leaderboard.py <scores.tsv> results/latest

then copy `scores.tsv` here and update the run above.
