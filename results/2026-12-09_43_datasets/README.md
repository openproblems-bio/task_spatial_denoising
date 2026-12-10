# Benchmark results, 9 December 2026 (43 datasets, earlier scoring)

This leaderboard uses the scoring before `score_boards.py`: one leaderboard, with the marker
metrics compared with averages of the full data. The current results are in
[`results/latest`](../latest/README.md).

![Leaderboard](leaderboard.png)

**Run:** on the team's cloud machine (`scripts/run_benchmark/cloud/bench.sh`), branch
`more-datasets` at commit 09b188b, 9 December 2026: 43 test datasets across 11 assays (the hosted
test datasets plus crops of 2,500 neighbouring cells per section, smaller sections whole), with
no failed runs. DenoIST and MIST are run on the 500 genes with the most counts. It does not include
DenoIST with molecule positions or molecule-level spillover. The spillover columns come from an earlier run (below).

**How to read it.** Each score is scaled per dataset and metric between three controls: shuffled
profiles at 0, no denoising at 0.5 and the held-out counts (perfect denoising) at 1, linearly in
between. Below 0.5 is worse than leaving the counts alone: the red line on each bar marks it.
Scaling between the worst and best control, as on the OpenProblems website (`--anchor 0`),
squeezes the methods together, because shuffled profiles are far worse than any method.

**What is ranked.** Molecular cross-validation (per cell, and pooled over 15 neighbours), spatial
contrast and within-type contrast on the 43 datasets (blue), and marker leakage and own-marker
retention on the datasets with 20% simulated spillover (orange). There the held-out counts are the
ideal answer, so these two are scored by the distance to it: a method that overshoots, e.g. by
inflating expression, loses as much as one that falls short. The overall score is the mean of these
six, each counting equally; an assay's score the same over its datasets. On the datasets as they
are, real spillover is in both halves of the split and the held-out counts are no better than no
denoising on the marker metrics (n/a), so there they only show whether a method adds leakage (grey,
not ranked).

**Spillover datasets.** Until the cloud run of all 43 datasets with spillover is done, they are
the 16 of the earlier Benchmark run on `main` ([run 48254181427](https://github.com/openproblems-bio/task_spatial_denoising/actions/runs/48254181427),
commit de1c400), whose `_spillover20` scores are added to `scores.tsv`.

| File | Contents |
|---|---|
| `leaderboard.png`, `leaderboard.svg` | the figure |
| `leaderboard.tsv` | the scaled scores in the figure |
| `scores.tsv` | every raw score of the run (dataset, method, metric, value) |

**Updating.** From the scores of a run (the `benchmark-results` artifact of a Benchmark run, or a
run on a cloud machine):

    uv run scripts/run_benchmark/plot_leaderboard.py <scores.tsv> results/latest

then copy `scores.tsv` here and update the run above.
