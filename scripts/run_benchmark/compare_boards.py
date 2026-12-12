# /// script
# requires-python = ">=3.10"
# dependencies = ["pandas", "scipy"]
# ///
"""Compare the method rankings of two score_boards.py outputs (e.g. two held-out targets).

    uv run scripts/run_benchmark/compare_boards.py <board dir A> <board dir B>

For each board and metric: the Spearman correlation between A and B of the methods' scaled scores,
per dataset (median and minimum over datasets) and of their means over datasets; and the order of
the controls under A and B. Controls are left out of the correlations.
"""
import sys

import pandas as pd
from scipy.stats import spearmanr

a, b = (pd.read_csv(f"{d}/scaled_scores.tsv", sep="\t") for d in sys.argv[1:3])
controls = {"perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising", "original_counts", "replicate_target"}
m = a.merge(b, on=["dataset", "board", "method", "metric"], suffixes=("_a", "_b"))
rows = []
for (board, metric), g in m[~m.method.isin(controls)].groupby(["board", "metric"]):
  per_ds = [spearmanr(d.scaled_a, d.scaled_b)[0] for _, d in g.groupby("dataset")]
  means = g.groupby("method")[["scaled_a", "scaled_b"]].mean()
  rows.append({"board": board, "metric": metric, "n_datasets": len(per_ds),
               "rank_corr_of_means": spearmanr(means.scaled_a, means.scaled_b)[0],
               "median_per_dataset": pd.Series(per_ds).median(), "min_per_dataset": min(per_ds)})
for board, g in m[~m.method.isin(controls)].groupby("board"):
  overall = g.groupby("method")[["scaled_a", "scaled_b"]].mean()
  rows.append({"board": board, "metric": "overall", "n_datasets": g.dataset.nunique(),
               "rank_corr_of_means": spearmanr(overall.scaled_a, overall.scaled_b)[0]})
print(pd.DataFrame(rows).round(3).to_string(index=False))
print("\nControls, mean scaled score (A / B):")
ctl = m[m.method.isin(controls)].groupby(["board", "method", "metric"])[["scaled_a", "scaled_b"]].mean()
print(ctl.round(2).unstack("metric").to_string())
