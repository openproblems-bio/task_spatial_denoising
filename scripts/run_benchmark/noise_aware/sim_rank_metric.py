# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata>=0.11", "zarr>=3", "numpy", "scipy", "pandas", "scikit-learn"]
# ///
"""Per-metric Spearman (Pearson of ranks) vs the simulated truth. usage: <truth dir> <board dir>..."""
import sys, numpy as np, pandas as pd
CTRL = {"true_expression", "perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising", "original_counts"}
truth = pd.read_csv(f"{sys.argv[1]}/leaderboard_simulated_truth.tsv", sep="\t", index_col=0)
for d in sys.argv[2:]:
  sc = pd.read_csv(f"{d}/scaled_scores.tsv", sep="\t")
  sc = sc[~sc.method.isin(CTRL)]
  for b in ["reconstruction", "spillover"]:
    t = truth[truth["board"] == b]["overall"]
    s = sc[sc.board == b]
    per = s.groupby(["metric", "method"])["scaled"].mean().unstack(0)
    res = {m: round(np.corrcoef(t[per.index].rank(), per[m].rank())[0, 1], 2) for m in per.columns}
    sub = per[["mcv_poisson", "mcv_knn15", "cell_geometry", "marker_leakage", "own_marker_retention"]].mean(axis=1)
    res["no_contrast"] = round(np.corrcoef(t[per.index].rank(), sub.rank())[0, 1], 2)
    print(d.split("/")[-1], b, res)
