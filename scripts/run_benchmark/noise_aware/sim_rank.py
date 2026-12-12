# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata>=0.11", "zarr>=3", "numpy", "scipy", "pandas", "scikit-learn"]
# ///
"""Spearman of method ranks: simulated-truth board vs a held-out board. usage: sim_rank.py <truth dir> <heldout dir>..."""
import sys, numpy as np, pandas as pd
CTRL = {"true_expression", "perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising", "original_counts", "replicate_target"}
truth = pd.read_csv(f"{sys.argv[1]}/leaderboard_simulated_truth.tsv", sep="\t", index_col=0)
for d in sys.argv[2:]:
  out = [d.rstrip("/").split("/")[-1]]
  for b in ["reconstruction", "spillover"]:
    t = truth[truth["board"] == b]["overall"]
    h = pd.read_csv(f"{d}/leaderboard_{b}.tsv", sep="\t", index_col=0)["overall"]
    common = [m for m in t.index if m in h.index and m not in CTRL]
    rho = np.corrcoef(t[common].rank(ascending=False), h[common].rank(ascending=False))[0, 1]
    out.append(f"{b} {rho:.3f} (n={len(common)})")
  print("  ".join(out))
