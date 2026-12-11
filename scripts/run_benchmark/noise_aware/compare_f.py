# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata>=0.11", "zarr>=3", "numpy", "scipy", "pandas", "scikit-learn"]
# ///
"""Compare noise-aware boards across f. usage: compare_f.py <prefix> <out tsv prefix>  (reads <prefix>{0,0.25,0.5,1}/)"""
import sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
pre, outp = sys.argv[1], sys.argv[2]
FS = ["0", "0.25", "0.5", "1"]
METRICS = ["mcv_poisson", "mcv_knn15", "spatial_contrast", "within_type_contrast", "marker_leakage", "own_marker_retention", "cell_geometry"]
CTRL = {"perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising", "original_counts"}
ctrl_rows, means = [], {}
for f in FS:
  raw = pd.read_csv(f"{pre}{f}/raw_scores.tsv", sep="\t")
  sc = pd.read_csv(f"{pre}{f}/scaled_scores.tsv", sep="\t")
  for (d, b), g in raw.groupby(["dataset", "board"]):
    g = g.set_index("method")
    for m in METRICS:
      if m not in g or g[m].isna().all():
        continue
      ideal = g.loc["perfect_denoising", m] if m.startswith("mcv") else 0
      dist = g[m] - ideal
      ok = dist["perfect_denoising"] <= dist["no_denoising"] < dist["shuffled_denoising"]
      ctrl_rows.append(dict(f=f, dataset=d, board=b, metric=m, order_ok=bool(ok),
                            heldout_r=g.loc["perfect_denoising", m + "_r"] if m + "_r" in g else np.nan,
                            nodenoise_r=g.loc["no_denoising", m + "_r"] if m + "_r" in g else np.nan))
  per = sc.groupby(["board", "method", "dataset"])["scaled"].mean().groupby(["board", "method"]).mean()
  means[f] = per
ctrl = pd.DataFrame(ctrl_rows); ctrl.to_csv(outp + "_controls.tsv", sep="\t", index=False)
print("control order violations per f:"); print(ctrl.groupby("f")["order_ok"].apply(lambda s: f"{(~s).sum()} of {len(s)}"))
print("held-out r (before clipping), max per f and metric:")
print(ctrl.dropna(subset=["heldout_r"]).groupby(["f", "metric"])["heldout_r"].agg(["median", "max"]).round(3))
if (~ctrl.order_ok).any():
  print(ctrl[~ctrl.order_ok].groupby(["f", "metric"]).size())
M = pd.DataFrame(means); M.to_csv(outp + "_means.tsv", sep="\t")
for b in M.index.get_level_values(0).unique():
  mm = M.loc[b]; mm = mm[~mm.index.isin(CTRL)]
  print(f"\n{b}: Spearman of method ranks vs f=0:", {f: round(spearmanr(mm["0"], mm[f])[0], 3) for f in FS})
  shift = (mm["1"] - mm["0"]).sort_values()
  rk = mm.rank(ascending=False)
  out = pd.DataFrame({"score_f0": mm["0"], "score_f1": mm["1"], "shift": mm["1"] - mm["0"], "rank_f0": rk["0"], "rank_f1": rk["1"]}).sort_values("shift")
  print(out.round(3).to_string())
