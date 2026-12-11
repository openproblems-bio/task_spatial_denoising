# /// script
# requires-python = ">=3.10"
# dependencies = ["pandas", "scipy"]
# ///
"""Check the background-aware MCV and compare it with the ordinary MCV on the same datasets.

    uv run scripts/run_benchmark/compare_background_mcv.py <dir of score_boards.py --subset negcontrol>

Reads raw_scores_negcontrol.tsv (which has both the ordinary and the background-aware MCV columns).
Controls, per dataset and board: the distance to the ideal (the held-out counts' own loss) must be
ordered held-out (0) < no denoising < shuffled. Then each method's scaled score (the board's scaling:
shuffled 0, no denoising 0.5, ideal 1) with the ordinary and with the background-aware MCV, averaged
over the datasets, its rank by each, and the Spearman correlation of the per-dataset scores.
Writes background_mcv_controls.tsv and background_mcv_ranks.tsv to the same dir.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

d = Path(sys.argv[1])
raw = pd.read_csv(d / "raw_scores_negcontrol.tsv", sep="\t")
PAIRS = [("mcv_poisson", "mcv_background"), ("mcv_knn15", "mcv_background_knn15")]
CONTROLS = {"perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising", "original_counts"}


def scale(g, m):
  """As score_boards.py: the distance to the ideal, piecewise linear between shuffled, no denoising and ideal."""
  dist = (g[m] - g.loc["perfect_denoising", m]).clip(lower=0)
  d_nd, d_sh = dist["no_denoising"], dist["shuffled_denoising"]
  d_nd = max(d_nd, 0.05 * d_sh)
  near = 1 - 0.5 * dist / d_nd
  far = 0.5 * (1 - (dist - d_nd) / max(d_sh - d_nd, 1e-12))
  return pd.Series(np.where(dist <= d_nd, near, far), index=dist.index).clip(0, 1), dist


controls, scores = [], []
for (dataset, board), g in raw.groupby(["dataset", "board"]):
  g = g.set_index("method")
  for old, new in PAIRS:
    for m in (old, new):
      sc, dist = scale(g, m)
      controls.append({"dataset": dataset, "board": board, "metric": m, "d_no_denoising": dist["no_denoising"],
                       "d_shuffled": dist["shuffled_denoising"],
                       "ok": bool(0 < dist["no_denoising"] < dist["shuffled_denoising"])})
      for meth, v in sc.items():
        scores.append({"dataset": dataset, "board": board, "method": meth, "metric": m, "scaled": v})
controls, scores = pd.DataFrame(controls), pd.DataFrame(scores)
controls.to_csv(d / "background_mcv_controls.tsv", sep="\t", index=False)
print("controls held (held-out < no denoising < shuffled):")
print(controls.groupby(["board", "metric"])["ok"].agg(["sum", "count"]).to_string(), "\n")

out = []
for board, s in scores.groupby("board"):
  wide = s.pivot_table(index=["dataset", "method"], columns="metric", values="scaled").reset_index()
  for old, new in PAIRS:
    per = wide.groupby("method")[[old, new]].mean()
    methods = per.drop(index=[m for m in per.index if m in CONTROLS])
    r_old, r_new = methods[old].rank(ascending=False), methods[new].rank(ascending=False)
    rho_ds = [spearmanr(g[old], g[new]).statistic for _, g in wide[~wide["method"].isin(CONTROLS)].groupby("dataset")]
    print(f"{board}, {old} -> {new}: Spearman of the method means {spearmanr(methods[old], methods[new]).statistic:.3f}, "
          f"per dataset median {np.nanmedian(rho_ds):.3f} (min {np.nanmin(rho_ds):.3f})")
    for meth in per.index:
      out.append({"board": board, "metric": new, "method": meth, "ordinary": per.loc[meth, old], "background": per.loc[meth, new],
                  "change": per.loc[meth, new] - per.loc[meth, old],
                  "rank_ordinary": r_old.get(meth, np.nan), "rank_background": r_new.get(meth, np.nan)})
out = pd.DataFrame(out)
out.to_csv(d / "background_mcv_ranks.tsv", sep="\t", index=False, float_format="%.4f")
for (board, metric), t in out.groupby(["board", "metric"]):
  print(f"\n{board}, {metric} (mean scaled score; rank among methods)")
  print(t.sort_values("background", ascending=False).drop(columns=["board", "metric"]).round(3).to_string(index=False))

# the overall board score (mean of the seven metrics) with the ordinary and with the background-aware MCV
board = pd.read_csv(d / "scaled_scores_negcontrol.tsv", sep="\t")
others = board[~board["metric"].str.startswith("mcv")]
overall = []
for kind, mcv in [("ordinary", ["mcv_poisson", "mcv_knn15"]), ("background", ["mcv_background", "mcv_background_knn15"])]:
  s = pd.concat([others, scores[scores["metric"].isin(mcv)]], ignore_index=True)
  per = s.groupby(["board", "method", "metric"])["scaled"].mean().groupby(["board", "method"]).mean().rename(kind)
  overall.append(per)
overall = pd.concat(overall, axis=1).reset_index()
overall = overall[~overall["method"].isin(CONTROLS)]
overall["rank_ordinary"] = overall.groupby("board")["ordinary"].rank(ascending=False)
overall["rank_background"] = overall.groupby("board")["background"].rank(ascending=False)
overall.to_csv(d / "background_mcv_overall.tsv", sep="\t", index=False, float_format="%.4f")
for b, t in overall.groupby("board"):
  print(f"\n{b}, overall (7 metrics): Spearman {spearmanr(t['ordinary'], t['background']).statistic:.3f}; "
        f"rank changes: {int((t['rank_ordinary'] != t['rank_background']).sum())} of {len(t)} methods")
  print(t.sort_values("background", ascending=False).drop(columns="board").round(3).to_string(index=False))
