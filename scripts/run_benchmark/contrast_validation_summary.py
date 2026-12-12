# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "pandas"]
# ///
"""Summarise contrast_validation.py's raw scores: validation (a)-(d) of docs/contrast_metrics.md.

    uv run scripts/run_benchmark/contrast_validation_summary.py <sims raw_scores.tsv> <real raw_scores.tsv>
        <scaled_scores.tsv of the boards> <output dir>
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sims, real = pd.read_csv(sys.argv[1], sep="\t"), pd.read_csv(sys.argv[2], sep="\t")
boards = pd.read_csv(sys.argv[3], sep="\t")
out = Path(sys.argv[4])
out.mkdir(parents=True, exist_ok=True)
CONTROLS = {"perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising", "true_expression",
            "original_counts"}
# metric: (held-out column, true-expression column)
METRICS = {
  "spatial_contrast (current)": ("spatial_contrast_current", "true:spatial_contrast_xsplit"),
  "spatial_contrast_xsplit": ("spatial_contrast_xsplit", "true:spatial_contrast_xsplit"),
  "spatial_contrast_slope": ("spatial_contrast_slope", "true:spatial_contrast_slope"),
  "spatial_contrast_nmse": ("spatial_contrast_nmse", "true:spatial_contrast_nmse"),
  "within_type_contrast (current)": ("within_type_contrast_current", "true:within_type_contrast_xsplit"),
  "within_type_contrast_xsplit": ("within_type_contrast_xsplit", "true:within_type_contrast_xsplit"),
  "within_type_contrast_slope": ("within_type_contrast_slope", "true:within_type_contrast_slope"),
  "within_type_contrast_nmse": ("within_type_contrast_nmse", "true:within_type_contrast_nmse"),
  "spatial_spectrum": ("spatial_spectrum", "true:spatial_spectrum"),
  "spatial_spectrum_high": ("spatial_spectrum_high", "true:spatial_spectrum_high"),
  "spectrum_slope": ("spectrum_slope", "true:spectrum_slope"),
  "spectrum_slope_high": ("spectrum_slope_high", "true:spectrum_slope_high"),
}


def scale(raw, col):
  """As score_boards.py: shuffled 0, no denoising 0.5, distance 0 is 1, piecewise linear."""
  res = []
  for (ds, board), g in raw.groupby(["dataset", "board"]):
    g = g.set_index("method")
    if col not in g or g[col].isna().all():
      continue
    d = g[col].clip(lower=0)
    d_nd, d_sh = d.get("no_denoising"), d.get("shuffled_denoising")
    if d_nd is None or d_sh is None or not d_sh > 0:
      continue
    d_nd = max(d_nd, 0.05 * d_sh)
    sc = np.where(d <= d_nd, 1 - 0.5 * d / d_nd, 0.5 * (1 - (d - d_nd) / max(d_sh - d_nd, 1e-12)))
    for m, v in zip(d.index, np.clip(sc, 0, 1)):
      res.append({"dataset": ds, "board": board, "method": m, "scaled": float(v)})
  return pd.DataFrame(res)


lines = []
# (a) tracks the truth: per simulated dataset, Spearman over the real methods of the held-out
# version against the true-expression version; mean (and min) over datasets
a_rows = []
for name, (h, t) in METRICS.items():
  rhos, rhos_all = [], []
  for ds, g in sims.groupby("dataset"):
    gm = g[~g["method"].isin(CONTROLS)].dropna(subset=[h, t])
    if len(gm) > 3:
      rhos.append(spearmanr(gm[h], gm[t]).statistic)
    ga = g[g["method"] != "true_expression"].dropna(subset=[h, t])
    rhos_all.append(spearmanr(ga[h], ga[t]).statistic)
  # also the ranking of methods on the board (mean scaled score over the simulations)
  sh, st = scale(sims, h), scale(sims, t)
  mh = sh[~sh.method.isin(CONTROLS)].groupby("method")["scaled"].mean()
  mt = st[~st.method.isin(CONTROLS)].groupby("method")["scaled"].mean()
  both = pd.concat([mh, mt], axis=1, keys=["h", "t"]).dropna()
  a_rows.append({"metric": name, "datasets": len(rhos), "spearman_per_dataset_mean": np.nanmean(rhos),
                 "spearman_per_dataset_median": np.nanmedian(rhos), "spearman_per_dataset_min": np.nanmin(rhos),
                 "spearman_incl_controls_mean": np.nanmean(rhos_all),
                 "spearman_of_mean_scaled": spearmanr(both["h"], both["t"]).statistic})
a = pd.DataFrame(a_rows)
a.round(3).to_csv(out / "a_tracks_truth.tsv", sep="\t", index=False)

# (b) controls, (c) real methods, (d) stability on the real datasets (and the simulations)
b_rows = []
for label, raw in [("real", real), ("simulations", sims)]:
  for name, (h, _) in METRICS.items():
    p = raw.pivot_table(index=["dataset", "board"], columns="method", values=h)
    ok = p[["shuffled_denoising", "no_denoising", "perfect_denoising"]].dropna()
    sc = scale(raw, h)
    real_m = sc[~sc.method.isin(CONTROLS)]
    per_m = real_m.groupby("method")["scaled"].mean()
    b_rows.append({
      "data": label, "metric": name, "datasets": len(ok),
      "shuffled_worse_than_no_denoising": float((ok["shuffled_denoising"] > ok["no_denoising"]).mean()),
      "held_out_better_than_no_denoising": float((ok["perfect_denoising"] < ok["no_denoising"]).mean()),
      "held_out_scaled_mean": float(sc[sc.method == "perfect_denoising"]["scaled"].mean()),
      "true_expression_scaled_mean": float(sc[sc.method == "true_expression"]["scaled"].mean()) if label == "simulations" else np.nan,
      "methods_mean_above_0.6": int((per_m > 0.6).sum()), "methods": len(per_m),
      "best_method": per_m.idxmax(), "best_mean_scaled": float(per_m.max()),
      "sd_of_method_means": float(per_m.std()),
      "undefined_share": float(raw[h].isna().mean()),
    })
b = pd.DataFrame(b_rows)
b.round(3).to_csv(out / "bcd_controls.tsv", sep="\t", index=False)

# (d) denominators
d_rows = []
for label, raw in [("real", real), ("simulations", sims)]:
  per_ds = raw.groupby(["dataset", "board"]).first()
  for g in ["spatial_contrast", "within_type_contrast"]:
    for kind, col in [("current: sum T^2 - noise", f"{g}_current_truevar"), ("cross-split: sum C T", f"{g}_crosssplit_truesq")]:
      if col in per_ds:
        v = per_ds[col]
        d_rows.append({"data": label, "contrast": g, "denominator": kind, "datasets": int(v.notna().sum()),
                       "nonpositive": int((v <= 0).sum())})
    for col, kind in [(f"{g}_current_r", "current r"), (f"{g}_xr", "cross-split r")]:
      hr = raw.loc[raw.method == "perfect_denoising", col]
      d_rows.append({"data": label, "contrast": g, "denominator": f"held-out counts' {kind}: median",
                     "datasets": int(hr.notna().sum()), "nonpositive": float(hr.median())})
  d_rows.append({"data": label, "contrast": "spectrum", "denominator": "bands with true power <= 0",
                 "datasets": int(per_ds["n_nonpositive_bands"].notna().sum()),
                 "nonpositive": int(per_ds["n_nonpositive_bands"].sum())})
pd.DataFrame(d_rows).to_csv(out / "d_denominators.tsv", sep="\t", index=False)

# redundancy of the spectrum with cell_geometry (and of the new contrasts with the current ones), over
# datasets and methods, on the scaled scores
geo = boards[boards.metric == "cell_geometry"].set_index(["dataset", "board", "method"])["scaled"]
r_rows = []
for name in ["spatial_spectrum", "spatial_spectrum_high", "spectrum_slope", "spectrum_slope_high", "spatial_contrast_xsplit", "spatial_contrast_slope",
             "within_type_contrast_xsplit", "within_type_contrast_slope", "spatial_contrast_nmse", "within_type_contrast_nmse"]:
  sc = scale(real, METRICS[name][0]).set_index(["dataset", "board", "method"])["scaled"]
  j = pd.concat([sc, geo], axis=1, keys=["x", "geo"]).dropna()
  j = j[~j.index.get_level_values("method").isin(CONTROLS)]
  cur = scale(real, METRICS["spatial_contrast (current)" if name.startswith("spatial") else "within_type_contrast (current)"][0])
  jc = pd.concat([sc, cur.set_index(["dataset", "board", "method"])["scaled"]], axis=1, keys=["x", "c"]).dropna()
  jc = jc[~jc.index.get_level_values("method").isin(CONTROLS)]
  r_rows.append({"metric": name, "pairs": len(j), "pearson_with_cell_geometry": j["x"].corr(j["geo"]),
                 "spearman_with_cell_geometry": j["x"].corr(j["geo"], method="spearman"),
                 "pearson_with_current_contrast": jc["x"].corr(jc["c"])})
pd.DataFrame(r_rows).round(3).to_csv(out / "redundancy.tsv", sep="\t", index=False)

# the method table: mean scaled score of each method on the real datasets, per metric
tab = {}
for name, (h, _) in METRICS.items():
  tab[name] = scale(real, h).groupby("method")["scaled"].mean()
pd.DataFrame(tab).sort_values("spatial_contrast_slope", ascending=False).round(3).to_csv(out / "methods_real.tsv", sep="\t")
tab = {}
for name, (h, t) in METRICS.items():
  tab[name + " (held-out)"] = scale(sims, h).groupby("method")["scaled"].mean()
  tab[name + " (true)"] = scale(sims, t).groupby("method")["scaled"].mean()
pd.DataFrame(tab).round(3).to_csv(out / "methods_sims.tsv", sep="\t")

pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
for f in ["a_tracks_truth", "bcd_controls", "d_denominators", "redundancy"]:
  print(f"== {f}")
  print(pd.read_csv(out / f"{f}.tsv", sep="\t").to_string(index=False))
