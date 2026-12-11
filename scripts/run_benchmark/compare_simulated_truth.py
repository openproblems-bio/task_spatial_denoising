# /// script
# requires-python = ">=3.10"
# dependencies = ["pandas", "scipy", "pyyaml"]
# ///
"""Rank comparison, metric by metric: the simulated-truth boards against the held-out boards.

    uv run scripts/run_benchmark/compare_simulated_truth.py <truth dir> <held-out dir> <main dir> <out.tsv>

<truth dir>: score_boards.py --truth true_mu on the simulations; <held-out dir>: score_boards.py
(default truth) on the same simulations; <main dir>: the main boards (e.g. results/latest). For each
board and metric (and overall): the Spearman correlation over the methods (controls left out) of the
methods' mean scaled scores against the truth and against the held-out counts, on the same
simulations and on the main boards' real datasets.

With `<by_group.tsv>` as a fifth argument, also per group of simulations (each simulator, each base assay,
each simulator and base assay; from the dataset ids and crop_datasets.yaml, via the `scaled_scores.tsv`
of both dirs): the Spearman correlation of the methods' overall scores against the truth and against the
held-out counts on the same group, and of the group's truth ranking with the truth ranking of all
simulations and with the main boards' overall ranking.
"""
import re
import sys
from pathlib import Path

import pandas as pd
import yaml
from scipy.stats import spearmanr

truth_dir, held_dir, main_dir, out = sys.argv[1:5]
CONTROLS = {"true_expression", "perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising",
            "original_counts", "replicate_target"}
rows = []
for board in ["reconstruction", "spillover"]:
  t, h, m = (pd.read_csv(f"{d}/leaderboard_{board}.tsv", sep="\t", index_col=0) for d in (truth_dir, held_dir, main_dir))
  methods = [x for x in t.index if x not in CONTROLS]
  for metric in ["overall"] + [c for c in t.columns if not c.startswith("assay") and c not in ("overall",)
                               and not c.endswith("_sd_seeds") and not c.startswith("mean_")]:
    row = {"board": board, "metric": metric}
    for name, other in [("simulations_heldout", h), ("main_boards_real_data", m)]:
      common = [x for x in methods if x in other.index and metric in other.columns
                and pd.notna(t.loc[x, metric]) and pd.notna(other.loc[x, metric])]
      row[f"spearman_vs_{name}"] = spearmanr(t.loc[common, metric], other.loc[common, metric])[0] if len(common) >= 3 else float("nan")
      row[f"n_methods_{name}"] = len(common)
    rows.append(row)
res = pd.DataFrame(rows)
res.round(3).to_csv(out, sep="\t", index=False)
print(res.round(2).to_string(index=False))

if len(sys.argv) > 5:
  ROOT = Path(__file__).resolve().parents[2]
  assay = {d["id"]: d.get("assay", "") for d in
           yaml.safe_load((ROOT / "scripts" / "create_test_resources" / "crop_datasets.yaml").read_text())["datasets"]}
  sims = {"stpuppeteer": "STpuppeteer", "scdesign3": "scDesign3"}

  def groups(dataset):
    base = re.sub(r"_spillover\d+$", "", dataset)
    sim = sims.get(base.split("_")[0], "other")
    a = assay.get(base, "other")
    return [f"simulator: {sim}", f"assay: {a}", f"simulator and assay: {sim}, {a}"]

  def overall(scores):  # per method: the mean over metrics of the mean over datasets
    return scores.groupby(["method", "metric"])["scaled"].mean().groupby("method").mean()

  st = pd.read_csv(f"{truth_dir}/scaled_scores.tsv", sep="\t")
  sh = pd.read_csv(f"{held_dir}/scaled_scores.tsv", sep="\t")
  rows = []
  for board in ["reconstruction", "spillover"]:
    t, h = st[st["board"] == board], sh[sh["board"] == board]
    m = pd.read_csv(f"{main_dir}/leaderboard_{board}.tsv", sep="\t", index_col=0)["overall"]
    t_all = overall(t)
    labels = sorted({g for d in t["dataset"].unique() for g in groups(d)})
    for g in labels:
      ds = [d for d in t["dataset"].unique() if g in groups(d)]
      tg, hg = overall(t[t["dataset"].isin(ds)]), overall(h[h["dataset"].isin(ds)])
      meth = [x for x in tg.index if x not in CONTROLS]
      row = {"board": board, "group": g, "n_datasets": len(ds)}
      for name, other in [("simulations_heldout", hg), ("truth_all_simulations", t_all), ("main_boards_real_data", m)]:
        common = [x for x in meth if x in other.index and pd.notna(tg[x]) and pd.notna(other[x])]
        row[f"spearman_vs_{name}"] = spearmanr(tg[common], other[common])[0] if len(common) >= 3 else float("nan")
      row["n_methods"] = len(meth)
      row["top3_truth"] = ", ".join(tg[meth].sort_values(ascending=False).index[:3])
      rows.append(row)
  res = pd.DataFrame(rows)
  res.round(3).to_csv(sys.argv[5], sep="\t", index=False)
  print(res.round(2).to_string(index=False))
