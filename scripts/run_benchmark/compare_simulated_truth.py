# /// script
# requires-python = ">=3.10"
# dependencies = ["pandas", "scipy"]
# ///
"""Rank comparison, metric by metric: the simulated-truth boards against the held-out boards.

    uv run scripts/run_benchmark/compare_simulated_truth.py <truth dir> <held-out dir> <main dir> <out.tsv>

<truth dir>: score_boards.py --truth true_mu on the simulations; <held-out dir>: score_boards.py
(default truth) on the same simulations; <main dir>: the main boards (e.g. results/latest). For each
board and metric (and overall): the Spearman correlation over the methods (controls left out) of the
methods' mean scaled scores against the truth and against the held-out counts, on the same
simulations and on the main boards' real datasets.
"""
import sys

import pandas as pd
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
