# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata>=0.11", "numpy", "scipy", "scikit-learn", "pandas", "zarr>=3", "matplotlib"]
# ///
"""Experimental board: score predictions against the true expression of simulated datasets.

    uv run scripts/run_benchmark/score_simulated_truth.py <run dir>[,<run dir>...] <output dir>
        [--crops <dir>[,<dir>...]] [--only <regex>] [--compare <dir with the held-out boards>]

The STpuppeteer datasets (`stpuppeteer_kidney_leak<L>_seed<s>`, made by
scripts/create_resources/stpuppeteer_leakage_truth.py) are simulations with a known leakage level L
(0 to 40% of each cell's molecules counted in a neighbour) and a known true expression per cell and
gene (`layers['true_mu']` of the crop: the simulation's expected count before the Gamma-Poisson noise
and the leakage). Here the truth is that expression, not the held-out molecules.

The run directories are those of score_boards.py (`temp/test_benchmark/<dataset>/solution.anndata.zarr`
and the predictions in `work/`). The truth is read from the crops
(`<crops>/<dataset>/dataset.spatialdata.zarr` or `dataset.h5ad`; by default
`<run dir>/resources_test/common/cropped` and this repository's), and matched by the cell and gene
names, so it also covers the 500-cell crops of N_OBS_LIMIT and the `_spillover<N>` variants.

Every profile (a prediction or the truth) is normalised to the same depth per cell (the mean training
depth) and log1p-transformed. Four distances to the truth (lower is better):
  * cell correlation: 1 minus the mean over cells of the Pearson correlation across genes;
  * gene correlation: 1 minus the mean over genes of the Pearson correlation across cells;
  * log RMSE: root mean squared difference of the log-normalised profiles;
  * misplaced share: half the L1 distance between a cell's predicted and true gene proportions, the
    share of its expression in the wrong genes (leakage adds neighbours' genes), averaged over cells.
Each is scaled per dataset as on the other boards: shuffled 0, no denoising 0.5, the truth 1.

Outputs: raw_scores.tsv, scaled_scores.tsv, leaderboard_simulated_truth.tsv (per method: overall and
per metric, per board), by_leakage.tsv (overall score per method and leakage level), by_leakage_raw.tsv (the
raw distances per method and leakage level),
rank_comparison.tsv (ranks here and on the held-out boards of --compare, default results/latest),
and leaderboard_simulated_truth.png.
"""

import argparse
import glob
import os
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "utils"))
from spatial_mcv import check_prediction, to_dense  # noqa: E402

parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
parser.add_argument("run_dirs", help="run directories, comma-separated")
parser.add_argument("out_dir")
parser.add_argument("--crops", default=None, help="directories with the crops, comma-separated")
parser.add_argument("--only", default=r"stpuppeteer_.*", help="datasets matching this regex (default stpuppeteer_.*)")
parser.add_argument("--compare", default=str(ROOT / "results" / "latest"),
                    help="directory with leaderboard_reconstruction.tsv and leaderboard_spillover.tsv")
args = parser.parse_args()
run_dirs, out_dir = [Path(p) for p in args.run_dirs.split(",")], Path(args.out_dir)
out_dir.mkdir(parents=True, exist_ok=True)
crop_dirs = [Path(p) for p in args.crops.split(",")] if args.crops else \
  [d / "resources_test" / "common" / "cropped" for d in run_dirs] + [ROOT / "resources_test" / "common" / "cropped"]
only = re.compile(args.only)
METRICS = ["cell_corr", "gene_corr", "log_rmse", "misplaced_share"]
LABEL = {"cell_corr": "Cell correlation", "gene_corr": "Gene correlation", "log_rmse": "Log RMSE",
         "misplaced_share": "Misplaced share"}
CONTROLS = ["true_expression", "perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising"]


def predictions(dataset):
  """As in score_boards.py: per method (or paramset), the newest prediction."""
  found = {}
  for run_dir in run_dirs:
    for path in glob.glob(str(run_dir / "work" / "*" / "*" / dataset / "*" / "*.output.zarr")):
      method, paramset = path.split("/")[-2], os.path.basename(path).split(".")[0]
      name = method if paramset == "default" else paramset
      if name not in found or os.path.getmtime(path) > os.path.getmtime(found[name]):
        found[name] = path
  return found


def read_truth(base):
  """`true_mu` of the crop of dataset `base`, as a data frame (cells x genes)."""
  for d in crop_dirs:
    for name in ["dataset.spatialdata.zarr/tables/table", "dataset.h5ad"]:
      path = d / base / name
      if path.exists():
        crop = ad.read_h5ad(path) if name.endswith(".h5ad") else ad.read_zarr(path)
        if "true_mu" in crop.layers:
          return pd.DataFrame(to_dense(crop.layers["true_mu"]), index=crop.obs_names, columns=crop.var_names)
  return None


def log_norm(x, depth):
  p = x / np.maximum(x.sum(axis=1, keepdims=True), 1e-12)
  return p, np.log1p(p * depth)


def row_corr(a, b):
  a, b = a - a.mean(axis=1, keepdims=True), b - b.mean(axis=1, keepdims=True)
  den = np.sqrt((a ** 2).sum(axis=1) * (b ** 2).sum(axis=1))
  return np.where(den > 0, (a * b).sum(axis=1) / np.where(den > 0, den, 1), 0.0)


rows = []
data_dir = {}
for run_dir in run_dirs:
  base = run_dir / "temp" / "test_benchmark"
  for d in sorted(os.listdir(base)) if base.exists() else []:
    if (base / d / "solution.anndata.zarr").exists() and only.fullmatch(d):
      data_dir.setdefault(d, base / d)
for dataset, ddir in sorted(data_dir.items()):
  base_id = re.sub(r"_spillover\d+$", "", dataset)
  truth = read_truth(base_id)
  if truth is None:
    print(dataset, "no crop with layers['true_mu'] found; skipped", flush=True)
    continue
  sol = ad.read_zarr(ddir / "solution.anndata.zarr")
  missing = set(sol.obs_names) - set(truth.index) or set(sol.var_names) - set(truth.columns)
  if missing:
    print(dataset, f"{len(missing)} cells or genes of the solution not in the crop; skipped", flush=True)
    continue
  t = truth.loc[sol.obs_names, sol.var_names].to_numpy()
  train = to_dense(sol.layers["train_counts"])
  depth = train.sum(axis=1).mean()
  pt, lt = log_norm(t, depth)
  gene_ok = lt.std(axis=0) > 0
  m = re.search(r"leak(\d+)", base_id)
  leakage = int(m.group(1)) / 100 if m else np.nan
  preds = {}
  for name, path in predictions(dataset).items():
    try:
      preds[name] = np.clip(check_prediction(sol, ad.read_zarr(path)), 0, None)
    except Exception as e:  # noqa: BLE001
      print(dataset, name, "skipped:", e, flush=True)
  if "no_denoising" not in preds or "shuffled_denoising" not in preds:
    print(dataset, "lacks controls; skipped", flush=True)
    continue
  preds["true_expression"] = t * (train.sum() / t.sum())
  for name, x in preds.items():
    px, lx = log_norm(x, depth)
    rows.append({
      "dataset": dataset, "board": "spillover" if dataset != base_id else "reconstruction", "leakage": leakage,
      "method": name,
      "cell_corr": 1 - float(row_corr(lx, lt).mean()),
      "gene_corr": 1 - float(row_corr(lx[:, gene_ok].T, lt[:, gene_ok].T).mean()),
      "log_rmse": float(np.sqrt(np.mean((lx - lt) ** 2))),
      "misplaced_share": float(0.5 * np.abs(px - pt).sum(axis=1).mean()),
    })
  print(dataset, "scored", len(preds), "predictions", flush=True)

if not rows:
  sys.exit("no dataset scored")
raw = pd.DataFrame(rows)
raw.round(6).to_csv(out_dir / "raw_scores.tsv", sep="\t", index=False)

# scaled as on the other boards: shuffled 0, no denoising 0.5, the truth (distance 0) 1
scaled = []
for (dataset, board, leakage), g in raw.groupby(["dataset", "board", "leakage"], dropna=False):
  g = g.set_index("method")
  for metric in METRICS:
    d = g[metric].clip(lower=0)
    d_nd, d_sh = d["no_denoising"], d["shuffled_denoising"]
    if not d_sh > 0:
      continue
    d_nd = max(d_nd, 0.05 * d_sh)
    sc = np.where(d <= d_nd, 1 - 0.5 * d / d_nd, 0.5 * (1 - (d - d_nd) / max(d_sh - d_nd, 1e-12)))
    for meth, v in zip(d.index, np.clip(sc, 0, 1)):
      scaled.append({"dataset": dataset, "board": board, "leakage": leakage, "method": meth, "metric": metric,
                     "scaled": float(v)})
scaled = pd.DataFrame(scaled)
scaled.round(6).to_csv(out_dir / "scaled_scores.tsv", sep="\t", index=False)

per_ds = scaled.groupby(["dataset", "board", "leakage", "method"])["scaled"].mean().rename("overall").reset_index()
board_tables = []
for board, s in scaled.groupby("board"):
  tab = s.groupby(["method", "metric"])["scaled"].mean().unstack()[[m for m in METRICS if m in set(s.metric)]]
  tab.insert(0, "overall", tab.mean(axis=1))
  tab.insert(0, "board", board)
  board_tables.append(tab.sort_values("overall", ascending=False))
board_table = pd.concat(board_tables)
board_table.round(4).to_csv(out_dir / "leaderboard_simulated_truth.tsv", sep="\t")
by_leak = per_ds.pivot_table(index="method", columns=["board", "leakage"], values="overall")
by_leak.round(4).to_csv(out_dir / "by_leakage.tsv", sep="\t")
# the raw distances too: the scaled scores fix no denoising at 0.5 on every dataset, so they hide how far
# the data themselves move from the truth as the leakage grows
raw.pivot_table(index="method", columns=["board", "leakage"], values=METRICS).round(4).to_csv(
  out_dir / "by_leakage_raw.tsv", sep="\t")
print(board_table.round(3).to_string())
print(by_leak.round(3).to_string())

# ranks against the held-out boards
cmp_rows = []
for board in ["reconstruction", "spillover"]:
  path = Path(args.compare) / f"leaderboard_{board}.tsv"
  here = board_table[board_table["board"] == board]
  if not path.exists() or here.empty:
    continue
  held = pd.read_csv(path, sep="\t", index_col=0)["overall"]
  common = [m for m in here.index if m in held.index and m not in CONTROLS]
  if len(common) < 3:
    continue
  r_truth = here.loc[common, "overall"].rank(ascending=False)
  r_held = held.loc[common].rank(ascending=False)
  rho = float(np.corrcoef(r_truth, r_held)[0, 1])
  print(f"{board}: Spearman correlation of the method ranks, true expression vs held-out board: {rho:.2f} "
        f"({len(common)} methods)")
  for meth in common:
    cmp_rows.append({"board": board, "method": meth, "rank_simulated_truth": r_truth[meth],
                     "rank_heldout_board": r_held[meth], "spearman_all_methods": rho})
if cmp_rows:
  pd.DataFrame(cmp_rows).sort_values(["board", "rank_simulated_truth"]).to_csv(
    out_dir / "rank_comparison.tsv", sep="\t", index=False)

# figure: overall score per method and leakage level, one panel per board
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

boards = [b for b in ["reconstruction", "spillover"] if b in set(per_ds.board)]
first = board_table[board_table.board == boards[0]]
order = [m for m in first.index if m not in CONTROLS] + [c for c in CONTROLS if c in first.index]
levels = sorted(per_ds.leakage.dropna().unique())
cmap = plt.get_cmap("Purples")
fig, axes = plt.subplots(1, len(boards), figsize=(1.6 + 0.62 * (len(levels) + 1) * len(boards) + 1.2 * len(boards),
                                                  1.4 + 0.27 * len(order)), squeeze=False)
for ax, board in zip(axes[0], boards):
  tab = by_leak[board] if board in by_leak.columns.get_level_values(0) else None
  overall = board_table[board_table.board == board]["overall"]
  for i, meth in enumerate(order):
    vals = [tab.loc[meth, lv] if tab is not None and meth in tab.index and lv in tab.columns else np.nan
            for lv in levels] + [overall.get(meth, np.nan)]
    for j, v in enumerate(vals):
      if np.isnan(v):
        continue
      ax.add_patch(plt.Rectangle((j - 0.45, i - 0.42), 0.9, 0.84, color=cmap(0.15 + 0.8 * v), lw=0))
      ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7, color="white" if v > 0.6 else "#222222")
  ax.set_xlim(-0.5, len(levels) + 0.5)
  ax.set_ylim(len(order) - 0.5, -0.5)
  ax.set_xticks(range(len(levels) + 1), [f"{lv:.0%}" for lv in levels] + ["mean"], fontsize=8)
  ax.set_yticks(range(len(order)), [m.replace("_", " ") for m in order], fontsize=8)
  ax.tick_params(length=0)
  for sp_ in ax.spines.values():
    sp_.set_visible(False)
  ax.set_xlabel("simulated leakage", fontsize=8)
  ax.set_title(board + (" (+20% spillover)" if board == "spillover" else ""), fontsize=9)
  if ax is not axes[0][0]:
    ax.set_yticklabels([])
fig.suptitle("Score against the true expression (STpuppeteer kidney simulations)", fontsize=10, x=0.02, ha="left")
fig.text(0.02, 0.005, "Mean of 4 metrics (cell and gene correlation, log RMSE, misplaced share) on log-normalised "
         "profiles. Scaled per dataset: shuffled 0, no denoising 0.5, true expression 1.", fontsize=6.5,
         color="#555555")
fig.tight_layout(rect=(0, 0.03, 1, 0.96))
fig.savefig(out_dir / "leaderboard_simulated_truth.png", dpi=200)
print("written to", out_dir)
