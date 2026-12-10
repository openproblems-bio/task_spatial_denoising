# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata>=0.11", "numpy", "scipy", "scikit-learn", "pandas", "zarr>=3", "matplotlib", "pyyaml"]
# ///
"""Score a benchmark run on two leaderboards, each with its own ground truth.

    uv run scripts/run_benchmark/score_boards.py <run dir>[,<run dir>...] <output dir> [<dataset regex>]

A `<run dir>` is a repository in which `scripts/run_benchmark/run_test_local.sh` ran: the training
and held-out data in `temp/test_benchmark/<dataset>/` and the predictions in the Nextflow `work/`
directory. Several runs (comma-separated) are combined: each dataset's data come from the first run
that has it, and of predictions of the same method, the newest is used.

On both boards, the truth is the held-out molecules, compared cell by cell, as in molecular
cross-validation. The reconstruction board uses the datasets as they are; the spillover board the
datasets with simulated spillover in the training counts (the held-out molecules are unchanged by
it). There, the training counts before the spillover (`layers['train_counts_original']`) are shown
as a reference.

Six metrics, each a distance to its ideal (lower is better):
  * MCV Poisson: Poisson loss of each cell's prediction on its held-out counts, minus that of the
    held-out counts themselves (the ideal).
  * MCV, 15 neighbours: the same as a Poisson deviance after pooling each cell with its 14 nearest
    spatial neighbours.
  * Spatial contrast, within-type contrast: 1 minus the correlation between a cell's difference from
    its 10 nearest neighbours (of any type, or of its own type) and the true difference, on profiles
    normalised to the same depth per cell (so differences in depth between neighbours don't count),
    noise-corrected with the held-out counts, so the true contrast is the ideal (correlation 1).
    The colour shows whether the size of the contrast is above or below the true size.
  * Marker leakage, own-marker retention: for each cell at a cell-type boundary, the squared
    difference between the prediction's share of other types' markers (its amount of the cell's own
    markers) and that of the cell's held-out counts (scaled to the training depth), averaged over
    cells: compared cell by cell, as MCV does. Markers are chosen from the data before any spillover.
Each is scaled per dataset with shuffled profiles at 0, no denoising at 0.5 and the ideal at 1,
piecewise linear in the distance (if no denoising is within 5% of the shuffled distance of the
ideal, that 5% is used instead). The overall score is the mean of the six; an assay's the same over
its datasets. For the marker metrics, the direction (below or above the ideal) is shown by colour.

Experimental: with `HELDOUT_TARGET=replicate`, the truth is instead the replicate-informed held-out
target (docs/replicate_heldout_target.md), made from the replicate prior that `process_dataset
--replicates` stores in the solution; datasets without it are skipped. The target itself
(`replicate_target`) is the ideal, and the held-out counts become a control. Use another output dir.
"""

import glob
import os
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "utils"))
from spatial_mcv import (  # noqa: E402
  check_prediction, local_contrast, poisson_deviance, poisson_nll, replicate_heldout_target, rescale_prediction,
  row_normalize, spatial_knn_graph, to_dense,
)

run_dirs, out_dir = [Path(p) for p in sys.argv[1].split(",")], Path(sys.argv[2])
only = re.compile(sys.argv[3]) if len(sys.argv) > 3 else None  # optional: only datasets matching this
out_dir.mkdir(parents=True, exist_ok=True)
CONTROLS = ["perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising"]
REPLICATE = os.environ.get("HELDOUT_TARGET", "counts") == "replicate"  # experimental replicate-informed target
IDEAL = "replicate_target" if REPLICATE else "perfect_denoising"
if REPLICATE:
  CONTROLS = ["replicate_target"] + CONTROLS
METRICS = ["mcv_poisson", "mcv_knn15", "spatial_contrast", "within_type_contrast", "marker_leakage", "own_marker_retention"]
TWO_SIDED = {"spatial_contrast", "within_type_contrast", "marker_leakage", "own_marker_retention"}
import yaml  # noqa: E402

HOSTED = {"mouse_brain_coronal": "Visium", "spatialsimbench_mobnew": "Visium", "mouse_brain_xenium": "Xenium",
          "vannan2025_lung_xenium": "Xenium", "slidetags_human_cortex": "Slide-tags", "whole_brain_atlas_test": "MERFISH"}


for spec in yaml.safe_load((ROOT / "scripts" / "create_test_resources" / "crop_datasets.yaml").read_text())["datasets"]:
  HOSTED.setdefault(spec["id"], spec.get("assay", spec["id"]))


def assay_of(dataset_id):
  dataset_id = re.sub(r"_spillover\d+$", "", dataset_id)
  for prefix in sorted(HOSTED, key=len, reverse=True):
    if dataset_id == prefix or dataset_id.startswith(prefix):
      return HOSTED[prefix]
  return "other"


def predictions(dataset):
  found = {}
  paths = [p for run_dir in run_dirs for p in glob.glob(str(run_dir / "work" / "*" / "*" / dataset / "*" / "*.output.zarr"))]
  for path in paths:
    method, paramset = path.split("/")[-2], os.path.basename(path).split(".")[0]
    name = method if paramset == "default" else paramset
    if name not in found or os.path.getmtime(path) > os.path.getmtime(found[name]):
      found[name] = path
  return found


def contrast_parts(x, avg, keep, w):
  """Depth-normalised contrast of a prediction (rows scaled to the same total)."""
  return local_contrast(x, avg)[:, keep] * np.sqrt(w)


def markers_of(observed, cell_type, k=6, fold=3, min_detect=0.1, min_cells=20, coords=None):
  types = np.unique(cell_type)
  _, idx = NearestNeighbors(n_neighbors=min(k, len(cell_type) - 1) + 1).fit(coords).kneighbors(coords)
  boundary = (cell_type[idx[:, 1:]] != cell_type[:, None]).any(axis=1)
  prop = observed / np.maximum(observed.sum(axis=1, keepdims=True), 1)
  big = [t for t in types if (cell_type == t).sum() >= min_cells]
  mean = {t: prop[cell_type == t].mean(axis=0) for t in big}
  markers = {}
  for t in big:
    others = [mean[u] for u in big if u != t]
    if not others:
      continue
    detected = (observed[cell_type == t] > 0).mean(axis=0)
    m = (detected >= min_detect) & (mean[t] >= fold * np.max(others, axis=0)) & (mean[t] > 0)
    if m.any():
      markers[t] = m
  return boundary, markers


def marker_cells(x, boundary, markers, cell_type):
  """Per boundary cell (of a type with markers): the foreign-marker share and the own-marker amount."""
  all_m = np.any(list(markers.values()), axis=0)
  lib = x.sum(axis=1)
  f = np.full(len(x), np.nan)
  o = np.full(len(x), np.nan)
  for t, m in markers.items():
    cells = boundary & (cell_type == t)
    if cells.any():
      f[cells] = x[cells][:, all_m & ~m].sum(axis=1) / np.where(lib[cells] > 0, lib[cells], np.nan)
      o[cells] = x[cells][:, m].sum(axis=1)
  return f, o


def marker_values(x, boundary, markers, cell_type):
  """Mean foreign-marker share and mean own-marker amount over boundary cells."""
  if len(markers) < 2:
    return np.nan, np.nan
  lib = np.maximum(x.sum(axis=1), 1e-12)
  all_m = np.any(list(markers.values()), axis=0)
  foreign, own = [], []
  for t, m in markers.items():
    cells = boundary & (cell_type == t)
    if cells.any():
      own.append(x[cells][:, m].sum(axis=1))
      foreign.append(x[cells][:, all_m & ~m].sum(axis=1) / lib[cells])
  if not own:
    return np.nan, np.nan
  return float(np.concatenate(foreign).mean()), float(np.concatenate(own).mean())


rows = []
data_dir = {}
for run_dir in run_dirs:
  base = run_dir / "temp" / "test_benchmark"
  for d in sorted(os.listdir(base)) if base.exists() else []:
    if (base / d / "solution.anndata.zarr").exists() and (only is None or only.fullmatch(d)):
      data_dir.setdefault(d, base / d)
for dataset, ddir in sorted(data_dir.items()):
  spill = bool(re.search(r"_spillover\d+$", dataset))
  sol = ad.read_zarr(ddir / "solution.anndata.zarr")
  test = to_dense(sol.layers["counts"])
  counts_test = test
  test_var = test  # the Poisson noise variance of the held-out counts, estimated by themselves
  if REPLICATE:
    if "replicate_mean" not in sol.varm:
      print(dataset, "has no replicate prior; skipped", flush=True)
      continue
    test, test_var, _ = replicate_heldout_target(counts_test, sol.obs["cell_type"], sol.uns["replicate_cell_types"],
                                                 sol.varm["replicate_mean"], sol.varm["replicate_overdispersion"])
  train = to_dense(sol.layers["train_counts"])
  if spill and "train_counts_original" not in sol.layers:
    print(dataset, "has no original training counts; skipped", flush=True)
    continue
  original = to_dense(sol.layers["train_counts_original"]) if spill else train
  train_sum, test_sum = train.sum(), test.sum()
  coords = np.asarray(sol.obsm["spatial"], dtype=float)[:, :2]
  preds = {}
  for name, path in predictions(dataset).items():
    try:
      preds[name] = np.clip(check_prediction(sol, ad.read_zarr(path)), 0, None)
    except Exception as e:  # noqa: BLE001
      print(dataset, name, "skipped:", e, flush=True)
  if REPLICATE:
    preds["replicate_target"] = test * (train.sum() / test.sum())  # at the training depth, as predictions are
  if spill:
    preds["original_counts"] = original  # a reference: the training counts before the spillover
  if "no_denoising" not in preds or "shuffled_denoising" not in preds:
    print(dataset, "lacks controls; skipped", flush=True)
    continue

  # MCV, per cell and pooled over 15 neighbours
  adj15 = spatial_knn_graph(coords, 15, include_self=True)
  agg_test = np.asarray(adj15 @ test)
  # contrast: depth-normalised profiles; the held-out counts scaled by s_i = mean depth / training depth
  lib = np.maximum(train.sum(axis=1), 1)
  s = (lib.mean() / lib)[:, None]
  test_n = test * s
  v = s ** 2 * test_var
  cell_type = np.asarray(sol.obs["cell_type"].astype(str)) if "cell_type" in sol.obs else None
  graphs = {"spatial_contrast": row_normalize(spatial_knn_graph(coords, 10, include_self=False))}
  if cell_type is not None:
    _, idx = NearestNeighbors(n_neighbors=min(31, len(coords))).fit(coords).kneighbors(coords)
    rr, cc = [], []
    for i in range(len(coords)):
      same = [j for j in idx[i, 1:] if cell_type[j] == cell_type[i]][:10]
      rr += [i] * len(same)
      cc += same
    adj = sp.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(coords), len(coords)))
    has = np.asarray(adj.sum(axis=1)).ravel() > 0
    graphs["within_type_contrast"] = (row_normalize(adj), has)
  contrast_ref = {}
  for key, g in graphs.items():
    avg, rows_ok = (g, np.ones(len(coords), bool)) if key == "spatial_contrast" else g
    gm = test_n[rows_ok].mean(axis=0)
    keep = gm > 0
    w = 1.0 / gm[keep]
    t = local_contrast(test_n, avg)[rows_ok][:, keep]
    noise = (v + np.asarray(avg.multiply(avg) @ v))[rows_ok][:, keep]
    true_var = np.mean(t ** 2 * w) - np.mean(noise * w)
    contrast_ref[key] = (avg, rows_ok, keep, w, t, noise, true_var)
  # markers (chosen from the data before any spillover); the truth is each boundary cell's held-out
  # counts, scaled to the training depth, compared cell by cell as for MCV
  has_markers = False
  if cell_type is not None:
    boundary, markers = markers_of(original + counts_test, cell_type, coords=coords)
    if len(markers) >= 2:
      f_true, o_true = marker_cells(test * (train_sum / test_sum), boundary, markers, cell_type)
      scored_f, scored_o = ~np.isnan(f_true), ~np.isnan(o_true)
      has_markers = scored_f.any() and scored_o.any()
  for name, x in preds.items():
    r = {"dataset": dataset, "board": "spillover" if spill else "reconstruction", "method": name}
    xc = rescale_prediction(x, train_sum, test_sum)
    r["mcv_poisson"] = poisson_nll(xc, test)
    r["mcv_knn15"] = poisson_deviance(np.asarray(adj15 @ xc), agg_test)
    xn = x / np.maximum(x.sum(axis=1, keepdims=True), 1e-12) * lib.mean()
    for key, (avg, rows_ok, keep, w, t, noise, true_var) in contrast_ref.items():
      c = local_contrast(xn, avg)[rows_ok][:, keep]
      # the pattern: correlation with the true contrast (noise-corrected), so the distance is 1 - r;
      # an error in size would favour flattening the contrast where it is small next to the noise
      cw, tw = c * np.sqrt(w), t * np.sqrt(w)
      cw, tw = cw - cw.mean(), tw - tw.mean()
      vc, vt = np.mean(cw ** 2), np.mean(tw ** 2) - np.mean(noise * w)
      corr = np.mean(cw * tw) / np.sqrt(vc * vt) if vc > 0 and vt > 0 else 0.0
      r[key] = max(1.0 - float(corr), 0.0)
      r[key + "_dir"] = float(np.sign(np.mean(c ** 2 * w) - true_var))  # its size above (+) or below (-) the true size
    if has_markers:
      f, o = marker_cells(x, boundary, markers, cell_type)
      ok_f = scored_f & ~np.isnan(f)
      df_, do_ = f[ok_f] - f_true[ok_f], o[scored_o] - o_true[scored_o]
      r["marker_leakage"], r["marker_leakage_dir"] = float(np.mean(df_ ** 2)), float(np.sign(df_.mean()))
      r["own_marker_retention"], r["own_marker_retention_dir"] = float(np.mean(do_ ** 2)), float(np.sign(do_.mean()))
    rows.append(r)
  print(dataset, "scored", flush=True)

raw = pd.DataFrame(rows)
raw.to_csv(out_dir / "raw_scores.tsv", sep="\t", index=False)

# the ideal: the held-out counts for MCV (their own loss), distance 0 for the others
scaled = []
for (dataset, board), g in raw.groupby(["dataset", "board"]):
  g = g.set_index("method")
  for m in METRICS:
    if m not in g or g[m].isna().all():
      continue
    # the held-out counts' own value is the ideal (they match themselves: 0 for the markers)
    d = g[m] - (g.loc[IDEAL, m] if m.startswith("mcv") and IDEAL in g.index else 0)
    d = d.clip(lower=0)
    d_nd, d_sh = d["no_denoising"], d["shuffled_denoising"]
    if not d_sh > 0:
      continue
    d_nd = max(d_nd, 0.05 * d_sh)
    near = 1 - 0.5 * d / d_nd
    far = 0.5 * (1 - (d - d_nd) / max(d_sh - d_nd, 1e-12))
    sc = pd.Series(np.where(d <= d_nd, near, far), index=d.index).clip(0, 1)
    for meth in g.index:
      scaled.append({"dataset": dataset, "board": board, "method": meth, "metric": m, "scaled": sc[meth],
                     "dir": g.loc[meth, m + "_dir"] if m in TWO_SIDED and m + "_dir" in g else 0.0})
scaled = pd.DataFrame(scaled)
scaled["assay"] = scaled["dataset"].map(assay_of)
scaled.to_csv(out_dir / "scaled_scores.tsv", sep="\t", index=False)

# --- figures -------------------------------------------------------------------------------------
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

LABEL = {"mcv_poisson": "MCV Poisson", "mcv_knn15": "MCV, 15 neighbours", "spatial_contrast": "Spatial contrast",
         "within_type_contrast": "Within-type contrast", "marker_leakage": "Marker leakage",
         "own_marker_retention": "Own-marker retention"}


def board_figure(board, title, subtitle):
  s = scaled[scaled["board"] == board]
  if s.empty:
    print(f"no {board} datasets")
    return
  by_metric = s.groupby(["method", "metric"])["scaled"].mean().unstack()
  metrics = [m for m in METRICS if m in by_metric.columns]
  by_metric = by_metric[metrics]
  direction = s.groupby(["method", "metric"])["dir"].mean().unstack().reindex(columns=metrics)
  overall = by_metric.mean(axis=1)
  by_assay = s.groupby(["method", "assay", "metric"])["scaled"].mean().groupby(["method", "assay"]).mean().unstack()
  assays = s.groupby("assay")["dataset"].nunique().sort_values(ascending=False)
  by_assay = by_assay[assays.index]
  ctl = [c for c in CONTROLS + ["original_counts"] if c in overall.index]
  methods = [m for m in overall.sort_values(ascending=False).index if m not in ctl]
  order = ["original_counts", "replicate_target", "perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising"]
  rows_ = methods + [c for c in order if c in ctl]
  table = pd.concat([overall.rename("overall"), by_metric, by_assay.add_prefix("assay: ")], axis=1).loc[rows_]
  table.round(4).to_csv(out_dir / f"leaderboard_{board}.tsv", sep="\t")

  ROW = 0.34
  cols = metrics + [f"assay: {a}" for a in assays.index]
  grp = [0] * len(metrics) + [1] * len(assays)
  name_x, bar_x, bar_w = 0.1, 2.6, 1.1
  col_x = [bar_x + bar_w + 0.75 + 0.6 * i + 0.3 * g for i, g in enumerate(grp)]
  fig_w = col_x[-1] + 1.4
  top, bottom, gap = 5.4, 2.6, 0.5
  n_rows = len(rows_) + gap
  fig = plt.figure(figsize=(fig_w, ROW * (top + n_rows + bottom)))
  ax = fig.add_axes([0, 0, 1, 1])
  ax.set_xlim(0, fig_w)
  ax.set_ylim(n_rows + bottom - 0.5, -top - 0.5)
  ax.axis("off")
  under, over, plain, green = plt.get_cmap("Blues"), plt.get_cmap("Oranges"), plt.get_cmap("Purples"), plt.get_cmap("Greens")
  ppr = ROW * 72
  for i, meth in enumerate(rows_):
    is_c = meth in ctl
    y = i + (gap if is_c else 0)
    if i % 2 == 0:
      ax.add_patch(plt.Rectangle((0, y - 0.5), fig_w, 1, color="#f3f3f3", zorder=0, lw=0))
    label = {"original_counts": "training counts before spillover", "perfect_denoising": "held-out counts",
             "replicate_target": "replicate-informed target"}.get(meth, meth.replace("_", " "))
    ax.text(name_x, y, label, va="center", ha="left", fontsize=9, color="#777777" if is_c else "#111111",
            style="italic" if is_c else "normal")
    val = table.loc[meth, "overall"]
    ax.add_patch(plt.Rectangle((bar_x, y - 0.3), bar_w, 0.6, color="#e4e4e4", lw=0, zorder=1))
    ax.add_patch(plt.Rectangle((bar_x, y - 0.3), bar_w * val, 0.6, color="#9a9a9a" if is_c else "#4a4a4a", lw=0, zorder=2))
    ax.text(bar_x + bar_w + 0.06, y, f"{val:.2f}", va="center", ha="left", fontsize=7.5, color="#333333")
    ax.plot([bar_x + bar_w * 0.5] * 2, [y - 0.38, y + 0.38], color="#c0392b", lw=1, zorder=3)
    for j, col in enumerate(cols):
      val = table.loc[meth, col]
      if pd.isna(val):
        ax.text(col_x[j], y, "n/a", ha="center", va="center", fontsize=6, color="#999999")
        continue
      if grp[j] == 1:
        cmap = green
      elif col in ("marker_leakage", "own_marker_retention"):  # the size of the contrast is too noisy for a direction
        dv = direction.loc[meth, col] if meth in direction.index else 0
        cmap = under if dv < -0.2 else over if dv > 0.2 else plain
      else:
        cmap = plain
      dia = ppr * (0.2 + 0.65 * val)
      ax.scatter([col_x[j]], [y], s=dia ** 2, color=cmap(0.3 + 0.7 * val), lw=0, zorder=3)
  hy = -0.75
  ax.text(name_x, hy, "Method", fontsize=9, fontweight="bold", va="bottom")
  ax.text(bar_x, hy, "Overall", fontsize=9, fontweight="bold", va="bottom")
  labels = [LABEL[m] for m in metrics] + [f"{a} ({n})" for a, n in assays.items()]
  for j, lab in enumerate(labels):
    ax.text(col_x[j] - 0.05, hy, lab, rotation=45, fontsize=8, ha="left", va="bottom", rotation_mode="anchor")
  ax.text(name_x, -top + 0.2, title, fontsize=12, fontweight="bold", va="center")
  ax.text(name_x, -top + 0.9, subtitle, fontsize=8, color="#555555", va="center")
  ly = n_rows + 0.2
  for lab, first, last, color in [("Metrics", 0, len(metrics) - 1, plain(0.8)),
                                  ("Assays (number of datasets)", len(metrics), len(cols) - 1, green(0.8))]:
    ax.plot([col_x[first] - 0.2, col_x[last] + 0.2], [ly, ly], color=color, lw=3, solid_capstyle="butt")
    ax.text(col_x[first] - 0.2, ly + 0.55, lab, fontsize=8, color=color, va="center")
  ax.text(name_x, ly + 1.2, "Dot size: closeness to the held-out counts. Marker metrics: blue below them on average (foreign or "
          "own markers removed), orange above (leakage added, own markers inflated), purple mixed.",
          fontsize=7.5, color="#555555", va="center")
  fig.savefig(out_dir / f"leaderboard_{board}.png", dpi=300)
  fig.savefig(out_dir / f"leaderboard_{board}.svg")
  plt.close(fig)
  print(table.round(3).to_string())


n_rec = scaled.loc[scaled.board == "reconstruction", "dataset"].nunique()
n_sp = scaled.loc[scaled.board == "spillover", "dataset"].nunique()
TRUTH = ("the replicate-informed held-out target (experimental)", "replicate-informed target") if REPLICATE else \
  ("each cell's held-out molecules", "held-out counts")
board_figure("reconstruction", "Reconstruction: recover the data from a subsample of it",
             f"{n_rec} datasets. Truth: {TRUTH[0]}, for all six metrics. "
             f"Scaled per dataset: shuffled 0, no denoising 0.5 (red line), {TRUTH[1]} 1.")
board_figure("spillover", "Spillover removal: denoise counts with 20% of molecules moved to neighbours",
             f"{n_sp} datasets with simulated spillover in the training counts. Truth: {TRUTH[0]} "
             f"(never spilled). Scaled: shuffled 0, no denoising 0.5, {TRUTH[1]} 1.")
