# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata>=0.11", "numpy", "scipy", "scikit-learn", "pandas", "zarr>=3"]
# ///
"""Validate the new spatial contrast metrics (docs/contrast_metrics.md) against the current ones.

    uv run scripts/run_benchmark/contrast_validation.py <run dir>[,<run dir>...] <output dir> [<dataset regex>]
        [--crops <dir>[,<dir>...]] [--jobs N]

For every dataset (as in score_boards.py: `temp/test_benchmark/<dataset>/solution.anndata.zarr` and
the predictions in `work/`), each prediction is scored with

  * the current spatial and within-type contrast of score_boards.py (1 - the noise-corrected
    correlation with the held-out contrast), `*_current`;
  * the new metrics of src/utils/contrast_metrics.py against the held-out counts: the calibration
    slope `*_slope` (|log beta|), the cross-split direction `*_xsplit` (1 - r), and the spatial power
    spectrum `spatial_spectrum` (and its two highest bands, `spatial_spectrum_high`);

and, where the crop has the true expression (`layers['true_mu']`, the STpuppeteer simulations), the
same metrics against it (columns with the prefix `true:`). For the true expression, the current
contrast and the cross-split direction are the same metric (the correlation with the true
contrast). The true expression is added as a prediction (`true_expression`).

Outputs raw_scores.tsv (one row per dataset and method) in the output directory.
"""

import argparse
import glob
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "utils"))
from contrast_metrics import ContrastReference  # noqa: E402
from spatial_mcv import check_prediction, local_contrast, to_dense  # noqa: E402


def predictions(run_dirs, dataset):
  found = {}
  for run_dir in run_dirs:
    for path in glob.glob(str(run_dir / "work" / "*" / "*" / dataset / "*" / "*.output.zarr")):
      method, paramset = path.split("/")[-2], os.path.basename(path).split(".")[0]
      name = method if paramset == "default" else paramset
      if name not in found or os.path.getmtime(path) > os.path.getmtime(found[name]):
        found[name] = path
  return found


def read_truth(crop_dirs, base):
  for d in crop_dirs:
    for name in ["dataset.spatialdata.zarr/tables/table", "dataset.h5ad"]:
      path = d / base / name
      if path.exists():
        crop = ad.read_h5ad(path) if name.endswith(".h5ad") else ad.read_zarr(path)
        if "true_mu" in crop.layers:
          return pd.DataFrame(to_dense(crop.layers["true_mu"]), index=crop.obs_names, columns=crop.var_names)
  return None


def current_contrast(test, train, ref):
  """score_boards.py's current contrast (noise-corrected correlation), for each graph of `ref`."""
  lib = np.maximum(train.sum(axis=1), 1)
  s = (lib.mean() / lib)[:, None]
  test_n, v = test * s, s ** 2 * test
  out = {}
  for key, (avg, rows, _, _) in ref.graphs.items():
    gm = test_n[rows].mean(axis=0)
    keep = gm > 0
    w = 1.0 / gm[keep]
    t = local_contrast(test_n, avg)[rows][:, keep]
    noise = (v + np.asarray(avg.multiply(avg) @ v))[rows][:, keep]
    tw = t * np.sqrt(w)
    tw = tw - tw.mean()
    vt = np.mean(tw ** 2) - np.mean(noise * w)
    out[key] = (avg, rows, keep, w, tw, vt)
  return out


def score_current(x, cur, depth):
  xn = x / np.maximum(x.sum(axis=1, keepdims=True), 1e-12) * depth
  r = {}
  for key, (avg, rows, keep, w, tw, vt) in cur.items():
    cw = local_contrast(xn, avg)[rows][:, keep] * np.sqrt(w)
    cw = cw - cw.mean()
    vc = np.mean(cw ** 2)
    corr = np.mean(cw * tw) / np.sqrt(vc * vt) if vc > 0 and vt > 0 else 0.0
    r[key + "_current"] = max(1.0 - float(corr), 0.0)
    r[key + "_current_r"] = float(corr)
    r[key + "_current_truevar"] = float(vt)
  return r


def score_dataset(job):
  dataset, ddir, run_dirs, crop_dirs = job
  base_id = re.sub(r"_spillover\d+$", "", dataset)
  sol = ad.read_zarr(Path(ddir) / "solution.anndata.zarr")
  test, train = to_dense(sol.layers["counts"]), to_dense(sol.layers["train_counts"])
  coords = np.asarray(sol.obsm["spatial"], dtype=float)[:, :2]
  cell_type = np.asarray(sol.obs["cell_type"].astype(str)) if "cell_type" in sol.obs else None
  preds = {}
  for name, path in predictions(run_dirs, dataset).items():
    try:
      preds[name] = np.clip(check_prediction(sol, ad.read_zarr(path)), 0, None)
    except Exception as e:  # noqa: BLE001
      print(dataset, name, "skipped:", e, flush=True)
  if "no_denoising" not in preds or "shuffled_denoising" not in preds:
    print(dataset, "lacks controls; skipped", flush=True)
    return []
  truth = read_truth(crop_dirs, base_id) if base_id.startswith("stpuppeteer_") else None
  if truth is not None:
    truth = truth.loc[sol.obs_names, sol.var_names].to_numpy()
    preds["true_expression"] = truth * (train.sum() / truth.sum())
  ref = ContrastReference(test, train, coords, cell_type)
  ref_true = ContrastReference(None, train, coords, cell_type, true=truth) if truth is not None else None
  cur = current_contrast(test, train, ref)
  depth = float(np.maximum(train.sum(axis=1), 1).mean())
  rows = []
  for name, x in preds.items():
    r = {"dataset": dataset, "board": "spillover" if dataset != base_id else "reconstruction", "method": name,
         "n_obs": len(x), "n_nonpositive_bands": ref.n_nonpositive}
    for key, (_, _, _, true_sq) in ref.graphs.items():
      r[key + "_crosssplit_truesq"] = true_sq
    r.update(score_current(x, cur, depth))
    r.update(ref.score(x))
    if ref_true is not None:
      r.update({"true:" + k: v for k, v in ref_true.score(x).items()})
    rows.append(r)
  print(dataset, "scored", len(preds), flush=True)
  return rows


def main():
  parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
  parser.add_argument("run_dirs")
  parser.add_argument("out_dir")
  parser.add_argument("only", nargs="?", default=None)
  parser.add_argument("--crops", default=None)
  parser.add_argument("--jobs", type=int, default=4)
  args = parser.parse_args()
  run_dirs, out_dir = [Path(p) for p in args.run_dirs.split(",")], Path(args.out_dir)
  out_dir.mkdir(parents=True, exist_ok=True)
  crop_dirs = [Path(p) for p in args.crops.split(",")] if args.crops else \
    [d / "resources_test" / "common" / "cropped" for d in run_dirs]
  only = re.compile(args.only) if args.only else None
  data_dir = {}
  for run_dir in run_dirs:
    base = run_dir / "temp" / "test_benchmark"
    for d in sorted(os.listdir(base)) if base.exists() else []:
      if (base / d / "solution.anndata.zarr").exists() and (only is None or only.fullmatch(d)):
        data_dir.setdefault(d, str(base / d))
  jobs = [(d, p, run_dirs, crop_dirs) for d, p in sorted(data_dir.items())]
  rows = []
  with ProcessPoolExecutor(args.jobs) as ex:
    for res in ex.map(score_dataset, jobs):
      rows += res
  pd.DataFrame(rows).to_csv(out_dir / "raw_scores.tsv", sep="\t", index=False)
  print("wrote", out_dir / "raw_scores.tsv", len(rows), "rows")


if __name__ == "__main__":
  main()
