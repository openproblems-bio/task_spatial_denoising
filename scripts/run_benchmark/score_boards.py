# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata>=0.11", "numpy", "scipy", "scikit-learn", "pandas", "zarr>=3", "matplotlib", "pyyaml"]
# ///
"""Score a benchmark run on two leaderboards, each with its own ground truth.

    uv run scripts/run_benchmark/score_boards.py <run dir>[,<run dir>...] <output dir> [<dataset regex>]
        [--trace <trace.txt>[,<trace.txt>...]] [--plot-only]

A `<run dir>` is a repository in which `scripts/run_benchmark/run_test_local.sh` ran: the training
and held-out data in `temp/test_benchmark/<dataset>/` and the predictions in the Nextflow `work/`
directory. Several runs (comma-separated) are combined: each dataset's data come from the first run
that has it, and of predictions of the same method, the newest is used.

On both boards, the truth is the held-out molecules, compared cell by cell, as in molecular
cross-validation. The reconstruction board uses the datasets as they are; the spillover board the
datasets with simulated spillover in the training counts (the held-out molecules are unchanged by
it). There, the training counts before the spillover (`layers['train_counts_original']`) are shown
as a reference.

Seven metrics, each a distance to its ideal (lower is better):
  * MCV Poisson: Poisson loss of each cell's prediction on its held-out counts, minus that of the
    held-out counts themselves (the ideal).
  * MCV, 15 neighbours: the same as a Poisson deviance after pooling each cell with its 14 nearest
    spatial neighbours.
  * Spatial contrast, within-type contrast: the calibration slope of a cell's difference from its 10
    nearest neighbours (of any type, or of its own type), on profiles normalised to the same depth
    per cell (so differences in depth between neighbours don't count): beta = sum(P T) / sum(P^2),
    with P the predicted and T the held-out contrast, distance |log beta| (src/utils/contrast_metrics.py,
    docs/contrast_metrics.md). Training and held-out noise are independent, so no noise correction is
    needed; the true contrast has beta = 1. The colour shows whether the predicted contrast is smaller
    (over-smoothed) or larger than the true one. `--contrast correlation` gives the earlier
    noise-corrected correlation (kept as `*_corr` in raw_scores.tsv); `--contrast-metrics` adds the
    other candidates of docs/contrast_metrics.md as columns.
  * Marker leakage, own-marker retention: for each cell at a cell-type boundary, the squared
    difference between the prediction's share of other types' markers (its amount of the cell's own
    markers) and that of the cell's held-out counts (scaled to the training depth), averaged over
    cells: compared cell by cell, as MCV does. Markers are chosen from the data before any spillover.
  * Cell-cell geometry: 1 minus the noise-corrected correlation between the inner products of all
    pairs of cells' normalised profiles in the prediction and in the held-out counts
    (`src/metrics/cell_geometry`).
Each is scaled per dataset with shuffled profiles at 0, no denoising at 0.5 and the ideal at 1,
piecewise linear in the distance (if no denoising is within 5% of the shuffled distance of the
ideal, that 5% is used instead). The overall score is the mean of the seven; an assay's the same over
its datasets. For the marker metrics, the direction (below or above the ideal) is shown by colour.

Each board is drawn twice: `leaderboard_<board>.png` with marks from 0 to 1, and
`leaderboard_<board>_from_baseline.png` with marks from no denoising (0.5) to 1 and a small cross
below 0.5. The marks are funkyheatmap's "funkyrect", as on the OpenProblems leaderboards.

Runtime and peak memory: the mean over the board's datasets of each method's `realtime` and
`peak_rss` in Nextflow's trace (`--trace`; by default `<run dir>/trace.txt` and
`<run dir>/temp/results/*/trace.txt`), also written to `runtime_memory.tsv`. A method's task is
matched by its tag `<dataset>/<component>/<paramset>` (paramset `default` means the component's
name), so paramset variants are told apart; of reruns, the newest counts. With `--keep-resources`,
the methods that the traces don't cover keep their rows of the existing
`<out dir>/runtime_memory.tsv` (for adding a method to a board whose traces are gone, with
`--from-raw`; a method without a trace gets blank columns).

Experimental: with `--heldout-target replicate` (or `HELDOUT_TARGET=replicate`), the truth is instead
the replicate-informed held-out target (docs/replicate_heldout_target.md), made from the replicate
prior that `process_dataset --replicates` stores in the solution; datasets without it are skipped.
The target itself (`replicate_target`) is the ideal, and the held-out counts become a control. Use
another output dir.

Experimental: with `--noise-aware F` (or `NOISE_AWARE_F=F`), the truth stays the held-out counts, but
their noise is modelled as negative binomial instead of Poisson (docs/noise_aware_board.md). The
overdispersion phi_tj of each gene and cell type is estimated from the other sections of the same
tissue (`replicate_prior` in src/utils/spatial_mcv.py, on the crops in `--replicate-crops`, groups as
`REPLICATE_GROUPS` in run_test_local.sh, plus the seeds of each STpuppeteer simulation), and only the
share F of it is treated as technical noise: MCV and MCV over 15 neighbours become negative-binomial
losses with overdispersion F phi, and the noise variance of the held-out counts in the contrast and
geometry corrections becomes s^2 (y + F phi y (y - 1)) instead of s^2 y. F = 0 gives the default
board. Datasets without replicate sections are skipped. Use another output dir.

Simulated truth: with `--truth true_mu`, the truth is the simulation's true expression
(`layers['true_mu']` of the crop: the STpuppeteer simulations of
scripts/create_resources/stpuppeteer_leakage_truth.py and stpuppeteer_tissues.py, the scDesign3 simulations of
scripts/create_resources/scdesign3_spatial.py; looked up in `<run dir>/resources_test/common/cropped`
and this repository's), scaled to the total of the held-out counts; datasets without it are skipped.
The seven metrics are the same with that truth in place of the held-out counts: MCV against the true
expression (its own loss is the ideal), the true contrast, the true marker shares and amounts of each
boundary cell, and the true cell-cell geometry, with no noise correction (the truth has no noise). The
markers are chosen from the data as on the other boards: in the STpuppeteer simulations, the types'
true mean profiles differ by less than 3-fold except for one type, so the same rule on the true
expression finds too few markers. The
true expression (`true_expression`) is the ideal; the held-out counts (`perfect_denoising`) become a
control, a 10% sample of each cell. The columns after the metrics are, instead of the assays, each
simulator's mean and one column per simulator and base dataset (ids `<simulator>_<base>[_leak<L>]_seed<n>`),
each averaged over its seeds and leakage levels; the tables add each leakage level (`level: ...`), each
base dataset and level (`detail: ...`) and each method's standard deviation across seeds (`*_sd_seeds`).
With `--truth-columns leakage`, the columns are the leakage levels instead. Use another output dir.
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
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "utils"))
from contrast_metrics import ContrastReference  # noqa: E402
from spatial_mcv import (  # noqa: E402
  check_prediction, geometry_correlation, geometry_reference, local_contrast, nb_nll, poisson_deviance, poisson_nll,
  read_anndata, replicate_heldout_target, replicate_prior, rescale_prediction, row_normalize, spatial_knn_graph,
  to_dense,
)

parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
parser.add_argument("run_dirs", help="run directories, comma-separated")
parser.add_argument("out_dir", help="output directory")
parser.add_argument("only", nargs="?", default=None, help="only datasets matching this regex")
parser.add_argument("--trace", default=None,
                    help="Nextflow trace file(s), comma-separated, for runtime and memory (default: "
                    "<run dir>/trace.txt and <run dir>/temp/results/*/trace.txt, where they exist)")
parser.add_argument("--plot-only", action="store_true",
                    help="skip the scoring and redraw the figures from <out dir>/scaled_scores.tsv")
parser.add_argument("--heldout-target", choices=["counts", "replicate"],
                    default=os.environ.get("HELDOUT_TARGET", "counts"),
                    help="the truth: the held-out counts (default) or, experimental, the replicate-informed "
                    "target (docs/replicate_heldout_target.md); also set by HELDOUT_TARGET")
parser.add_argument("--subset", choices=["all", "imaging", "sequencing", "molecules", "negcontrol"], default="all",
                    help="draw the boards on a subset of the datasets: imaging-based assays, sequencing-based "
                    "assays, or imaging datasets with molecule positions (the input of DenoIST and Proseg); "
                    "the figures and tables get the subset as a suffix. Scaling is per dataset, so a subset's "
                    "scores are the same as on the full boards, averaged over fewer datasets. `negcontrol`: "
                    "imaging datasets with negative-control counts, scored anew with the background-aware MCV "
                    "in place of the two MCV columns (docs/background_mcv.md)")
parser.add_argument("--negcontrol-dir", default=str(ROOT / "resources_test" / "common" / "negcontrol"),
                    help="for --subset negcontrol: per-cell backgrounds (<dataset>.tsv) of datasets processed "
                    "without obs['negcontrol_background'] (scripts/run_benchmark/negcontrol_background.py)")
parser.add_argument("--noise-aware", type=float, default=float(os.environ["NOISE_AWARE_F"]) if os.environ.get("NOISE_AWARE_F") else None,
                    metavar="F", help="experimental: negative-binomial noise with the technical share F of the replicate "
                    "overdispersion (docs/noise_aware_board.md); also set by NOISE_AWARE_F")
parser.add_argument("--replicate-crops", default=str(ROOT / "resources_test" / "common" / "cropped"),
                    help="directory of the section crops (<crop>/dataset.*) used to estimate the overdispersion "
                    "for --noise-aware")
parser.add_argument("--truth-columns", choices=["base", "leakage"], default="base",
                    help="with --truth true_mu: one column per simulator and base dataset (default; the leakage "
                    "levels averaged, each level in the tables), or one per leakage level")
parser.add_argument("--truth", choices=["heldout", "true_mu"], default="heldout",
                    help="the truth: the held-out counts (default) or, for simulated datasets, the true expression "
                    "(`layers['true_mu']` of the crop, at the held-out depth); see 'Simulated truth' above")
parser.add_argument("--contrast", choices=["slope", "correlation", "error"], default=os.environ.get("CONTRAST", "slope"),
                    help="the spatial and within-type contrast metrics: the calibration slope |log beta| of the "
                    "predicted against the held-out contrast (default; docs/contrast_metrics.md), the earlier "
                    "noise-corrected correlation, or (experimental) the relative squared error; also set by CONTRAST")
parser.add_argument("--spectrum", default=os.environ.get("SPECTRUM", "0") == "1", action=argparse.BooleanOptionalAction,
                    help="experimental: add a spatial spectrum column, the calibration slope per band of the spatial "
                    "graph's Laplacian eigenvectors (docs/contrast_metrics.md; not on the boards: it duplicates the "
                    "contrast slope); also set by SPECTRUM=1")
parser.add_argument("--contrast-metrics", action="store_true",
                    help="experimental: also score the contrast calibration slope, the cross-split contrast direction "
                    "and the spatial power spectrum (src/utils/contrast_metrics.py, docs/contrast_metrics.md), as extra "
                    "columns; use another output dir")
parser.add_argument("--raw-only", action="store_true",
                    help="only write the raw distances (raw_scores.tsv) and stop; datasets without the control "
                    "predictions are scored too. For adding methods to an existing raw table")
parser.add_argument("--from-raw", default=None,
                    help="scale and draw from this raw score table (e.g. the existing raw_scores.tsv with new "
                    "methods' rows appended) instead of scoring predictions; run dirs are still used to look "
                    "up molecule positions for --subset molecules")
parser.add_argument("--keep-resources", action="store_true",
                    help="keep the runtime and memory of the methods that the traces don't cover from the "
                    "existing <out dir>/runtime_memory.tsv (with the subset's suffix), instead of dropping them")
args = parser.parse_args()
run_dirs, out_dir = [Path(p) for p in args.run_dirs.split(",")], Path(args.out_dir)
only = re.compile(args.only) if args.only else None  # optional: only datasets matching this
out_dir.mkdir(parents=True, exist_ok=True)
CONTROLS = ["perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising"]
REPLICATE = args.heldout_target == "replicate"  # experimental replicate-informed target
IDEAL = "replicate_target" if REPLICATE else "perfect_denoising"
if REPLICATE:
  CONTROLS = ["replicate_target"] + CONTROLS
TRUE_MU = args.truth == "true_mu"  # simulated datasets: the true expression is the truth
if TRUE_MU:
  IDEAL = "true_expression"
  CONTROLS = ["true_expression"] + CONTROLS
METRICS = ["mcv_poisson", "mcv_knn15", "spatial_contrast", "within_type_contrast", "marker_leakage", "own_marker_retention",
           "cell_geometry"]
NEGCONTROL = args.subset == "negcontrol"  # background-aware MCV in place of the MCV columns
if NEGCONTROL:
  METRICS = ["mcv_background", "mcv_background_knn15"] + METRICS[2:]
SCORES = "_negcontrol" if NEGCONTROL else ""  # its own score tables, next to the default ones
TWO_SIDED = {"spatial_contrast", "within_type_contrast", "marker_leakage", "own_marker_retention"}
NEW_CONTRAST = ["spatial_contrast_slope", "within_type_contrast_slope", "spatial_contrast_nmse", "within_type_contrast_nmse",
                "spatial_contrast_xsplit", "within_type_contrast_xsplit", "spatial_spectrum", "spectrum_slope"]
if args.spectrum:
  METRICS = METRICS + ["spectrum_slope"]
  TWO_SIDED = TWO_SIDED | {"spectrum_slope"}
if args.contrast_metrics:  # experimental extra columns (docs/contrast_metrics.md)
  METRICS = METRICS + [m for m in NEW_CONTRAST if m not in METRICS]
  TWO_SIDED = TWO_SIDED | {"spatial_contrast_slope", "within_type_contrast_slope", "spatial_spectrum"}
import yaml  # noqa: E402

HOSTED = {"mouse_brain_coronal": "Visium", "spatialsimbench_mobnew": "Visium", "mouse_brain_xenium": "Xenium",
          "vannan2025_lung_xenium": "Xenium", "slidetags_human_cortex": "Slide-tags", "whole_brain_atlas_test": "MERFISH"}


CLUSTER_LABELS = set()  # datasets whose labels are clusters of each section, not comparable between sections
for spec in yaml.safe_load((ROOT / "scripts" / "create_test_resources" / "crop_datasets.yaml").read_text())["datasets"]:
  HOSTED.setdefault(spec["id"], spec.get("assay", spec["id"]))
  if str(spec.get("label_column", "")).startswith("cluster"):
    CLUSTER_LABELS.add(spec["id"])


def assay_of(dataset_id):
  dataset_id = re.sub(r"_spillover\d+$", "", dataset_id)
  for prefix in sorted(HOSTED, key=len, reverse=True):
    if dataset_id == prefix or dataset_id.startswith(prefix):
      return HOSTED[prefix]
  return "other"


# sections of the same tissue (as REPLICATE_GROUPS in run_test_local.sh); the seeds of an STpuppeteer
# simulation are replicates too
_groups = re.search(r'REPLICATE_GROUPS="\$\{REPLICATE_GROUPS:-([^}]*)\}"', (ROOT / "scripts" / "run_benchmark" / "run_test_local.sh").read_text())
REPLICATE_GROUPS = os.environ.get("REPLICATE_GROUPS", _groups.group(1) if _groups else "").split()
NOISE_F = args.noise_aware
_phi_cache = {}


def replicate_group(base):
  m = re.fullmatch(r"((?:stpuppeteer|scdesign3)_.*_seed)\d+", base)
  if m:
    return m.group(1)
  return next((g for g in REPLICATE_GROUPS if base.startswith(g + "_")), None)


def replicate_overdispersion(dataset, var_names):
  """(types, m, phi) of `replicate_prior` from the other sections' crops, or None."""
  base = re.sub(r"_spillover\d+$", "", dataset)
  if base in _phi_cache:
    return _phi_cache[base]
  group, found = replicate_group(base), None
  if group is not None and any(base.startswith(c) for c in CLUSTER_LABELS):
    print(f"  {base}: its labels are per-section clusters; no replicate overdispersion", flush=True)
    group = None
  if group is not None:
    reps = []
    for path in sorted(glob.glob(os.path.join(args.replicate_crops, group + "*", "dataset.*"))):
      crop = os.path.basename(os.path.dirname(path))
      if crop == base or replicate_group(crop) != group:
        continue
      rep = read_anndata(path)
      rep.var_names_make_unique()
      if "cell_type" not in rep.obs:
        continue
      rc = sp.csr_matrix(rep.layers["counts"] if "counts" in rep.layers else rep.X, dtype=np.float64)
      ok = (np.asarray(rc.sum(axis=1)).ravel() >= 10) & rep.obs["cell_type"].notna().to_numpy()
      reps.append((rc[ok], rep.obs["cell_type"].astype(str).to_numpy()[ok], rep.var_names))
      print(f"  replicate of {base}: {crop}, {ok.sum()} cells", flush=True)
    if reps:
      found = replicate_prior(reps, var_names)
  _phi_cache[base] = found
  return found


def cell_overdispersion(prior, cell_type, n_genes):
  """Per cell and gene: the replicate overdispersion phi of the cell's type; for genes or types
  without an estimate, the gene's median over the types, else the median of all. Also the prior
  means m (NaN where missing)."""
  types, m, phi = prior
  gene_med = np.nanmedian(np.where(np.isnan(phi), np.nan, phi), axis=1) if phi.shape[1] else np.full(n_genes, np.nan)
  gene_med = np.where(np.isnan(gene_med), np.nanmedian(phi) if np.isfinite(phi).any() else 0.0, gene_med)
  pos = {t: k for k, t in enumerate(types)}
  ph = np.tile(gene_med, (len(cell_type), 1))
  mm = np.full((len(cell_type), n_genes), np.nan)
  for t, k in pos.items():
    cells = cell_type == t
    col = np.where(np.isnan(phi[:, k]), gene_med, phi[:, k])
    ph[cells] = col
    mm[cells] = m[:, k]
  return ph, mm


def negcontrol_background(dataset, sol):
  """The expected false detections of one gene per cell at the observed depth, f_i, from the negative
  controls: obs['negcontrol_background'] of the solution, or <--negcontrol-dir>/<dataset>.tsv; None if
  the dataset has none."""
  if "negcontrol_background" in sol.obs:
    return sol.obs["negcontrol_background"].to_numpy(dtype=float)
  path = Path(args.negcontrol_dir) / (re.sub(r"_spillover\d+$", "", dataset) + ".tsv")
  if not path.exists():
    return None
  f = pd.read_csv(path, sep="\t", dtype={"obs_name": str}).set_index("obs_name")["negcontrol_background"]
  return f.reindex(sol.obs_names.astype(str)).to_numpy(dtype=float)


def background_mcv(name, xc, test, background, adj15, agg_test):
  """MCV and MCV over 15 neighbours of a prediction (at the held-out depth) plus the background of the
  held-out counts, s f_i. The ideal is the held-out counts' own loss, as for the ordinary MCV."""
  xb = test if name == IDEAL else xc + background[:, None]
  return {"mcv_background": poisson_nll(xb, test),
          "mcv_background_knn15": poisson_deviance(np.asarray(adj15 @ xb), agg_test)}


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


def contrast_scores(ref, x):
  """The contrast metrics from cross-split products (src/utils/contrast_metrics.py): all candidates as
  raw columns; with --contrast slope (the default) or error, the calibration slope or the relative
  squared error becomes the board's contrast column, with the direction of the calibration slope
  (contrast larger or smaller than the true one)."""
  new = ref.score(x)
  r = {key: new[key] for key in NEW_CONTRAST + ["spatial_spectrum_high", "spectrum_slope_high"] if key in new}
  for key in ["spatial_contrast", "within_type_contrast"]:
    if key + "_slope_dir" in new:
      # contrast larger (+, beta < 1: noise kept or sharpened) or smaller (-, shrunk) than the true contrast
      r[key + "_slope_dir"] = r[key + "_nmse_dir"] = new[key + "_slope_dir"]
      r[key + "_beta"] = new[key + "_beta"]
      if args.contrast != "correlation":
        r[key] = new[key + ("_slope" if args.contrast == "slope" else "_nmse")]
        r[key + "_dir"] = new[key + "_slope_dir"]
  if "spectrum_slope" in new:
    betas = [new[k] for k in sorted(new) if k.startswith("spectrum_beta_b")]
    hi = np.mean(np.log(np.clip(betas[-2:], 1e-3, 1e3)))
    r["spectrum_slope_dir"] = float(-np.sign(hi))  # high-frequency power above (+) or below (-, smoothed) the truth
  r["spatial_spectrum_dir"] = new.get("spatial_spectrum_dir", 0.0)
  return r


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


# --- simulated truth (--truth true_mu) -------------------------------------------------------------
BY_LEAKAGE = TRUE_MU and args.truth_columns == "leakage"
COLUMN_GROUP = ("Leakage level (number of datasets)" if BY_LEAKAGE else "Simulations (number of datasets)") \
  if TRUE_MU else "Assays (number of datasets)"
_truth_crops = [d / "resources_test" / "common" / "cropped" for d in run_dirs] + [ROOT / "resources_test" / "common" / "cropped"]


def true_expression(dataset, sol, counts_test):
  """The true expression of a simulated dataset (`layers['true_mu']` of its crop, matched by cell and
  gene names), scaled to the total of the held-out counts; None (with a note) if there is none."""
  base = re.sub(r"_spillover\d+$", "", dataset)
  for d in _truth_crops:
    for name in ["dataset.spatialdata.zarr/tables/table", "dataset.h5ad"]:
      path = d / base / name
      if not path.exists():
        continue
      crop = ad.read_h5ad(path) if name.endswith(".h5ad") else ad.read_zarr(path)
      if "true_mu" not in crop.layers:
        continue
      crop.var_names_make_unique()
      if not (set(sol.obs_names) <= set(crop.obs_names) and set(sol.var_names) <= set(crop.var_names)):
        print(dataset, "cells or genes of the solution not in the crop with true_mu; skipped", flush=True)
        return None
      t = to_dense(crop[sol.obs_names, sol.var_names].layers["true_mu"])
      return t * (counts_test.sum() / t.sum())
  print(dataset, "has no crop with layers['true_mu']; skipped", flush=True)
  return None


def leakage_value(label):
  m = re.search(r"(\d+)%", str(label))
  return int(m.group(1)) if m else 999


def leakage_label(dataset):
  """The column of a simulated dataset: its leakage level (`..._leak<L>_...`, in percent)."""
  m = re.search(r"_leak(\d+)", dataset)
  return f"Leakage {int(m.group(1))}%" if m else "other"


SIMULATORS = {"stpuppeteer": "STpuppeteer", "scdesign3": "scDesign3"}
# the base datasets of the simulations (`<simulator>_<base>[_leak<L>]_seed<s>`), short names for the boards
SIM_BASES = {
  "kidney": "Xenium kidney", "xenium_mouse_brain": "Xenium mouse brain", "xenium_lung_fibrosis": "Xenium lung fibrosis",
  "xenium_breast_cancer": "Xenium breast cancer", "cosmx_liver": "CosMx liver", "cosmx_colorectal": "CosMx colorectal",
  "merfish_human_cortex": "MERFISH human cortex", "visium_dlpfc": "Visium DLPFC",
  "visium_colorectal_cancer": "Visium colorectal cancer", "slideseqv2_hippocampus": "Slide-seqV2 hippocampus",
  "stereoseq_olfactory_bulb": "Stereo-seq olfactory bulb", "visiumhd_lung_metastasis": "Visium HD lung metastasis",
}


def sim_parts(dataset):
  """(simulator, base, leakage level) of a simulated dataset id."""
  d = re.sub(r"_spillover\d+$", "", dataset)
  m = re.fullmatch(r"([a-z0-9]+?)_(.+?)(?:_leak(\d+))?_seed\d+", d)
  if not m:
    return "other", d, None
  return SIMULATORS.get(m.group(1), m.group(1)), m.group(2), None if m.group(3) is None else int(m.group(3))


def simulator_of(dataset):
  return sim_parts(dataset)[0]


def base_label(dataset):
  """The column of a simulated dataset: its simulator and base dataset."""
  sim, base, _ = sim_parts(dataset)
  return f"{sim}: {SIM_BASES.get(base, base.replace('_', ' '))}"


def level_label(dataset):
  """A simulated dataset's leakage level within its simulator (scDesign3 simulates none)."""
  sim, _, leak = sim_parts(dataset)
  return f"{sim} leakage {leak}%" if leak is not None else f"{sim} no leakage"


def column_order(label):
  sim = re.split(r"[: ]", str(label))[0]
  return (list(SIMULATORS.values()).index(sim) if sim in SIMULATORS.values() else 9, str(label))


def seed_sd(s, metrics):
  """Per method: the standard deviation across seeds (`..._seed<n>`) of the overall score, of each
  metric and of each leakage level's score (each first averaged over the seed's datasets)."""
  s = s.assign(seed=s["dataset"].str.extract(r"_seed(\d+)", expand=False))
  per_metric = s.groupby(["method", "seed", "metric"])["scaled"].mean().unstack()[metrics]
  out = {"overall_sd_seeds": per_metric.mean(axis=1).groupby("method").std()}
  for m in metrics:
    out[f"{m}_sd_seeds"] = per_metric[m].groupby("method").std()
  per_level = s.groupby(["method", "seed", "assay", "metric"])["scaled"].mean().groupby(["method", "seed", "assay"]).mean()
  for lev, g in per_level.groupby("assay"):
    out[f"assay: {lev}_sd_seeds"] = g.groupby("method").std()
  return pd.DataFrame(out)


rows = []
data_dir = {}
for run_dir in [] if (args.plot_only or args.from_raw) else run_dirs:
  base = run_dir / "temp" / "test_benchmark"
  for d in sorted(os.listdir(base)) if base.exists() else []:
    if (base / d / "solution.anndata.zarr").exists() and (only is None or only.fullmatch(d)):
      data_dir.setdefault(d, base / d)
for dataset, ddir in sorted(data_dir.items()):
  spill = bool(re.search(r"_spillover\d+$", dataset))
  sol = ad.read_zarr(ddir / "solution.anndata.zarr")
  if NEGCONTROL:
    f_bg = negcontrol_background(dataset, sol)
    if f_bg is None or np.isnan(f_bg).any():
      print(dataset, "has no negative-control background" + ("" if f_bg is None else " for all cells") + "; skipped", flush=True)
      continue
    # at the held-out depth: s f_i, with s the held-out fraction
    bg_test = (1 - float(sol.uns.get("train_frac", 0.9))) * f_bg
  test = to_dense(sol.layers["counts"])
  counts_test = test
  test_var = test  # the Poisson noise variance of the held-out counts, estimated by themselves
  if REPLICATE:
    if "replicate_mean" not in sol.varm:
      print(dataset, "has no replicate prior; skipped", flush=True)
      continue
    test, test_var, _ = replicate_heldout_target(counts_test, sol.obs["cell_type"], sol.uns["replicate_cell_types"],
                                                 sol.varm["replicate_mean"], sol.varm["replicate_overdispersion"])
  if TRUE_MU:
    test = true_expression(dataset, sol, counts_test)
    if test is None:
      continue
    test_var = np.zeros_like(test)  # the truth has no noise: nothing to correct
  train = to_dense(sol.layers["train_counts"])
  phi_cell = None
  if NOISE_F is not None:
    if "cell_type" not in sol.obs:
      print(dataset, "has no cell types; skipped", flush=True)
      continue
    prior = replicate_overdispersion(dataset, sol.var_names)
    if prior is None or len(prior[0]) == 0:
      print(dataset, "has no replicate sections; skipped", flush=True)
      continue
    ct_ = np.asarray(sol.obs["cell_type"].astype(str))
    phi_full, m_cell = cell_overdispersion(prior, ct_, test.shape[1])
    phi_cell = NOISE_F * phi_full
    covered = np.isin(ct_, prior[0]).mean()
    print(f"  {dataset}: {len(prior[0])} types (cover {covered:.0%} of cells), median phi {np.nanmedian(prior[2]):.3g}", flush=True)
    test_var = test + phi_cell * test * (test - 1)  # unbiased for the NB variance mu + F phi mu^2
    # pooled over 15 neighbours: overdispersion of the sum, from the replicate means (noise-free)
    mu_cell = np.where(np.isnan(m_cell), test, test.sum(axis=1, keepdims=True) * np.nan_to_num(m_cell))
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
  if REPLICATE or TRUE_MU:
    preds[IDEAL] = test * (train.sum() / test.sum())  # at the training depth, as predictions are
  if spill:
    preds["original_counts"] = original  # a reference: the training counts before the spillover
  if ("no_denoising" not in preds or "shuffled_denoising" not in preds) and not args.raw_only:
    print(dataset, "lacks controls; skipped", flush=True)
    continue

  # MCV, per cell and pooled over 15 neighbours
  adj15 = spatial_knn_graph(coords, 15, include_self=True)
  agg_test = np.asarray(adj15 @ test)
  if phi_cell is not None:
    with np.errstate(divide="ignore", invalid="ignore"):
      phi_agg = np.nan_to_num(np.asarray(adj15 @ (phi_cell * mu_cell ** 2)) / np.asarray(adj15 @ mu_cell) ** 2)
  # contrast: depth-normalised profiles; the held-out counts scaled by s_i = mean depth / training depth
  # (the noise-free truth of --truth true_mu: normalised by its own depth, as the predictions are)
  lib = np.maximum((test * (train_sum / test_sum) if TRUE_MU else train).sum(axis=1), 1)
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
  # the contrast metrics from cross-split products; against the true expression, exact (true=)
  contrast_ref2 = ContrastReference(None, train, coords, cell_type, true=test) if TRUE_MU else \
    ContrastReference(test, train, coords, cell_type)
  geometry_ref = geometry_reference(test, test if TRUE_MU else train, test_var=test_var if phi_cell is not None or TRUE_MU else None)
  for name, x in preds.items():
    r = {"dataset": dataset, "board": "spillover" if spill else "reconstruction", "method": name}
    xc = rescale_prediction(x, train_sum, test_sum)
    if phi_cell is None:
      r["mcv_poisson"] = poisson_nll(xc, test)
      r["mcv_knn15"] = poisson_deviance(np.asarray(adj15 @ xc), agg_test)
    else:  # negative binomial (the names are kept for the figures)
      r["mcv_poisson"] = nb_nll(xc, test, phi_cell)
      r["mcv_knn15"] = nb_nll(np.asarray(adj15 @ xc), agg_test, phi_agg) - nb_nll(agg_test, agg_test, phi_agg)
    if NEGCONTROL:
      r.update(background_mcv(name, xc, test, bg_test, adj15, agg_test))
    xn = x / np.maximum(x.sum(axis=1, keepdims=True), 1e-12) * lib.mean()
    for key, (avg, rows_ok, keep, w, t, noise, true_var) in contrast_ref.items():
      c = local_contrast(xn, avg)[rows_ok][:, keep]
      # the pattern: correlation with the true contrast (noise-corrected), so the distance is 1 - r;
      # an error in size would favour flattening the contrast where it is small next to the noise
      cw, tw = c * np.sqrt(w), t * np.sqrt(w)
      cw, tw = cw - cw.mean(), tw - tw.mean()
      vc, vt = np.mean(cw ** 2), np.mean(tw ** 2) - np.mean(noise * w)
      corr = np.mean(cw * tw) / np.sqrt(vc * vt) if vc > 0 and vt > 0 else 0.0
      r[key] = r[key + "_corr"] = max(1.0 - float(corr), 0.0)  # `_corr`: kept for reference
      if NOISE_F is not None:
        r[key + "_r"] = float(corr)  # before clipping
      r[key + "_dir"] = float(np.sign(np.mean(c ** 2 * w) - true_var))  # its size above (+) or below (-) the true size
    r.update(contrast_scores(contrast_ref2, x))
    # cell-cell geometry: distance 1 - r from the noise-corrected correlation (r > 1 for the held-out counts)
    geometry_r = geometry_correlation(x, geometry_ref)
    r["cell_geometry"] = max(1.0 - geometry_r, 0.0)
    if NOISE_F is not None:
      r["cell_geometry_r"] = geometry_r  # before clipping
    if has_markers:
      f, o = marker_cells(x, boundary, markers, cell_type)
      ok_f = scored_f & ~np.isnan(f)
      df_, do_ = f[ok_f] - f_true[ok_f], o[scored_o] - o_true[scored_o]
      r["marker_leakage"], r["marker_leakage_dir"] = float(np.mean(df_ ** 2)), float(np.sign(df_.mean()))
      r["own_marker_retention"], r["own_marker_retention_dir"] = float(np.mean(do_ ** 2)), float(np.sign(do_.mean()))
    rows.append(r)
  print(dataset, "scored", flush=True)

if args.plot_only:
  scaled = pd.read_csv(out_dir / f"scaled_scores{SCORES}.tsv", sep="\t")
else:
  if not rows and not args.from_raw:
    sys.exit("no dataset scored" + (" (none has a replicate prior)" if REPLICATE or NOISE_F is not None else ""))
  raw = pd.read_csv(args.from_raw, sep="\t") if args.from_raw else pd.DataFrame(rows)
  raw.to_csv(out_dir / f"raw_scores{SCORES}.tsv", sep="\t", index=False)
  if args.raw_only:
    sys.exit(0)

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
  scaled["assay"] = scaled["dataset"].map((leakage_label if BY_LEAKAGE else base_label) if TRUE_MU else assay_of)
  scaled.to_csv(out_dir / f"scaled_scores{SCORES}.tsv", sep="\t", index=False)

# --- subsets of the datasets ----------------------------------------------------------------------
IMAGING = {"Xenium", "Xenium Prime 5K", "Atera WTA", "CosMx", "MERFISH", "seqFISH", "STARmap"}
SUBSET_TITLE = {"imaging": "imaging-based assays", "sequencing": "sequencing-based assays",
                "molecules": "imaging datasets with molecule positions",
                "negcontrol": "imaging datasets with negative controls"}


def has_molecules(dataset):
  """Whether the training data of a dataset has molecule positions (uns['transcripts'])."""
  return any((d / "temp" / "test_benchmark" / dataset / "train.anndata.zarr" / "uns" / "transcripts").exists()
             for d in run_dirs)


SUFFIX = "" if args.subset == "all" else f"_{args.subset}"
if args.subset != "all":
  if TRUE_MU:  # simulations: the assay of the base dataset (e.g. "Xenium kidney" -> Xenium)
    if args.subset not in ("imaging", "sequencing"):
      sys.exit("with --truth true_mu, --subset is imaging or sequencing (every imaging simulation has molecule positions)")
    imaging = scaled["dataset"].map(lambda d: SIM_BASES.get(sim_parts(d)[1], "").split(" ")[0] in IMAGING)
  else:
    scaled = scaled[~scaled["dataset"].str.match(r"(stpuppeteer|scdesign3)_")]
    imaging = scaled["assay"].isin(IMAGING)
  if args.subset == "imaging":
    scaled = scaled[imaging]
  elif args.subset == "sequencing":
    scaled = scaled[~imaging]
  elif args.subset == "molecules":
    with_mol = {d for d in scaled["dataset"].unique() if has_molecules(d)}
    scaled = scaled[imaging & scaled["dataset"].isin(with_mol)]
  print(f"subset {args.subset}: {scaled['dataset'].nunique()} datasets")

# --- runtime and memory, from Nextflow's trace ---------------------------------------------------
# A method's task is named `...:<method>_process (<dataset>/<method>/<variant>)`, where the variant
# is the paramset id, or `default` for a component without variants (as in the predictions' paths).
TIME_UNITS = {"ms": 1e-3, "s": 1, "m": 60, "h": 3600, "d": 86400}
MEM_UNITS = {"B": 1, "KB": 2 ** 10, "MB": 2 ** 20, "GB": 2 ** 30, "TB": 2 ** 40}


def parse_duration(text):
  """Seconds in a Nextflow duration such as '2.4s', '850ms' or '1h 3m 5s'."""
  parts = re.findall(r"([\d.]+)\s*(ms|s|m|h|d)", str(text))
  return sum(float(v) * TIME_UNITS[u] for v, u in parts) if parts else np.nan


def parse_memory(text):
  """Bytes in a Nextflow memory size such as '94.8 MB' or '2 GB'."""
  m = re.fullmatch(r"([\d.]+)\s*(B|KB|MB|GB|TB)?", str(text).strip())
  return float(m.group(1)) * MEM_UNITS[m.group(2) or "B"] if m else np.nan


def read_traces(paths):
  """Runtime (s) and peak memory (bytes) per dataset and method, from completed tasks."""
  found = []
  for path in paths:
    t = pd.read_csv(path, sep="\t", dtype=str)
    t = t[t["status"].isin(["COMPLETED", "CACHED"])]
    tag = t["name"].str.extract(r"_process \(([^/()]+)/([^/()]+)/([^/()]+)\)$")
    t = t.assign(dataset=tag[0], component=tag[1], variant=tag[2]).dropna(subset=["dataset"])
    found.append(t)
  if not found:
    return pd.DataFrame(columns=["dataset", "method", "realtime_s", "peak_rss_bytes"])
  t = pd.concat(found, ignore_index=True)
  t["method"] = np.where(t["variant"] == "default", t["component"], t["variant"])
  t["realtime_s"] = t["realtime"].map(parse_duration)
  t["peak_rss_bytes"] = t["peak_rss"].map(parse_memory)
  # of reruns of the same method on the same dataset, the newest counts (as for the predictions)
  t = t.sort_values("submit").drop_duplicates(["dataset", "method"], keep="last")
  return t[["dataset", "method", "realtime_s", "peak_rss_bytes"]]


if args.trace:
  trace_paths = [Path(p) for p in args.trace.split(",")]
else:
  trace_paths = [Path(p) for run_dir in run_dirs
                 for p in [run_dir / "trace.txt", *sorted((run_dir / "temp" / "results").glob("*/trace.txt"))]
                 if Path(p).exists()]
for p in trace_paths:
  print("trace:", p)
traces = read_traces(trace_paths)
resources = []
for board in ["reconstruction", "spillover"]:
  datasets = set(scaled.loc[scaled["board"] == board, "dataset"])
  t = traces[traces["dataset"].isin(datasets)]
  for meth, g in t.groupby("method"):
    resources.append({"board": board, "method": meth, "datasets": len(g),
                      "mean_realtime_s": g["realtime_s"].mean(), "max_realtime_s": g["realtime_s"].max(),
                      "mean_peak_rss_gb": g["peak_rss_bytes"].mean() / 2 ** 30,
                      "max_peak_rss_gb": g["peak_rss_bytes"].max() / 2 ** 30})
resources = pd.DataFrame(resources, columns=["board", "method", "datasets", "mean_realtime_s", "max_realtime_s",
                                             "mean_peak_rss_gb", "max_peak_rss_gb"])
kept_path = out_dir / f"runtime_memory{SUFFIX}.tsv"
if args.keep_resources and kept_path.exists():
  # the methods the traces don't cover keep their earlier rows; the traces' rows replace the others
  kept = pd.read_csv(kept_path, sep="\t")
  covered = set(zip(resources["board"], resources["method"]))
  kept = kept[[(b, m) not in covered for b, m in zip(kept["board"], kept["method"])]]
  print(f"runtime and memory kept from {kept_path} for {kept['method'].nunique()} methods", flush=True)
  resources = pd.concat([kept, resources], ignore_index=True) if not resources.empty else kept
if not resources.empty:
  resources.round(4).to_csv(out_dir / f"runtime_memory{SUFFIX}.tsv", sep="\t", index=False)

# --- figures -------------------------------------------------------------------------------------
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402
from matplotlib.transforms import ScaledTranslation  # noqa: E402

LABEL = {"mcv_poisson": "MCV Poisson", "mcv_knn15": "MCV, 15 neighbours", "spatial_contrast": "Spatial contrast",
         "within_type_contrast": "Within-type contrast", "marker_leakage": "Marker leakage",
         "own_marker_retention": "Own-marker retention", "cell_geometry": "Cell-cell geometry",
         "mcv_background": "MCV + background", "mcv_background_knn15": "MCV + bg., 15 nb.",
         "spatial_contrast_slope": "Contrast slope", "within_type_contrast_slope": "Within-type slope",
         "spatial_contrast_xsplit": "Contrast, cross-split", "within_type_contrast_xsplit": "Within-type, cross-split",
         "spatial_contrast_nmse": "Contrast error", "within_type_contrast_nmse": "Within-type error",
         "spatial_spectrum": "Spatial power spectrum", "spectrum_slope": "Spatial spectrum"}
COLOURED = ("marker_leakage", "own_marker_retention")  # the size of the contrast is too noisy for a direction
if args.contrast != "correlation":  # the calibration slope gives an unbiased direction (size above or below the true one)
  COLOURED += ("spatial_contrast", "within_type_contrast")
if args.spectrum:
  COLOURED += ("spectrum_slope",)
if args.contrast_metrics:
  COLOURED += ("spatial_contrast_slope", "within_type_contrast_slope", "spatial_contrast_nmse",
               "within_type_contrast_nmse", "spatial_spectrum")
ROW = 0.34  # row height (inches)
CELL = 0.9 * ROW  # the largest mark (inches)


def funkyrect(ax, x, y, value, color):
  """funkyheatmap's 'funkyrect' mark: a circle growing with the value up to 0.8, then a square whose
  corners get sharper up to 1 (as in funkyheatmap's score_to_funky_rectangle)."""
  if value >= 0.8:
    width = CELL
    radius = (0.9 - 0.8 * ((value - 0.8) / 0.2 / 2 + 0.5)) * CELL
  else:
    width = (value / 0.8 * 0.9 + 0.1) * CELL
    radius = width / 2
  # drawn in inches around the cell's centre, so that circles stay round
  tr = ax.figure.dpi_scale_trans + ScaledTranslation(x, y, ax.transData)
  ax.add_patch(FancyBboxPatch((-width / 2, -width / 2), width, width, boxstyle=f"round,pad=0,rounding_size={radius}",
                              transform=tr, facecolor=color, lw=0, zorder=3))


def cross(ax, x, y, color="#a0a0a0"):
  ax.text(x, y, "×", ha="center", va="center", fontsize=7, color=color, zorder=3)


def fmt_time(s):
  if pd.isna(s):
    return "n/a"
  if s < 60:
    return f"{s:.1f}s" if s < 10 else f"{s:.0f}s"
  if s < 3600:
    return f"{s / 60:.1f}m" if s < 600 else f"{s / 60:.0f}m"
  return f"{s / 3600:.1f}h"


def fmt_mem(gb):
  if pd.isna(gb):
    return "n/a"
  return f"{gb * 1024:.0f} MB" if gb < 1 else f"{gb:.1f} GB"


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
  if BY_LEAKAGE:  # leakage levels, in order
    assays = assays.sort_index(key=lambda a: a.map(leakage_value))
  elif TRUE_MU:  # each simulator's mean first, then its base datasets
    assays = assays.loc[sorted(assays.index, key=column_order)]
    sims = s.assign(sim=s["dataset"].map(simulator_of))
    by_sim = sims.groupby(["method", "sim", "metric"])["scaled"].mean().groupby(["method", "sim"]).mean().unstack()
    n_sim = sims.groupby("sim")["dataset"].nunique()
    n_sim = n_sim.loc[sorted(n_sim.index, key=column_order)]
    if len(n_sim) > 1:
      by_assay = pd.concat([by_sim.rename(columns=lambda c: f"{c} (all)"), by_assay], axis=1)
      assays = pd.concat([n_sim.rename(lambda c: f"{c} (all)"), assays])
  by_assay = by_assay[assays.index]
  ctl = [c for c in CONTROLS + ["original_counts"] if c in overall.index]
  methods = [m for m in overall.sort_values(ascending=False).index if m not in ctl]
  order = ["original_counts", "replicate_target", "true_expression", "perfect_denoising", "observed_counts", "no_denoising", "shuffled_denoising"]
  rows_ = methods + [c for c in order if c in ctl]
  table = pd.concat([overall.rename("overall"), by_metric, by_assay.add_prefix("assay: ")], axis=1).loc[rows_]
  res = resources[resources["board"] == board].set_index("method")
  if not res.empty:
    table = table.join(res[["mean_realtime_s", "mean_peak_rss_gb"]])
  table_out = table.join(seed_sd(s, metrics)) if TRUE_MU else table
  if TRUE_MU and not BY_LEAKAGE:  # the leakage levels, overall and per base dataset
    lv = s.assign(level=s["dataset"].map(level_label))
    per = lambda keys: lv.groupby(["method", *keys, "metric"])["scaled"].mean().groupby(["method", *keys]).mean()  # noqa: E731
    lev_key = lambda lev: (column_order(lev)[0], int(re.search(r"(\d+)%", lev).group(1)) if "%" in lev else -1)  # noqa: E731
    by_level = per(["level"]).unstack()
    by_level = by_level[sorted(by_level.columns, key=lev_key)]
    detail = per(["assay", "level"]).unstack(["assay", "level"])
    detail = detail[sorted(detail.columns, key=lambda c: (column_order(c[0]), lev_key(c[1])))]
    detail.columns = [f"{a}, {lev.split(' ', 1)[1]}" for a, lev in detail.columns]
    table_out = table_out.join(by_level.add_prefix("level: ")).join(detail.add_prefix("detail: "))
  table_out.round(4).to_csv(out_dir / f"leaderboard_{board}{SUFFIX}.tsv", sep="\t")
  for from_baseline in [False, True]:
    draw_board(board, title, subtitle, table, metrics, assays, direction, ctl, rows_, not res.empty, from_baseline)
  print(table.round(3).to_string())


def draw_board(board, title, subtitle, table, metrics, assays, direction, ctl, rows_, has_res, from_baseline):
  """One board. `from_baseline`: marks start at no denoising (0.5); scores below it are a small cross."""
  def size(v):  # the mark's value, 0 to 1
    return (v - 0.5) / 0.5 if from_baseline else v

  cols = metrics + [f"assay: {a}" for a in assays.index]
  grp = [0] * len(metrics) + [1] * len(assays)
  name_x, bar_x, bar_w = 0.1, 2.6, 1.1
  col_x = [bar_x + bar_w + 0.75 + 0.6 * i + 0.3 * g for i, g in enumerate(grp)]
  res_cols = ["mean_realtime_s", "mean_peak_rss_gb"] if has_res else []
  res_x = [col_x[-1] + 0.95 + 0.75 * i for i in range(len(res_cols))]
  fig_w = (res_x or col_x)[-1] + (0.8 if has_res else 1.4)
  top, bottom, gap = 5.4, 3.3 + 1.2 * has_res, 0.5
  n_rows = len(rows_) + gap
  fig = plt.figure(figsize=(fig_w, ROW * (top + n_rows + bottom)))
  ax = fig.add_axes([0, 0, 1, 1])
  ax.set_xlim(0, fig_w)
  ax.set_ylim(n_rows + bottom - 0.5, -top - 0.5)
  ax.axis("off")
  under, over, plain, green = plt.get_cmap("Blues"), plt.get_cmap("Oranges"), plt.get_cmap("Purples"), plt.get_cmap("Greens")
  resource_cmap = plt.get_cmap("YlOrBr")
  # resources: shade by rank on a log scale over the methods (darker is cheaper), as the scores (darker is better)
  shade = {}
  for c in res_cols:
    v = np.log10(table[c].clip(lower=1e-3))
    lo, hi = v.min(), v.max()
    shade[c] = (hi - v) / (hi - lo) if hi > lo else v * 0 + 0.5
  for i, meth in enumerate(rows_):
    is_c = meth in ctl
    y = i + (gap if is_c else 0)
    if i % 2 == 0:
      ax.add_patch(plt.Rectangle((0, y - 0.5), fig_w, 1, color="#f3f3f3", zorder=0, lw=0))
    label = {"original_counts": "training counts before spillover", "perfect_denoising": "held-out counts",
             "replicate_target": "replicate-informed target", "true_expression": "true expression",
             **({"perfect_denoising": "held-out counts (10% sample)"} if TRUE_MU else {})}.get(meth, meth.replace("_", " "))
    ax.text(name_x, y, label, va="center", ha="left", fontsize=9, color="#777777" if is_c else "#111111",
            style="italic" if is_c else "normal")
    val = table.loc[meth, "overall"]
    ax.add_patch(plt.Rectangle((bar_x, y - 0.3), bar_w, 0.6, color="#e4e4e4", lw=0, zorder=1))
    ax.add_patch(plt.Rectangle((bar_x, y - 0.3), bar_w * max(size(val), 0), 0.6, color="#9a9a9a" if is_c else "#4a4a4a",
                               lw=0, zorder=2))
    ax.text(bar_x + bar_w + 0.06, y, f"{val:.2f}", va="center", ha="left", fontsize=7.5, color="#333333")
    if from_baseline and val < 0.5:
      cross(ax, bar_x + 0.06, y, "#777777")
    for j, col in enumerate(cols):
      val = table.loc[meth, col]
      if pd.isna(val):
        ax.text(col_x[j], y, "n/a", ha="center", va="center", fontsize=6, color="#999999")
        continue
      if grp[j] == 1:
        cmap = green
      elif col in COLOURED:
        dv = direction.loc[meth, col] if meth in direction.index else 0
        cmap = under if dv < -0.2 else over if dv > 0.2 else plain
      else:
        cmap = plain
      v = size(val)
      if v < 0:
        cross(ax, col_x[j], y)
      else:
        funkyrect(ax, col_x[j], y, v, cmap(0.3 + 0.7 * v))
    for j, c in enumerate(res_cols):
      val = table.loc[meth, c] if c in table.columns else np.nan
      if pd.isna(val):
        ax.text(res_x[j], y, "n/a", ha="center", va="center", fontsize=6, color="#999999")
        continue
      ax.add_patch(FancyBboxPatch((res_x[j] - 0.3, y - 0.33), 0.6, 0.66, boxstyle="round,pad=0,rounding_size=0.08",
                                  mutation_aspect=1 / ROW, facecolor=resource_cmap(0.05 + 0.45 * shade[c][meth]),
                                  lw=0, zorder=2))
      ax.text(res_x[j], y, fmt_time(val) if c == "mean_realtime_s" else fmt_mem(val), ha="center", va="center",
              fontsize=7, color="#222222", zorder=3)
  hy = -0.75
  ax.text(name_x, hy, "Method", fontsize=9, fontweight="bold", va="bottom")
  ax.text(bar_x, hy, "Overall", fontsize=9, fontweight="bold", va="bottom")
  labels = [LABEL.get(m, m.replace("_", " ").capitalize()) for m in metrics] + [f"{a} ({n})" for a, n in assays.items()]
  for x, lab in zip(col_x + res_x, labels + ["Runtime", "Peak memory"][:len(res_cols)]):
    ax.text(x - 0.05, hy, lab, rotation=45, fontsize=8, ha="left", va="bottom", rotation_mode="anchor")
  ax.text(name_x, -top + 0.2, title, fontsize=12, fontweight="bold", va="center")
  if from_baseline:
    subtitle = subtitle + " Marks start at no denoising; × is below it."
  ax.text(name_x, -top + 0.9, subtitle,
          fontsize=8, color="#555555", va="center")
  ly = n_rows + 0.2
  groups = [("Metrics", col_x[0], col_x[len(metrics) - 1], plain(0.8)),
            (COLUMN_GROUP, col_x[len(metrics)], col_x[-1], green(0.8))]
  if has_res:
    groups.append(("Resources", res_x[0], res_x[-1], resource_cmap(0.6)))
  for lab, x0, x1, color in groups:
    ax.plot([x0 - 0.25, x1 + 0.25], [ly, ly], color=color, lw=3, solid_capstyle="butt")
    ax.text(x0 - 0.25, ly + 0.55, lab, fontsize=8, color=color, va="center")
  # legend of the marks
  lx, legy = name_x + 0.05, ly + 1.55
  ax.text(lx, legy, "Score:", fontsize=7.5, color="#555555", va="center")
  steps = [0.4, 0.5, 0.625, 0.75, 0.875, 1.0] if from_baseline else [0, 0.2, 0.4, 0.6, 0.8, 1.0]
  for k, v in enumerate(steps):
    x = lx + 0.75 + 0.45 * k
    if size(v) < 0:
      cross(ax, x, legy)
    else:
      funkyrect(ax, x, legy, size(v), plain(0.3 + 0.7 * size(v)))
    ax.text(x, legy + 0.75, f"<0.5" if from_baseline and v < 0.5 else f"{v:g}", fontsize=6.5, color="#555555",
            ha="center", va="center")
  ax.text(lx + 0.75 + 0.45 * len(steps), legy,
          f"Marker metrics: blue below the {TRUTH[1]} on average (foreign or own markers removed),\n"
          "orange above (leakage added, own markers inflated), purple mixed."
          + (f"\nContrast{' and spectrum' if args.spectrum else ''}: blue smaller than the true contrast "
             "(over-smoothed), orange larger (noise kept)." if args.contrast != "correlation" or args.spectrum else ""), fontsize=7.5, color="#555555", va="center")
  if has_res:
    ax.text(name_x, legy + 1.5, "Resources: mean per dataset of each method's task (wall time and peak memory "
            "from Nextflow's trace; CPU memory only), on crops " + ("(the Xenium kidney simulations on a machine with an "
            "H100 GPU, the others on one with an RTX 5070 Ti)" if TRUE_MU else "on one machine with an H100 GPU") + ". Darker is less.",
            fontsize=7.5, color="#555555", va="center")
  name = f"leaderboard_{board}{SUFFIX}" + ("_from_baseline" if from_baseline else "")
  # tight: long notes are not cut off at the right edge
  fig.savefig(out_dir / f"{name}.png", dpi=300, bbox_inches="tight", pad_inches=0.15)
  fig.savefig(out_dir / f"{name}.svg", bbox_inches="tight", pad_inches=0.15)
  plt.close(fig)


n_rec = scaled.loc[scaled.board == "reconstruction", "dataset"].nunique()
n_sp = scaled.loc[scaled.board == "spillover", "dataset"].nunique()
n_metrics = sum(m in set(scaled["metric"]) for m in METRICS)
TRUTH = ("the replicate-informed held-out target (experimental)", "replicate-informed target") if REPLICATE else \
  ("each cell's held-out molecules", "held-out counts")
ON = f" ({SUBSET_TITLE[args.subset]})" if args.subset != "all" else ""
NOTE = ""
if TRUE_MU:
  n_seeds = scaled["dataset"].str.extract(r"_seed(\d+)", expand=False).nunique()
  n_base = scaled["dataset"].map(lambda d: sim_parts(d)[:2]).nunique()
  NOTE = (f"\nSimulations ({', '.join(sorted(set(scaled['dataset'].map(simulator_of)), key=column_order))}) on {n_base} "
          f"base datasets, {n_seeds} seeds" + (" and the leakage levels" if scaled["dataset"].str.contains("_leak").any() else "") + " averaged. "
          "The held-out counts are a 10% sample of the cell, not the ideal.")
  TRUTH = ("the simulation's true expression, true_mu, at the held-out depth", "true expression")
  ON = " (simulated truth" + (f", {SUBSET_TITLE[args.subset]})" if args.subset != "all" else ")")
  n_rec = f"{n_rec} simulated"
  n_sp = f"{n_sp} simulated"
board_figure("reconstruction", "Reconstruction: recover the data from a subsample of it" + ON,
             f"{n_rec} datasets. Truth: {TRUTH[0]}, for all {n_metrics} metrics. "
             f"Scaled per dataset: shuffled 0, no denoising 0.5, {TRUTH[1]} 1." + NOTE)
board_figure("spillover", "Spillover removal: denoise counts with 20% of molecules moved to neighbours" + ON,
             f"{n_sp} datasets with simulated spillover in the training counts. Truth: {TRUTH[0]} "
             f"(never spilled). Scaled: shuffled 0, no denoising 0.5, {TRUTH[1]} 1." + NOTE)
