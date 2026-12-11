# /// script
# requires-python = ">=3.10"
# dependencies = ["lamindb==2.12.2", "pyyaml", "pyarrow", "zarr>=3"]
# ///
"""Per-cell background from negative-control counts, for the cells of the processed datasets of a run.

    uv run scripts/run_benchmark/negcontrol_background.py <run dir>[,<run dir>...] [<out dir>]

The background of cell i is the expected number of false detections of one gene's probe in it,

    f_i = n_probe_i / (number of negative-control probe species) + n_code_i / (number of unused codes),

with n_probe_i the cell's negative-control probe molecules and n_code_i its molecules of codes that
no gene uses (negative-control and unassigned codewords for Xenium, false codes for CosMx). It is the
same for all genes (neither assay documents per-gene rates). `score_boards.py --subset negcontrol`
uses it for the background-aware MCV (docs/background_mcv.md).

Newly cropped datasets carry `obs['negcontrol_background']` already (`negative_controls` in
crop_datasets.yaml; process_dataset keeps it in the solution). This script recovers it for datasets
processed before that: it reads the negative-control columns of the full table (LaminDB artifact,
anonymous read) and takes the rows of the crop's cells (obs names `cell_<row>`); for the hosted
test datasets (`HOSTED` below), whose cells keep their ids, the table of the dataset in the run's
`resources_test/common/<id>/`. One file `<out dir>/<dataset>.tsv` (obs name, background) per dataset
(datasets with spillover use that of their dataset). Default out dir: resources_test/common/negcontrol.
"""

import argparse
import os
import re
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml
import zarr

ROOT = Path(__file__).resolve().parents[2]
SPECS = {s["id"]: s for s in yaml.safe_load((ROOT / "scripts" / "create_test_resources" / "crop_datasets.yaml").read_text())["datasets"]
         if "negative_controls" in s}
# hosted test datasets (resources_test/common/<id>/dataset.spatialdata.zarr): same panels as
# xenium_mouse_brain_rep* (10x Xenium mouse brain, 248 genes) and xenium_human_lung_fibrosis (Vannan et al.)
HOSTED = {
  "mouse_brain_xenium": {"probe": ["control_probe_counts"], "probe_species": 27,
                         "code": ["control_codeword_counts"], "code_species": 41},
  "vannan2025_lung_xenium": {"probe": ["control_probe_counts"], "probe_species": 20,
                             "code": ["control_codeword_counts", "unassigned_codeword_counts"], "code_species": 178},
}


def background(obs, nc):
  """f_i from the negative-control columns of `obs` (a DataFrame) and the species numbers in `nc`."""
  f = np.zeros(len(obs))
  for kind in ["probe", "code"]:
    f += sum(np.asarray(obs[c], dtype=float) for c in nc[kind]) / nc[f"{kind}_species"]
  return f


def artifact_obs(uid):
  """The obs of the table of a SpatialData artifact (or of an AnnData artifact) on LaminDB."""
  import lamindb as ln

  artifact = ln.DB("openproblems-bio/openproblems-staging").Artifact.get(uid)
  if artifact.otype != "SpatialData":
    return artifact.load().obs
  fs, root = artifact.path.fs, artifact.path.path.rstrip("/")
  with tempfile.TemporaryDirectory() as tmp:
    fs.get(f"{root}/tables/table/obs", f"{tmp}/obs", recursive=True)
    return ad.io.read_elem(zarr.open_group(f"{tmp}/obs", mode="r"))


def local_obs(path):
  return ad.io.read_elem(zarr.open_group(str(path), mode="r"))


if __name__ == "__main__":
  parser = argparse.ArgumentParser()
  parser.add_argument("run_dirs", help="run directories, comma-separated")
  parser.add_argument("out_dir", nargs="?", default=str(ROOT / "resources_test" / "common" / "negcontrol"))
  args = parser.parse_args()
  out = Path(args.out_dir)
  out.mkdir(parents=True, exist_ok=True)
  cache = {}
  for run_dir in [Path(p) for p in args.run_dirs.split(",")]:
    base = run_dir / "temp" / "test_benchmark"
    for d in sorted(os.listdir(base)) if base.exists() else []:
      if re.search(r"_spillover\d+$", d) or not (base / d / "solution.anndata.zarr").exists() or (out / f"{d}.tsv").exists():
        continue
      names = pd.Index(local_obs(base / d / "solution.anndata.zarr" / "obs").index.astype(str))
      if d in HOSTED:
        full = local_obs(run_dir / "resources_test" / "common" / d / "dataset.spatialdata.zarr" / "tables" / "table" / "obs")
        full.index = full.index.astype(str)
        f = background(full.loc[names], HOSTED[d])
        source = f"resources_test/common/{d}"
      else:
        spec = next((s for i, s in SPECS.items() if d == i or d.startswith(i + "_")), None)
        if spec is None:
          continue
        if spec["id"] not in cache:
          cache[spec["id"]] = artifact_obs(spec["uid"])
        full = cache[spec["id"]]
        rows = np.array([int(n.removeprefix("cell_")) for n in names])
        # check the rows against the crop's cell ids, where the crop is there
        crop = run_dir / "resources_test" / "common" / "cropped" / d / "dataset.spatialdata.zarr" / "tables" / "table" / "obs"
        if crop.exists() and "cell_id" in full:
          c = local_obs(crop)
          ok = np.asarray(full["cell_id"].astype(str))[[int(n.removeprefix("cell_")) for n in c.index]] == c["cell_id"].astype(str)
          assert ok.all(), f"{d}: rows do not match the crop's cell ids"
        f = background(full.iloc[rows], spec["negative_controls"])
        source = f"{spec['id']} ({spec['uid']})"
      pd.DataFrame({"negcontrol_background": f}, index=names).rename_axis("obs_name").to_csv(out / f"{d}.tsv", sep="\t")
      print(f"{d}: {len(f)} cells, background per gene and cell: mean {f.mean():.3g}, median {np.median(f):.3g} (from {source})",
            flush=True)
