# /// script
# requires-python = ">=3.10"
# dependencies = ["lamindb==2.12.2", "pyyaml"]
# ///
"""Crop the datasets listed in crop_datasets.yaml into test datasets.

For every section of every dataset, the `n_obs` cells nearest to a point in the inner half of the
section are kept (sections with fewer cells are kept whole). AnnData artifacts are read lazily:
only the coordinates, the section and label columns and the kept rows of the counts. For
SpatialData artifacts, the table (`table`, default "table") is read, and the dataset metadata comes
from the attributes of the store. Per dataset, `layer` (default "counts") names the counts and
`label_column` (default "cell_type") the cell type labels, if any. Each crop is written to `resources_test/common/cropped/<id>_<section>/dataset.h5ad`;
crops that exist already are skipped, and a crop that fails is reported but does not stop the others.

    uv run scripts/create_test_resources/crop_datasets.py [--only <id> ...]
"""

import argparse
import re
from pathlib import Path

import anndata as ad
import lamindb as ln
import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[2]
CONFIG = yaml.safe_load((Path(__file__).with_suffix(".yaml")).read_text())
OUT_DIR = ROOT / "resources_test" / "common" / "cropped"

parser = argparse.ArgumentParser()
parser.add_argument("--only", nargs="*", help="Only crop these dataset ids.")
args = parser.parse_args()


def crop_indices(coords, n_obs, seed=0):
  """The n_obs cells nearest to a random point in the inner half of the section."""
  if coords.shape[0] <= n_obs:
    return np.arange(coords.shape[0])
  d = np.linalg.norm(coords - np.median(coords, axis=0), axis=1)
  rng = np.random.RandomState(seed)
  centre = coords[rng.choice(np.where(d <= np.quantile(d, 0.5))[0])]
  return np.argpartition(np.linalg.norm(coords - centre, axis=1), n_obs - 1)[:n_obs]


def as_str(values):
  return np.asarray(values).astype(str)


def read_spatialdata_table(artifact, table):
  """The table of a SpatialData artifact (downloaded, in memory) and the dataset metadata of the store."""
  import json
  import tempfile

  fs, root = artifact.path.fs, artifact.path.path.rstrip("/")
  with tempfile.TemporaryDirectory() as tmp:
    fs.get(f"{root}/tables/{table}", f"{tmp}/table", recursive=True)
    attrs = {}
    for meta in ["zarr.json", ".zattrs"]:
      if fs.exists(f"{root}/{meta}"):
        found = json.loads(fs.cat_file(f"{root}/{meta}"))
        attrs.update(found.get("attributes", found))
    adata = ad.read_zarr(f"{tmp}/table")
  uns = {k: v for k, v in {**attrs, **dict(adata.uns)}.items() if k.startswith("dataset_")}
  return adata, uns


db = ln.DB("openproblems-bio/openproblems-staging")
done, failed = [], []
for spec in CONFIG["datasets"]:
  if args.only and spec["id"] not in args.only:
    continue
  n_obs = spec.get("n_obs", CONFIG["n_obs"])
  print(f">> {spec['id']} ({spec['uid']})", flush=True)
  try:
    artifact = db.Artifact.get(spec["uid"])
    if artifact.otype == "SpatialData":
      acc, uns = read_spatialdata_table(artifact, spec.get("table", "table"))
    else:
      acc = artifact.open()
      uns = {k: acc.uns[k] for k in acc.uns.keys() if k.startswith("dataset_")}
    coords = np.asarray(acc.obsm["spatial"][:], dtype=float)[:, :2]
    column = spec.get("section_column")
    sections = as_str(acc.obs[column][:]) if column and column in acc.obs.keys() else np.full(coords.shape[0], "all")
    var = acc.var if hasattr(acc.var, "columns") else acc.var.to_pandas()
    var_names = [str(x) for x in (var["feature_name"] if "feature_name" in var else var.index)]
    label = spec.get("label_column", "cell_type")
    cell_type = as_str(acc.obs[label][:]) if label in acc.obs.keys() else None
    layer = acc.layers[spec.get("layer", "counts")]
  except Exception as e:
    failed.append(f"{spec['id']}: {type(e).__name__}: {e}")
    print(f"   FAILED: {e}", flush=True)
    continue

  for section in np.unique(sections):
    # a dataset with one section keeps its id
    suffix = re.sub(r"[^A-Za-z0-9]+", "_", section).strip("_").lower()
    dataset_id = spec["id"] if len(np.unique(sections)) == 1 else f"{spec['id']}_{suffix}"
    out = OUT_DIR / dataset_id / "dataset.h5ad"
    if out.exists():
      print(f"   {dataset_id}: exists", flush=True)
      continue
    try:
      in_section = np.where(sections == section)[0]
      idx = np.sort(in_section[crop_indices(coords[in_section], n_obs)])
      counts = layer[idx]
      obs = {"section_id": sections[idx]}
      if cell_type is not None:
        obs["cell_type"] = cell_type[idx]
      crop = ad.AnnData(layers={"counts": counts}, obs=obs, obsm={"spatial": coords[idx]})
      crop.obs_names = [f"cell_{i}" for i in idx]
      crop.var_names = var_names
      crop.uns.update(uns)
      crop.uns["dataset_id"] = dataset_id
      name = uns.get("dataset_name", spec["id"])
      where = "" if len(np.unique(sections)) == 1 else f", section {section}"
      what = f"crop of {len(idx)} cells" if len(idx) < len(in_section) else f"all {len(idx)} cells"
      crop.uns["dataset_name"] = f"{name}{where} ({what})"
      crop.uns["dataset_assay"] = spec.get("assay", "")
      out.parent.mkdir(parents=True, exist_ok=True)
      crop.write_h5ad(out)
      done.append(dataset_id)
      print(f"   {dataset_id}: {crop.n_obs} cells x {crop.n_vars} genes", flush=True)
    except Exception as e:
      failed.append(f"{dataset_id}: {type(e).__name__}: {e}")
      print(f"   {dataset_id}: FAILED: {e}", flush=True)

print(f">> Cropped {len(done)} datasets" + (f", {len(failed)} failed:\n  " + "\n  ".join(failed) if failed else ""))
