# /// script
# requires-python = ">=3.10"
# dependencies = ["lamindb==2.12.2", "pyyaml", "pyarrow"]
# ///
"""Crop the datasets listed in crop_datasets.yaml into test datasets.

For every section of every dataset, the `n_obs` cells nearest to a point in the inner half of the
section are kept (sections with fewer cells are kept whole). AnnData artifacts are read lazily:
only the coordinates, the section and label columns and the kept rows of the counts. For
SpatialData artifacts, the table (`table`, default "table") is read, and the dataset metadata comes
from the attributes of the store. Per dataset, `layer` (default "counts") names the counts and
`label_column` (default "cell_type") the cell type labels, if any, and `extra_layers` (default none)
further layers to keep in the crop (e.g. `true_mu`, the true expression of a simulation). With
`negative_controls`, the crop keeps `obs['negcontrol_background']`, the expected false detections
of one gene per cell (see crop_datasets.yaml). Each crop is written to
`resources_test/common/cropped/<id>_<section>/dataset.h5ad`, or, for a SpatialData artifact with
molecule positions (`points/transcripts`, e.g. Xenium), to `dataset.spatialdata.zarr` with the
table and the molecules of the crop: those of the kept cells, and those in no cell that lie within
the kept cells' bounding box. Crops that exist already are skipped, and a crop that fails is
reported but does not stop the others.

With `--full`, every section is kept whole instead (for the full runs; process_dataset crops
sections of more than 30,000 observations to a contiguous patch), written to `--out-dir` (default
`temp/full_datasets`) with a `state.yaml` per dataset (`id`, `output_dataset`) that the
process_datasets workflow reads, e.g. to run them locally. The full runs on de.NBI use the common
datasets in LaminDB instead (scripts/create_resources/process_datasets.py).

    uv run scripts/create_test_resources/crop_datasets.py [--only <id> ...]
    uv run scripts/create_test_resources/crop_datasets.py --full [--out-dir <dir>] [--only <id> ...]
"""

import argparse
import json
import re
import shutil
import tempfile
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
parser.add_argument("--full", action="store_true",
                    help="Keep every section whole (full datasets) and write a state.yaml per dataset.")
parser.add_argument("--out-dir", type=Path, help="Output directory (default resources_test/common/cropped, "
                    "or temp/full_datasets with --full).")
args = parser.parse_args()
if args.out_dir:
  OUT_DIR = args.out_dir.resolve()
elif args.full:
  OUT_DIR = ROOT / "temp" / "full_datasets"


def crop_indices(coords, n_obs, seed=0):
  """The n_obs cells nearest to a random point in the inner half of the section."""
  if n_obs is None or coords.shape[0] <= n_obs:
    return np.arange(coords.shape[0])
  d = np.linalg.norm(coords - np.median(coords, axis=0), axis=1)
  rng = np.random.RandomState(seed)
  centre = coords[rng.choice(np.where(d <= np.quantile(d, 0.5))[0])]
  return np.argpartition(np.linalg.norm(coords - centre, axis=1), n_obs - 1)[:n_obs]


def as_str(values):
  return np.asarray(values).astype(str)


def read_spatialdata_table(artifact, table):
  """The table of a SpatialData artifact (downloaded, in memory) and the dataset metadata of the store."""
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


def download_points(artifact, dest):
  """Download `points/transcripts` of a SpatialData artifact to `dest`; False if it has none."""
  fs, root = artifact.path.fs, artifact.path.path.rstrip("/")
  if not fs.exists(f"{root}/points/transcripts"):
    return False
  fs.get(f"{root}/points/transcripts", str(dest), recursive=True)
  return True


def write_spatialdata_crop(crop, points_dir, cell_ids, all_cell_ids, out):
  """Write the crop as a SpatialData store: `tables/table` and the molecules of the crop."""
  import pandas as pd

  import pyarrow.dataset as pads

  # the molecule positions times the scale of the points (e.g. µm to pixels in the stores of
  # openproblems-bio/datasets) are in the coordinates of the table; the crop keeps them unscaled,
  # with the same transformation
  scale = 1.0
  for meta in ["zarr.json", ".zattrs"]:
    if (points_dir / meta).exists():
      found = json.loads((points_dir / meta).read_text())
      for tr in found.get("attributes", found).get("coordinateTransformations", []):
        if tr.get("type") == "scale":
          scale = float(tr["scale"][0])
  xy = crop.obsm["spatial"] / scale
  # only read the molecules near the crop (a margin of 10% of its size for the kept cells' own
  # molecules), so that stores with molecules of many sections need not fit in memory
  margin = 0.1 * max(np.ptp(xy[:, 0]), np.ptp(xy[:, 1]))
  ds = pads.dataset(str(points_dir / "points.parquet"), format="parquet")
  near = ((pads.field("x") >= xy[:, 0].min() - margin) & (pads.field("x") <= xy[:, 0].max() + margin)
          & (pads.field("y") >= xy[:, 1].min() - margin) & (pads.field("y") <= xy[:, 1].max() + margin))
  if "section_id" in ds.schema.names and "section_id" in crop.obs:
    near = near & pads.field("section_id").isin(sorted(set(crop.obs["section_id"].astype(str))))
  tx = ds.to_table(filter=near).to_pandas()
  tx_cells = tx["cell_id"].astype(str)
  in_crop = tx_cells.isin(set(cell_ids))
  in_box = tx["x"].between(xy[:, 0].min(), xy[:, 0].max()) & tx["y"].between(xy[:, 1].min(), xy[:, 1].max())
  if not in_crop.any():  # e.g. a section without molecule positions: the caller writes the table only
    return 0
  tx = tx[in_crop | (~tx_cells.isin(set(all_cell_ids)) & in_box)]
  tmp = out.with_name(out.name + ".tmp")
  shutil.rmtree(tmp, ignore_errors=True)
  (tmp / "tables").mkdir(parents=True)
  crop.write_zarr(tmp / "tables" / "table")
  (tmp / "points" / "transcripts").mkdir(parents=True)
  tx.reset_index(drop=True).to_parquet(tmp / "points" / "transcripts" / "points.parquet")
  for meta in ["zarr.json", ".zattrs"]:  # the encoding and coordinate transformation of the points
    if (points_dir / meta).exists():
      shutil.copy(points_dir / meta, tmp / "points" / "transcripts" / meta)
  attrs = {k: v for k, v in crop.uns.items() if k.startswith("dataset_")}
  (tmp / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": attrs},
                                             default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
  tmp.rename(out)
  return len(tx)


db = ln.DB("openproblems-bio/openproblems-staging")
done, failed = [], []
for spec in CONFIG["datasets"]:
  if args.only and spec["id"] not in args.only:
    continue
  if spec.get("full_only") and not args.full:  # full datasets of the hosted test datasets
    continue
  n_obs = None if args.full else spec.get("n_obs", CONFIG["n_obs"])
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
    # molecule positions, for SpatialData artifacts that have them
    points_tmp = Path(tempfile.mkdtemp())
    has_points = artifact.otype == "SpatialData" and download_points(artifact, points_tmp / "transcripts")
    all_cell_ids = as_str(acc.obs["cell_id"][:]) if has_points and "cell_id" in acc.obs.keys() else None
    # expected false detections of one gene per cell, from the negative controls (crop_datasets.yaml)
    negcontrol = None
    if "negative_controls" in spec:
      nc = spec["negative_controls"]
      negcontrol = sum(sum(np.asarray(acc.obs[c][:], dtype=float) for c in nc[kind]) / nc[f"{kind}_species"]
                       for kind in ["probe", "code"])
    if has_points and all_cell_ids is None:
      print("   molecule positions not used: the table has no `cell_id` column", flush=True)
      has_points = False
  except Exception as e:
    failed.append(f"{spec['id']}: {type(e).__name__}: {e}")
    print(f"   FAILED: {e}", flush=True)
    continue

  for section in np.unique(sections):
    # a dataset with one section keeps its id
    suffix = re.sub(r"[^A-Za-z0-9]+", "_", section).strip("_").lower()
    dataset_id = spec["id"] if len(np.unique(sections)) == 1 else f"{spec['id']}_{suffix}"
    out = OUT_DIR / dataset_id / ("dataset.spatialdata.zarr" if has_points else "dataset.h5ad")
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
      if has_points:
        obs["cell_id"] = all_cell_ids[idx]
      if negcontrol is not None:
        obs["negcontrol_background"] = negcontrol[idx]
      extra = {name: acc.layers[name][idx] for name in spec.get("extra_layers", [])}
      crop = ad.AnnData(layers={"counts": counts, **extra}, obs=obs, obsm={"spatial": coords[idx]})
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
      n_tx = write_spatialdata_crop(crop, points_tmp / "transcripts", all_cell_ids[idx], all_cell_ids, out) if has_points else 0
      if n_tx:
        positions = f", {n_tx} molecules with positions"
      else:
        out = out.with_name("dataset.h5ad")
        positions = ", no molecule positions" if has_points else ""
        if out.exists():
          print(f"   {dataset_id}: exists", flush=True)
          continue
        crop.write_h5ad(out)
      if args.full:  # the state file that the process_datasets workflow reads, as Viash publishes them
        (out.parent / "state.yaml").write_text(f"id: {dataset_id}\noutput_dataset: !file {out.name}\n")
      done.append(dataset_id)
      print(f"   {dataset_id}: {crop.n_obs} cells x {crop.n_vars} genes{positions}", flush=True)
    except Exception as e:
      failed.append(f"{dataset_id}: {type(e).__name__}: {e}")
      print(f"   {dataset_id}: FAILED: {e}", flush=True)

  shutil.rmtree(points_tmp, ignore_errors=True)

print(f">> {'Wrote' if args.full else 'Cropped'} {len(done)} datasets" + (f", {len(failed)} failed:\n  " + "\n  ".join(failed) if failed else ""))
