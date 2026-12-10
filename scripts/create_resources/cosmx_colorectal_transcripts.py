# /// script
# requires-python = ">=3.10"
# dependencies = ["lamindb==2.12.2", "h5py", "pandas", "pyarrow", "numpy"]
# ///
"""Add molecule positions to the CosMx colorectal cancer dataset (Crowell et al. 2025).

The LaminDB artifact `4KawUGShluIXdEDl0000` (hackathon/spatial_perturbation/colorectal_cancer_atlas)
has the counts of 2,000 genes for 6 sections, but no molecule positions. The positions are in the
authors' Napari bundles on Zenodo, one `targets.hdf5` per slide (CC BY 4.0):

  slide 12 (section 120)       10.5281/zenodo.15585754  12-targets.hdf5.gz (truncated, see below)
  slide 21 (section 210)       10.5281/zenodo.15556207  targets.hdf5.gz
  slide 22 (section 221)       10.5281/zenodo.15555405  targets.hdf5.gz
  slide 23 (sections 231, 232) 10.5281/zenodo.15552301  targets.hdf5.gz
  slide 24 (section 242)       10.5281/zenodo.17927477  targets.hdf5.gz

and the placement of each field of view (FOV) in the flat files, 10.5281/zenodo.15550908
(`<slide>.zip`, `positions.csv.gz`).

Each molecule has its FOV, its position in the FOV in pixels and the id of its cell in that FOV
(0 outside cells). The cell ids of the table are `c_<slide within run>_<fov>_<cell>`, e.g.
`c_3_1_1` for cell 1 in FOV 1 of slide 23. Positions are converted to the table's coordinates:
global pixels (x = FOV x + local x, y = FOV y - local y), times the pixel size (0.12028 µm), which
matches the table's cell centres. Molecules outside cells are kept (DenoIST estimates the background
from them). Only the table's 2,000 genes are kept; negative probes, false codes and other genes are
counted and dropped.

The file of slide 12 on Zenodo is incomplete: its md5 matches the record, but the gzip stream ends
early and the HDF5 file inside is 27.6 of 57.3 GB, without its metadata. Section 120 therefore has
no molecule positions; the other five sections have them.

Step 1, per slide (writes <out>/parts/<section>.parquet and <out>/stats_<slide>.json):
    uv run scripts/create_resources/cosmx_colorectal_transcripts.py slide \\
      --slide 23 --targets targets.hdf5 --positions positions.csv.gz --out cosmx_tx
Step 2, the SpatialData store (the table, with `obs['cell_id']`, and `points/transcripts`):
    uv run scripts/create_resources/cosmx_colorectal_transcripts.py assemble --out cosmx_tx
Then upload with scripts/upload_dataset.py (--max_obs 3000000).
"""

import argparse
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

UID = "4KawUGShluIXdEDl0000"
PX_UM = 0.12028  # µm per pixel; checked against positions.csv.gz (x_global_mm / x_global_px)

parser = argparse.ArgumentParser()
parser.add_argument("step", choices=["slide", "assemble"])
parser.add_argument("--slide", help="slide id, e.g. 23")
parser.add_argument("--targets", help="the slide's targets.hdf5 (decompressed)")
parser.add_argument("--positions", help="the slide's positions.csv.gz (FOV placement)")
parser.add_argument("--out", required=True)
args = parser.parse_args()
out = Path(args.out)


def load_table():
  """The table of the LaminDB artifact (counts, coordinates, obs, var, uns), cached in <out>/table.h5ad."""
  import anndata as ad

  cache = out / "table.h5ad"
  if cache.exists():
    return ad.read_h5ad(cache)
  import lamindb as ln

  acc = ln.DB("openproblems-bio/openproblems-staging").Artifact.get(UID).open()
  obs = pd.DataFrame({k: np.asarray(acc.obs[k][:]) for k in acc.obs.keys() if k != "_index"}, index=np.asarray(acc.obs_names).astype(str))
  var = acc.var if hasattr(acc.var, "columns") else acc.var.to_pandas()
  uns = {k: acc.uns[k] for k in acc.uns.keys() if k.startswith("dataset_")}
  adata = ad.AnnData(obs=obs, var=pd.DataFrame(index=np.asarray(var.index).astype(str)),
                     layers={"counts": acc.layers["counts"][:]}, obsm={"spatial": np.asarray(acc.obsm["spatial"][:])}, uns=uns)
  adata.var["feature_name"] = np.asarray(var["feature_name"]).astype(str)
  # cell ids repeat between sections of different slides (e.g. c_2_* in 120 and 221)
  adata.obs["cell_id"] = adata.obs["section_id"].astype(str) + ":" + adata.obs["source_cell_id"].astype(str)
  out.mkdir(parents=True, exist_ok=True)
  adata.write_h5ad(cache)
  return adata


def decode(group):
  """A dictionary-encoded string column of the Napari targets table: (codes, dictionary)."""
  d = group["dictionary"]
  data = d["data"][:].tobytes().decode()
  starts = d["indices"][:]  # start offsets of each string
  ends = np.concatenate([starts[1:], [len(data)]])
  return group["indices"]["data"][:], np.array([data[s:e] for s, e in zip(starts, ends)])


if args.step == "slide":
  import h5py

  table = load_table()
  rep = args.slide[1]
  cells = table.obs[["section_id", "source_cell_id"]].astype(str)
  cells = cells[cells["source_cell_id"].str.startswith(f"c_{rep}_")]
  # the sections of this slide: those whose run (first digit) and slide (second digit) match
  cells = cells[cells["section_id"].str[:2] == args.slide]
  fov_of = cells["source_cell_id"].str.split("_").str[2].astype(int)
  section_of_fov = pd.Series(cells["section_id"].values, index=fov_of.values).groupby(level=0).agg(lambda s: s.mode()[0])
  print(f">> Slide {args.slide}: sections {sorted(cells['section_id'].unique())}, {len(cells)} cells, {len(section_of_fov)} FOVs", flush=True)

  cols = h5py.File(args.targets, "r")["table/columns"]
  codes, genes = decode(cols["target"])
  n = len(codes)
  gene_counts = np.bincount(codes, minlength=len(genes))
  is_neg = np.char.startswith(genes.astype(str), "Negative") | np.char.startswith(genes.astype(str), "NegPrb")
  is_false = np.char.startswith(genes.astype(str), "FalseCode") | np.char.startswith(genes.astype(str), "SystemControl")
  keep_gene = np.isin(genes, table.var["feature_name"].values)
  stats = {
    "slide": args.slide, "molecules": int(n),
    "negative_probes": int(gene_counts[is_neg].sum()), "false_codes": int(gene_counts[is_false].sum()),
    "other_genes": int(gene_counts[~keep_gene & ~is_neg & ~is_false].sum()), "kept_genes": int(keep_gene.sum()),
  }
  print(f">> {n} molecules; {stats['negative_probes']} negative probes, {stats['false_codes']} false codes, "
        f"{stats['other_genes']} of other genes ({len(genes)} targets, {keep_gene.sum()} of the table's genes)", flush=True)

  fov = cols["fov/data"][:]
  sel = keep_gene[codes] & np.isin(fov, section_of_fov.index.values)
  del codes  # re-read below, selected
  codes = cols["target"]["indices"]["data"][:][sel]
  fov = fov[sel]
  cell = cols["CellId/data"][:][sel]
  pos = pd.read_csv(args.positions).set_index("FOV")
  ok = pos["x_global_px"] > 0  # FOVs at x = 0 give no pixel size
  px = float(np.median(pos.loc[ok, "x_global_mm"] * 1000 / pos.loc[ok, "x_global_px"]))
  assert abs(px - PX_UM) < 1e-3, px
  print(f">> pixel size from positions.csv.gz: {px:.5f} µm", flush=True)
  x = (pos["x_global_px"].reindex(fov).to_numpy() + cols["x/data"][:][sel]) * px
  y = (pos["y_global_px"].reindex(fov).to_numpy() - cols["y/data"][:][sel]) * px
  section = section_of_fov.reindex(fov).to_numpy()
  tx = pd.DataFrame({"x": x.astype(np.float32), "y": y.astype(np.float32), "feature_name": pd.Categorical.from_codes(codes, genes),
                     "fov": fov.astype(np.int16), "cell": cell.astype(np.int32), "section_id": section})
  del x, y, cell, fov, codes
  tx["cell_id"] = ""
  inside = tx["cell"].to_numpy() > 0
  tx.loc[inside, "cell_id"] = (tx.loc[inside, "section_id"].astype(str) + ":c_" + rep + "_" + tx.loc[inside, "fov"].astype(str)
                               + "_" + tx.loc[inside, "cell"].astype(str))
  tx["feature_name"] = tx["feature_name"].cat.remove_unused_categories()

  # how well the molecules match the table's cells and counts
  stats["sections"] = {}
  (out / "parts").mkdir(parents=True, exist_ok=True)
  for sec, part in tx.groupby("section_id", observed=True):
    t = table[table.obs["section_id"].astype(str) == sec]
    per_cell = part.loc[part["cell_id"] != "", "cell_id"].value_counts()
    table_counts = pd.Series(np.asarray(t.layers["counts"].sum(axis=1)).ravel(), index=t.obs["cell_id"].values)
    matched = table_counts.index.isin(per_cell.index)
    both = per_cell.reindex(table_counts.index).fillna(0)
    s = {
      "molecules": int(len(part)), "outside_cells": int((part["cell_id"] == "").sum()),
      "table_cells": int(len(t)), "table_cells_with_molecules": int(matched.sum()),
      "match_rate": float(matched.mean()),
      "molecules_in_table_cells": int(both.sum()), "table_counts": int(table_counts.sum()),
      "cells_with_equal_counts": float((both.values == table_counts.values).mean()),
      "count_correlation": float(np.corrcoef(both.values, table_counts.values)[0, 1]),
      "median_centroid_offset_um": float(np.median(np.linalg.norm(
        part[part["cell_id"] != ""].groupby("cell_id")[["x", "y"]].mean().reindex(t.obs["cell_id"].values).to_numpy()
        - t.obsm["spatial"][:, :2], axis=1)[matched])),
    }
    stats["sections"][sec] = s
    print(f">> section {sec}: {json.dumps(s)}", flush=True)
    part[["x", "y", "feature_name", "cell_id", "section_id"]].reset_index(drop=True).to_parquet(out / "parts" / f"{sec}.parquet")
  (out / f"stats_{args.slide}.json").write_text(json.dumps(stats, indent=2))

else:  # assemble
  table = load_table()
  store = out / "cosmx_colorectal_cancer.spatialdata.zarr"
  shutil.rmtree(store, ignore_errors=True)
  (store / "tables").mkdir(parents=True)
  table.obs = table.obs[["cell_type", "section_id", "subject_id", "sample_id", "source_cell_id", "cell_id"]]
  stats = [json.loads(p.read_text()) for p in sorted(out.glob("stats_*.json"))]
  table.uns["dataset_description"] = str(table.uns.get("dataset_description", "")) + (
    " Molecule positions (points/transcripts, the table's 2,000 genes, in µm) from the authors' Napari bundles "
    "(Zenodo 15552301, 17927477, 15555405, 15556207), matched to the cells by FOV and cell id, for all sections "
    "but 120 (its file on Zenodo is truncated).")
  table.write_zarr(store / "tables" / "table")
  pts = store / "points" / "transcripts" / "points.parquet"
  pts.mkdir(parents=True)
  for i, p in enumerate(sorted((out / "parts").glob("*.parquet"))):
    shutil.copy(p, pts / f"part.{i}.parquet")
  axes = [{"name": a, "type": "space", "unit": "unit"} for a in ["x", "y"]]
  (store / "points" / "transcripts" / "zarr.json").write_text(json.dumps({"attributes": {
    "encoding-type": "ngff:points", "axes": ["x", "y"],
    "coordinateTransformations": [{"type": "identity", "input": {"name": "xy", "axes": axes}, "output": {"name": "global", "axes": axes}}],
    "spatialdata_attrs": {"instance_key": "cell_id", "feature_key": "feature_name", "version": "0.2"},
  }, "zarr_format": 3, "node_type": "group"}))
  attrs = {k: v for k, v in table.uns.items() if k.startswith("dataset_")}
  attrs["molecule_stats"] = stats
  (store / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": attrs}, default=str))
  print(f">> Wrote {store}")
