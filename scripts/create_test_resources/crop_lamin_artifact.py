# /// script
# requires-python = ">=3.10"
# dependencies = ["lamindb==2.12.2"]
# ///
"""Crop a large AnnData artifact in the OpenProblems LaminDB instance without downloading it.

Reads only `obsm['spatial']` and one `obs` column lazily, picks the largest section, takes the
`n_obs` observations closest to a point in the inner half of that section, and writes only
those rows (counts, coordinates, metadata) to an h5ad file.

    uv run scripts/create_test_resources/crop_lamin_artifact.py <uid> <output.h5ad> [n_obs] [dataset_id]

Used by the Benchmark workflow to add a CosMx dataset to the test datasets: OpenProblems hosts
CosMx data only as a large dataset, and cropping it here avoids uploading a smaller copy.
"""

import sys

import anndata as ad
import lamindb as ln
import numpy as np

uid, output = sys.argv[1], sys.argv[2]
n_obs = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
dataset_id = sys.argv[4] if len(sys.argv) > 4 else None

db = ln.DB("openproblems-bio/openproblems-staging")
acc = db.Artifact.get(uid).open()
print(acc, flush=True)

coords = np.asarray(acc.obsm["spatial"][:], dtype=float)[:, :2]
mask = np.ones(coords.shape[0], dtype=bool)
if "section_id" in acc.obs.keys():
  sections = np.asarray(acc.obs["section_id"][:]).astype(str)
  values, counts = np.unique(sections, return_counts=True)
  largest = values[np.argmax(counts)]
  print(f">> Largest section: {largest} ({counts.max()} cells)", flush=True)
  mask = sections == largest

idx_section = np.where(mask)[0]
c = coords[idx_section]
d = np.linalg.norm(c - np.median(c, axis=0), axis=1)
rng = np.random.RandomState(0)
centre = c[rng.choice(np.where(d <= np.quantile(d, 0.5))[0])]
nearest = np.argpartition(np.linalg.norm(c - centre, axis=1), n_obs - 1)[:n_obs]
idx = np.sort(idx_section[nearest])

print(f">> Reading {idx.size} of {coords.shape[0]} rows", flush=True)
# read the count rows and a few obs columns separately: the lazy accessor cannot partially read
# nullable string columns
counts = acc.layers["counts"][idx]
obs = {}
for col in ["cell_type", "section_id", "sample_id"]:
  if col in acc.obs.keys():
    obs[col] = np.asarray(acc.obs[col][:]).astype(str)[idx]
out = ad.AnnData(
  layers={"counts": counts},
  obs=obs,
  obsm={"spatial": coords[idx]},
  uns={k: acc.uns[k] for k in acc.uns.keys() if k.startswith("dataset_")},
)
if dataset_id is not None:
  out.uns["dataset_id"] = dataset_id
  out.uns["dataset_name"] = f"{out.uns.get('dataset_name', dataset_id)} (crop of {n_obs} cells)"
out.obs_names = [f"cell_{i}" for i in idx]
var = acc.var if hasattr(acc.var, "index") else acc.var.to_pandas()
out.var_names = [str(x) for x in (var["feature_name"] if "feature_name" in var else var.index)]
out.write_h5ad(output)
print(out, flush=True)
