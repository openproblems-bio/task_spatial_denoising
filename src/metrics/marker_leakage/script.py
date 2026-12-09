import json
import sys

import anndata as ad
import numpy as np
from sklearn.neighbors import NearestNeighbors

## VIASH START
par = {
  "input_solution": "resources_test/task_spatial_denoising/visium_mouse_brain_coronal/solution.anndata.zarr",
  "input_prediction": "resources_test/task_spatial_denoising/visium_mouse_brain_coronal/prediction.anndata.zarr",
  "output": "score.json",
}
meta = {"name": "marker_leakage", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

K = 6           # spatial neighbours that define boundary observations
FOLD = 3        # a marker's mean expression share in its type is at least FOLD times that in any other type
MIN_DETECT = 0.1  # and it is detected in at least this fraction of its type's observations
MIN_CELLS = 20  # types with fewer observations get no markers and are not compared against

print(">> Load data", flush=True)
solution = ad.read_zarr(par["input_solution"])
prediction = ad.read_zarr(par["input_prediction"])
pred = np.clip(check_prediction(solution, prediction), 0, None)
train = to_dense(solution.layers["train_counts"])
observed = train + to_dense(solution.layers["counts"])
assert "cell_type" in solution.obs, "the solution has no obs['cell_type']"
cell_type = np.asarray(solution.obs["cell_type"].astype(str))
types = np.unique(cell_type)

print(">> Boundary observations", flush=True)
coords = np.asarray(solution.obsm["spatial"], dtype=float)
k = int(min(K, solution.n_obs - 1))
_, idx = NearestNeighbors(n_neighbors=k + 1).fit(coords).kneighbors(coords)
boundary = (cell_type[idx[:, 1:]] != cell_type[:, None]).any(axis=1)
print(f"   {boundary.sum()} of {solution.n_obs} observations have a neighbour of another type", flush=True)

print(">> Markers", flush=True)
prop = observed / np.maximum(observed.sum(axis=1, keepdims=True), 1)
big = [t for t in types if (cell_type == t).sum() >= MIN_CELLS]
mean = {t: prop[cell_type == t].mean(axis=0) for t in big}
markers = {}
for t in big:
  others = [mean[u] for u in big if u != t]
  if not others:
    continue
  detected = (observed[cell_type == t] > 0).mean(axis=0)
  is_marker = (detected >= MIN_DETECT) & (mean[t] >= FOLD * np.max(others, axis=0)) & (mean[t] > 0)
  if is_marker.any():
    markers[t] = is_marker
for t, m in markers.items():
  print(f"   {t}: {m.sum()} markers", flush=True)


def marker_expression(x):
  """For the boundary observations whose type has markers: the mean foreign-marker share (the
  expression of other types' markers divided by the total expression of the observation) and the
  mean own-marker amount (the expression of the type's own markers, on the scale of the training
  counts). The share does not change if a method scales an observation down; the amount does, so
  removing a cell's own markers, or everything, lowers it."""
  lib = np.maximum(x.sum(axis=1), 1e-12)
  all_markers = np.any(list(markers.values()), axis=0)
  foreign, own = [], []
  for t, m in markers.items():
    cells = boundary & (cell_type == t)
    if not cells.any():
      continue
    own.append(x[cells][:, m].sum(axis=1))
    foreign.append(x[cells][:, all_markers & ~m].sum(axis=1) / lib[cells])
  if not own:
    return None
  return np.concatenate(foreign).mean(), np.concatenate(own).mean()


s_train = marker_expression(train) if len(markers) >= 2 else None
if s_train is None or s_train[0] <= 0 or s_train[1] <= 0:
  print(">> Fewer than two cell types with markers on the boundary: the scores are 0", flush=True)
  metric_values = [0.0, 0.0]
else:
  s_pred = marker_expression(pred)
  print(f">> foreign-marker share {s_pred[0]:.4g} (no denoising {s_train[0]:.4g}), "
        f"own-marker amount {s_pred[1]:.4g} (no denoising {s_train[1]:.4g})", flush=True)
  metric_values = [1 - s_pred[0] / s_train[0], s_pred[1] / s_train[1] - 1]

metric_ids = ["marker_leakage_rel", "own_marker_retention_rel"]
print(dict(zip(metric_ids, metric_values)), flush=True)
with open(par["output"], "w") as f:
  json.dump(score_json(solution, prediction, metric_ids, metric_values), f, indent=2)
