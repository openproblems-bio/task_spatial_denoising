import json
import sys

import anndata as ad
import numpy as np

## VIASH START
par = {
  "input_solution": "resources_test/task_spatial_denoising/mouse_brain_xenium/solution.anndata.zarr",
  "input_prediction": "resources_test/task_spatial_denoising/mouse_brain_xenium/prediction.anndata.zarr",
  "output": "score.json",
}
meta = {"name": "marker_cosine", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

MAX_MARKERS = 3   # markers kept per cell type, the most enriched
FOLD = 3          # marker criteria, as in marker_leakage
MIN_DETECT = 0.1
MIN_CELLS = 20

print(">> Load data", flush=True)
solution = ad.read_zarr(par["input_solution"])
prediction = ad.read_zarr(par["input_prediction"])
pred = np.clip(check_prediction(solution, prediction), 0, None)
train = to_dense(solution.layers["train_counts"])
observed = train + to_dense(solution.layers["counts"])
assert "cell_type" in solution.obs, "the solution has no obs['cell_type']"
cell_type = np.asarray(solution.obs["cell_type"].astype(str))

print(">> Markers", flush=True)
markers = select_markers(observed, cell_type, FOLD, MIN_DETECT, MIN_CELLS, MAX_MARKERS)
types = list(markers)
for t in types:
  print(f"   {t}: {', '.join(solution.var_names[markers[t]])}", flush=True)


def mean_cosine(x):
  """Mean over pairs of cell types of the cosine similarity, across observations, between the
  summed library-size-normalised expression of the markers of each type."""
  x = x / np.maximum(x.sum(axis=1, keepdims=True), 1e-12)
  sums = np.stack([x[:, markers[t]].sum(axis=1) for t in types], axis=1)
  norms = np.linalg.norm(sums, axis=0)
  with np.errstate(divide="ignore", invalid="ignore"):
    cos = (sums.T @ sums) / np.outer(norms, norms)
  return float(np.nanmean(cos[np.triu_indices(len(types), 1)]))


value = 0.0
if len(types) < 2:
  print(">> Fewer than two cell types with markers: the score is 0", flush=True)
else:
  c_train, c_pred = mean_cosine(train), mean_cosine(pred)
  print(f">> mean cosine similarity {c_pred:.4g} (no denoising {c_train:.4g}) over "
        f"{len(types) * (len(types) - 1) // 2} pairs of cell types", flush=True)
  if np.isfinite(c_pred) and np.isfinite(c_train) and c_train > 0:
    value = 1 - c_pred / c_train

metric_ids = ["marker_cosine_rel"]
print(dict(zip(metric_ids, [value])), flush=True)
with open(par["output"], "w") as f:
  json.dump(score_json(solution, prediction, metric_ids, [value]), f, indent=2)
