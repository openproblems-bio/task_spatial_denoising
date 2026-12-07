import json
import sys

import anndata as ad
import numpy as np

## VIASH START
par = {
  "input_solution": "resources_test/task_spatial_denoising/visium_mouse_brain_coronal/solution.anndata.zarr",
  "input_prediction": "resources_test/task_spatial_denoising/visium_mouse_brain_coronal/prediction.anndata.zarr",
  "output": "score.json",
}
meta = {"name": "mcv_spatial_knn", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

print(">> Load data", flush=True)
solution = ad.read_zarr(par["input_solution"])
prediction = ad.read_zarr(par["input_prediction"])
denoised = check_prediction(solution, prediction)
test = to_dense(solution.layers["counts"])
pred = rescale_prediction(denoised, solution.uns["train_sum"], test.sum())

# neighbourhood sizes (number of observations per meta-spot, including the observation itself).
# the metric ids in config.vsh.yaml must match these.
K_VALUES = [5, 15, 50]

metric_ids, metric_values = [], []
coords = np.asarray(solution.obsm["spatial"], dtype=float)
for k in K_VALUES:
  print(f">> Aggregating over spatial kNN, k={k}", flush=True)
  adj = spatial_knn_graph(coords, k, include_self=True)
  agg_test = np.asarray(adj @ test)
  agg_pred = np.asarray(adj @ pred)
  metric_ids += [f"mcv_knn{k}_poisson", f"mcv_knn{k}_mse"]
  metric_values += [
    poisson_nll(agg_pred, agg_test),
    mse(log_cp10k(agg_pred), log_cp10k(agg_test)),
  ]

print(dict(zip(metric_ids, metric_values)), flush=True)
with open(par["output"], "w") as f:
  json.dump(score_json(solution, prediction, metric_ids, metric_values), f, indent=2)

