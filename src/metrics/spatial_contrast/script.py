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
meta = {"name": "spatial_contrast", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

print(">> Load data", flush=True)
solution = ad.read_zarr(par["input_solution"])
prediction = ad.read_zarr(par["input_prediction"])
denoised = check_prediction(solution, prediction)
test = to_dense(solution.layers["counts"])
pred = rescale_prediction(denoised, solution.uns["train_sum"], test.sum())

# number of spatial neighbours (excluding the observation itself) to contrast against
K = 10

print(f">> Computing local contrast against {K} spatial neighbours", flush=True)
coords = np.asarray(solution.obsm["spatial"], dtype=float)
avg = row_normalize(spatial_knn_graph(coords, K, include_self=False))
log_test = log_cp10k(test)
log_pred = log_cp10k(pred)
contrast_test = log_test - np.asarray(avg @ log_test)
contrast_pred = log_pred - np.asarray(avg @ log_pred)

metric_ids = ["spatial_contrast_mse", "spatial_contrast_pearson"]
metric_values = [
  mse(contrast_pred, contrast_test),
  pearson(contrast_pred, contrast_test),
]

print(dict(zip(metric_ids, metric_values)), flush=True)
with open(par["output"], "w") as f:
  json.dump(score_json(solution, prediction, metric_ids, metric_values), f, indent=2)

