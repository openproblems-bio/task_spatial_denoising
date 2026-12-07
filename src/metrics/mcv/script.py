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
meta = {"name": "mcv", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

print(">> Load data", flush=True)
solution = ad.read_zarr(par["input_solution"])
prediction = ad.read_zarr(par["input_prediction"])
denoised = check_prediction(solution, prediction)
test = to_dense(solution.layers["counts"])
pred = rescale_prediction(denoised, solution.uns["train_sum"], test.sum())

print(">> Compute metrics", flush=True)
metric_ids = ["mcv_poisson", "mcv_mse"]
metric_values = [
  poisson_nll(pred, test),
  mse(log_cp10k(pred), log_cp10k(test)),
]

print(dict(zip(metric_ids, metric_values)), flush=True)
with open(par["output"], "w") as f:
  json.dump(score_json(solution, prediction, metric_ids, metric_values), f, indent=2)

