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

# neighbourhood sizes (number of observations per meta-spot, including the observation itself).
# the metric ids in config.vsh.yaml must match these.
K_VALUES = [5, 15, 50]

print(">> Load data", flush=True)
solution = ad.read_zarr(par["input_solution"])
prediction = ad.read_zarr(par["input_prediction"])
denoised = check_prediction(solution, prediction)
test = to_dense(solution.layers["counts"])
train_sum = solution.uns["train_sum"]
pred = rescale_prediction(denoised, train_sum, test.sum())
# the no-denoising baseline, rescaled in the same way as the prediction
baseline = rescale_prediction(solution.layers["train_counts"], train_sum, test.sum())

metric_ids, metric_values = [], []
coords = np.asarray(solution.obsm["spatial"], dtype=float)
for k in K_VALUES:
  adj = spatial_knn_graph(coords, k, include_self=True)
  agg_test = np.asarray(adj @ test)
  agg_pred = np.asarray(adj @ pred)
  agg_base = np.asarray(adj @ baseline)

  dev_pred, dev_base = poisson_deviance(agg_pred, agg_test), poisson_deviance(agg_base, agg_test)
  log_test = log_cp10k(agg_test)
  mse_pred, mse_base = mse(log_cp10k(agg_pred), log_test), mse(log_cp10k(agg_base), log_test)
  print(
    f">> k={k}: poisson deviance {dev_pred:.4g} (no denoising {dev_base:.4g}), "
    f"mse {mse_pred:.4g} (no denoising {mse_base:.4g})",
    flush=True,
  )

  metric_ids += [f"mcv_knn{k}_poisson_rel", f"mcv_knn{k}_mse_rel"]
  metric_values += [relative_improvement(dev_pred, dev_base), relative_improvement(mse_pred, mse_base)]

print(dict(zip(metric_ids, metric_values)), flush=True)
with open(par["output"], "w") as f:
  json.dump(score_json(solution, prediction, metric_ids, metric_values), f, indent=2)
