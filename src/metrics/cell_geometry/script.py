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
meta = {"name": "cell_geometry", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

# number of genes (those with the most held-out counts) on which the geometry is computed
N_GENES = 2000

print(">> Load data", flush=True)
solution = ad.read_zarr(par["input_solution"])
prediction = ad.read_zarr(par["input_prediction"])
denoised = check_prediction(solution, prediction)

print(f">> Cell-cell inner products of the held-out counts ({N_GENES} genes at most)", flush=True)
ref = geometry_reference(solution.layers["counts"], solution.layers["train_counts"], N_GENES)
print(f">> {len(ref['genes'])} genes, {solution.n_obs} observations", flush=True)

raw = geometry_correlation(denoised, ref)
print(f">> unclipped: cell geometry correlation {raw:.4g}", flush=True)

metric_ids = ["cell_geometry_pearson"]
metric_values = [float(np.clip(raw, -1.0, 1.0))]

print(dict(zip(metric_ids, metric_values)), flush=True)
with open(par["output"], "w") as f:
  json.dump(score_json(solution, prediction, metric_ids, metric_values), f, indent=2)
