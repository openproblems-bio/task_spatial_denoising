import json
import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

## VIASH START
par = {
  "input_solution": "resources_test/task_spatial_denoising/visium_mouse_brain_coronal/solution.anndata.zarr",
  "input_prediction": "resources_test/task_spatial_denoising/visium_mouse_brain_coronal/prediction.anndata.zarr",
  "output": "score.json",
}
meta = {"name": "spatial_contrast_within_type", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

# up to K neighbours of the same cell type, among the N_SEARCH nearest observations
K = 10
N_SEARCH = 30

print(">> Load data", flush=True)
solution = ad.read_zarr(par["input_solution"])
prediction = ad.read_zarr(par["input_prediction"])
denoised = check_prediction(solution, prediction)
test = to_dense(solution.layers["counts"])
train_sum = solution.uns["train_sum"]
pred = rescale_prediction(denoised, train_sum, test.sum())
baseline = rescale_prediction(solution.layers["train_counts"], train_sum, test.sum())

print(f">> Local contrast against up to {K} neighbours of the same cell type", flush=True)
assert "cell_type" in solution.obs, "the solution has no obs['cell_type']"
cell_type = np.asarray(solution.obs["cell_type"].astype(str))
coords = np.asarray(solution.obsm["spatial"], dtype=float)
n_search = int(min(N_SEARCH + 1, solution.n_obs))
_, idx = NearestNeighbors(n_neighbors=n_search).fit(coords).kneighbors(coords)
rows, cols = [], []
for i in range(solution.n_obs):
  same = [j for j in idx[i, 1:] if cell_type[j] == cell_type[i]][:K]
  rows += [i] * len(same)
  cols += same
adj = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(solution.n_obs, solution.n_obs))
# only observations with at least one nearby neighbour of the same type are scored
has_nb = np.asarray(adj.sum(axis=1)).ravel() > 0
print(f"   {has_nb.sum()} of {solution.n_obs} observations have a nearby neighbour of the same type", flush=True)
avg = row_normalize(adj)
c_test = local_contrast(test, avg)[has_nb]
noise = contrast_noise_variance(test, avg, b=solution.var["nb_size_test"].to_numpy() if "nb_size_test" in solution.var else None)[has_nb]

# scale each gene by its mean held-out count; drop genes without held-out counts
gene_mean = test[has_nb].mean(axis=0)
keep = gene_mean > 0
weight = 1.0 / gene_mean[keep]
c_test, noise = c_test[:, keep], noise[:, keep]


def corrected_mse(x):
  """Unbiased (under Poisson) estimate of the weighted MSE between the contrast of x and the true contrast."""
  c = local_contrast(x, avg)[has_nb][:, keep]
  return float(np.mean(((c - c_test) ** 2 - noise) * weight))


def corrected_pearson(x):
  c = local_contrast(x, avg)[has_nb][:, keep] * np.sqrt(weight)
  t = c_test * np.sqrt(weight)
  c, t = c - c.mean(), t - t.mean()
  var_t_true = np.mean(t ** 2) - np.mean(noise * weight)
  var_c = np.mean(c ** 2)
  if var_c <= 0 or var_t_true <= 0:
    return 0.0
  return float(np.mean(c * t) / np.sqrt(var_c * var_t_true))


err_pred, err_base = corrected_mse(pred), corrected_mse(baseline)
print(f">> noise-corrected contrast error {err_pred:.4g} (no denoising {err_base:.4g})", flush=True)

# predictions that contain the held-out molecules (the oracle controls) reproduce the held-out
# noise, so the noise correction overshoots for them. clip to the declared range of the metrics,
# so that the controls can still be used to scale scores
raw = [relative_improvement(err_pred, err_base), corrected_pearson(pred)]
print(f">> unclipped: contrast error gain {raw[0]:.4g}, contrast correlation {raw[1]:.4g}", flush=True)

metric_ids = ["within_type_contrast_mse_rel", "within_type_contrast_pearson"]
metric_values = [min(raw[0], 1.0), float(np.clip(raw[1], -1.0, 1.0))]

print(dict(zip(metric_ids, metric_values)), flush=True)
with open(par["output"], "w") as f:
  json.dump(score_json(solution, prediction, metric_ids, metric_values), f, indent=2)
