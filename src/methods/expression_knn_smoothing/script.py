import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/visium_mouse_brain_coronal/train.anndata.zarr",
  "input_solution": "resources_test/task_spatial_denoising/visium_mouse_brain_coronal/solution.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "k": 10,
  "n_pcs": 30,
  "seed": 0,
}
meta = {"name": "expression_knn_smoothing", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = to_dense(train.layers["counts"])

from sklearn.decomposition import PCA
print(f">> Smoothing over {par['k']} expression neighbours", flush=True)
n_pcs = int(min(par["n_pcs"], counts.shape[0] - 1, counts.shape[1] - 1))
pcs = PCA(n_components=n_pcs, random_state=0).fit_transform(log_cp10k(counts))
avg = row_normalize(spatial_knn_graph(pcs, par["k"], include_self=True))
# average library-size-normalised profiles, then rescale by each observation's own library size,
# so that observations keep their own depth (cell sizes vary a lot in imaging data)
lib = counts.sum(axis=1, keepdims=True)
profiles = counts / np.maximum(lib, 1)
denoised = np.asarray(avg @ profiles) * lib

print(">> Write output", flush=True)
output = ad.AnnData(
  layers={"denoised": np.asarray(denoised, dtype=np.float64)},
  obs=train.obs[[]],
  var=train.var[[]],
  uns={
    "dataset_id": train.uns["dataset_id"],
    "normalization_id": train.uns["normalization_id"],
    "method_id": meta["name"],
  },
)
output.write_zarr(par["output"])

