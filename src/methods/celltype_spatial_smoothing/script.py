import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp
from sklearn.cluster import KMeans
from sklearn.decomposition import TruncatedSVD
from sklearn.neighbors import NearestNeighbors

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/visium_mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "k": 10,
  "n_search": 30,
  "n_clusters": 8,
  "seed": 0,
}
meta = {"name": "celltype_spatial_smoothing", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import *  # noqa: F403

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = to_dense(train.layers["counts"])
n_obs, n_vars = counts.shape
lib = counts.sum(axis=1, keepdims=True)
profiles = counts / np.maximum(lib, 1)

print(f">> {par['n_clusters']} k-means clusters of the training counts", flush=True)
log_cp10k = np.log1p(profiles * 1e4)
emb = TruncatedSVD(n_components=int(min(30, n_obs - 1, n_vars - 1)), random_state=par["seed"]).fit_transform(log_cp10k)
cluster = KMeans(n_clusters=int(min(par["n_clusters"], n_obs)), n_init=4, random_state=par["seed"]).fit_predict(emb)

print(f">> Smoothing over up to {par['k']} observations of the same cluster among the {par['n_search']} nearest", flush=True)
_, idx = NearestNeighbors(n_neighbors=int(min(par["n_search"], n_obs))).fit(train.obsm["spatial"]).kneighbors(train.obsm["spatial"])
rows, cols = [], []
for i in range(n_obs):
  # the observation itself comes first among its nearest neighbours
  same = [i] + [j for j in idx[i] if j != i and cluster[j] == cluster[i]][: par["k"] - 1]
  rows += [i] * len(same)
  cols += same
avg = row_normalize(sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_obs, n_obs)))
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
