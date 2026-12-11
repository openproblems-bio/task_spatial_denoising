import anndata as ad
import numpy as np
import SPARC

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "expression_knn": 15,
  "spatial_knn": 15,
  "expression_n_pca": 50,
  "expression_decay": 40,
  "spatial_decay": 40,
  "expression_t": 3,
  "spatial_t": 1,
}
meta = {"name": "sparc", "cpus": None}
## VIASH END

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = train.layers["counts"]
counts = np.asarray(counts.toarray() if hasattr(counts, "toarray") else counts, dtype=np.float64)
spatial = np.asarray(train.obsm["spatial"], dtype=np.float64)[:, :2]
n_obs, n_vars = counts.shape

print(">> Normalise", flush=True)
# as in spARC's tutorial: scanpy's normalize_total (to the median library size) and log1p
lib = counts.sum(axis=1, keepdims=True)
target = float(np.median(lib[lib > 0]))
X = np.log1p(counts / np.maximum(lib, 1) * target)

# spARC finds 3 * spatial_knn + 1 neighbours in expression space; keep them below the number of
# observations on tiny datasets
spatial_knn = max(1, min(par["spatial_knn"], (n_obs - 2) // 3))
expression_knn = max(1, min(par["expression_knn"], n_obs - 2))
n_pca = min(par["expression_n_pca"], n_obs - 1, n_vars)

print(f">> Run spARC on {n_obs} observations and {n_vars} genes", flush=True)
sparc_op = SPARC.spARC(
  expression_knn=expression_knn,
  spatial_knn=spatial_knn,
  expression_n_pca=n_pca,
  expression_decay=par["expression_decay"],
  spatial_decay=par["spatial_decay"],
  expression_t=par["expression_t"],
  spatial_t=par["spatial_t"],
  n_jobs=meta["cpus"] or -1,
  random_state=0,
)
X = np.asarray(sparc_op.fit_transform(expression_X=X, spatial_X=spatial))

print(">> Back to the scale of the training counts", flush=True)
denoised = np.clip(np.expm1(np.clip(X, 0, None)) / target, 0, None) * lib

print(">> Write output", flush=True)
output = ad.AnnData(
  layers={"denoised": denoised.astype(np.float64)},
  obs=train.obs[[]],
  var=train.var[[]],
  uns={
    "dataset_id": train.uns["dataset_id"],
    "normalization_id": train.uns["normalization_id"],
    "method_id": meta["name"],
  },
)
output.write_zarr(par["output"])
