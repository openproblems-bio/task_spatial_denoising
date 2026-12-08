import anndata as ad
import numpy as np
from magic import MAGIC

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "solver": "exact",
  "norm": "log",
  "decay": 1,
  "t": 3,
}
meta = {"name": "magic", "cpus": None}
## VIASH END

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = train.layers["counts"]
counts = np.asarray(counts.toarray() if hasattr(counts, "toarray") else counts, dtype=np.float64)

if par["norm"] == "sqrt":
  norm_fn, denorm_fn = np.sqrt, np.square
else:
  norm_fn, denorm_fn = np.log1p, np.expm1

print(">> Normalise", flush=True)
lib = counts.sum(axis=1, keepdims=True)
# counts per 10,000 (the log of proportions would be nearly linear)
X = norm_fn(1e4 * counts / np.maximum(lib, 1))

print(f">> Run MAGIC ({par['solver']} solver)", flush=True)
magic = MAGIC(
  solver=par["solver"],
  decay=par["decay"],
  t=par["t"],
  knn=min(5, X.shape[0] - 1),
  n_pca=min(100, X.shape[0] - 1, X.shape[1]),
  n_jobs=meta["cpus"] or -1,
  random_state=0,
  verbose=False,
)
X = magic.fit_transform(X, genes="all_genes")

print(">> Back to the scale of the training counts", flush=True)
# the approximate solver can give small negative values
denoised = np.clip(denorm_fn(np.clip(np.asarray(X), 0, None)), 0, None) / 1e4 * lib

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
