import anndata as ad
import numpy as np
from bipca import BiPCA

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "shrinker": "frobenius",
}
meta = {"name": "bipca"}
## VIASH END

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = train.layers["counts"]
counts = np.asarray(counts.toarray() if hasattr(counts, "toarray") else counts, dtype=np.float64)
lib = counts.sum(axis=1, keepdims=True)

# entries that biPCA does not fit: library size times the gene's share of all counts
denoised = lib * (counts.sum(axis=0, keepdims=True) / max(counts.sum(), 1))


def filter_sparse(min_nonzero):
  """Leave out observations and genes with fewer than min_nonzero non-zero counts, until stable."""
  rows, cols = np.arange(counts.shape[0]), np.arange(counts.shape[1])
  for _ in range(20):
    nz = counts[np.ix_(rows, cols)] > 0
    keep_r, keep_c = nz.sum(axis=1) >= min_nonzero, nz.sum(axis=0) >= min_nonzero
    if keep_r.all() and keep_c.all():
      break
    rows, cols = rows[keep_r], cols[keep_c]
  return rows, cols


for min_nonzero in [5, 10, 20]:
  rows, cols = filter_sparse(min_nonzero)
  if min(len(rows), len(cols)) < 10:
    break
  Y = counts[np.ix_(rows, cols)]
  print(f">> Run biPCA on {len(rows)} observations and {len(cols)} genes (>= {min_nonzero} non-zero)", flush=True)
  try:
    op = BiPCA(n_components=min(200, min(Y.shape) // 2), seed=0, verbose=0).fit(Y)
  except Exception as e:  # biwhitening did not converge
    print(f"   failed: {str(e)[:200]}", flush=True)
    continue
  print(f">> Signal rank: {op.mp_rank}", flush=True)
  Z = np.asarray(op.transform(counts=True, unscale=True, library_normalize=False, shrinker=par["shrinker"]), dtype=np.float64)
  Z = np.clip(Z, 0, None)
  # each observation keeps its own library size
  Z = Z / np.maximum(Z.sum(axis=1, keepdims=True), 1e-12) * Y.sum(axis=1, keepdims=True)
  denoised[np.ix_(rows, cols)] = Z
  break
else:
  raise RuntimeError("biPCA did not converge")

print(">> Write output", flush=True)
output = ad.AnnData(
  layers={"denoised": denoised},
  obs=train.obs[[]],
  var=train.var[[]],
  uns={
    "dataset_id": train.uns["dataset_id"],
    "normalization_id": train.uns["normalization_id"],
    "method_id": meta["name"],
  },
)
output.write_zarr(par["output"])
