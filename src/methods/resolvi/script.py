import anndata as ad
import numpy as np
import scipy.sparse as sp
import scvi

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "n_hidden": 32,
  "n_latent": 10,
  "downsample_counts": True,
  "max_epochs": 100,
  "n_samples": 20,
  "max_genes": 2000,
}
meta = {"name": "resolvi"}
## VIASH END

scvi.settings.seed = 0

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = sp.csr_matrix(train.layers["counts"], dtype=np.float32)
lib = np.asarray(counts.sum(axis=1)).ravel()

# observations and genes without training counts cannot be fitted and are left at 0
keep_obs = lib > 0
gene_sums = np.asarray(counts.sum(axis=0)).ravel()
keep_var = gene_sums > 0
# only the genes with the most counts are modelled; the others keep their observed counts
if par["max_genes"] is not None and keep_var.sum() > par["max_genes"]:
  keep_var = np.zeros_like(keep_var)
  keep_var[np.argsort(-gene_sums)[: par["max_genes"]]] = True
adata = ad.AnnData(X=counts[keep_obs][:, keep_var])
# resolVI finds the spatial neighbours of each observation in obsm['X_spatial']
adata.obsm["X_spatial"] = np.asarray(train.obsm["spatial"], dtype=np.float64)[keep_obs, :2]

print(f">> Train resolVI on {adata.n_obs} observations and {adata.n_vars} genes", flush=True)
scvi.external.RESOLVI.setup_anndata(adata)
model = scvi.external.RESOLVI(
  adata,
  n_hidden=par["n_hidden"],
  n_latent=par["n_latent"],
  downsample_counts=par["downsample_counts"],
)
model.train(max_epochs=par["max_epochs"], enable_progress_bar=False)

print(">> Corrected expression", flush=True)
# library_size=1 gives the normalised expression; each observation keeps its own library size
profiles = model.get_normalized_expression(
  library_size=1, n_samples=par["n_samples"], return_mean=True, return_numpy=True
)
profiles = np.asarray(profiles, dtype=np.float64)
profiles /= np.maximum(profiles.sum(axis=1, keepdims=True), 1e-12)
denoised = counts.toarray().astype(np.float64)
denoised[np.ix_(keep_obs, keep_var)] = profiles * np.asarray(adata.X.sum(axis=1)).reshape(-1, 1)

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
