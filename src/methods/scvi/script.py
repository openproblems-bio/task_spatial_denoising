import anndata as ad
import numpy as np
import scipy.sparse as sp
import scvi

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "n_latent": 10,
  "n_hidden": 128,
  "n_layers": 1,
  "gene_likelihood": "nb",
  "max_epochs": None,
  "n_samples": 25,
}
meta = {"name": "scvi"}
## VIASH END

scvi.settings.seed = 0

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = sp.csr_matrix(train.layers["counts"], dtype=np.float32)
lib = np.asarray(counts.sum(axis=1)).ravel()

# observations and genes without training counts cannot be fitted and are left at 0
keep_obs = lib > 0
keep_var = np.asarray(counts.sum(axis=0)).ravel() > 0
adata = ad.AnnData(X=counts[keep_obs][:, keep_var])

print(f">> Train scVI on {adata.n_obs} observations and {adata.n_vars} genes", flush=True)
scvi.model.SCVI.setup_anndata(adata)
model = scvi.model.SCVI(
  adata,
  n_latent=par["n_latent"],
  n_hidden=par["n_hidden"],
  n_layers=par["n_layers"],
  gene_likelihood=par["gene_likelihood"],
)
model.train(max_epochs=par["max_epochs"], early_stopping=True, enable_progress_bar=False)

print(">> Posterior mean expression", flush=True)
# library_size=1 gives the normalised expression; each observation keeps its own library size
profiles = model.get_normalized_expression(
  library_size=1, n_samples=par["n_samples"], return_mean=True, return_numpy=True
)
denoised = np.zeros(counts.shape, dtype=np.float64)
denoised[np.ix_(keep_obs, keep_var)] = np.asarray(profiles, dtype=np.float64) * lib[keep_obs, None]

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
