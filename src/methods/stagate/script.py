import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp
import STAGATE_pyG
import torch

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "k_neighbors": 6,
  "n_top_genes": None,
  "n_epochs": 1000,
}
meta = {"name": "stagate"}
## VIASH END

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = sp.csr_matrix(train.layers["counts"], dtype=np.float32)
lib = np.asarray(counts.sum(axis=1)).ravel()

# observations and genes without training counts are left at 0
keep_obs = lib > 0
keep_var = np.asarray(counts.sum(axis=0)).ravel() > 0
adata = ad.AnnData(X=counts[keep_obs][:, keep_var].copy())
adata.obs_names = [f"o{i}" for i in range(adata.n_obs)]
adata.var_names = [f"g{i}" for i in range(adata.n_vars)]
adata.obsm["spatial"] = np.asarray(train.obsm["spatial"], dtype=float)[keep_obs, :2]
hv = None
if par["n_top_genes"] and par["n_top_genes"] < adata.n_vars:
  sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=par["n_top_genes"])
  hv = adata.var["highly_variable"].to_numpy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
if hv is not None:
  # STAGATE writes its reconstruction for the genes it trains on, so train on those only
  adata = adata[:, hv].copy()
  del adata.var["highly_variable"]

STAGATE_pyG.Cal_Spatial_Net(adata, k_cutoff=par["k_neighbors"], model="KNN")
device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
print(f">> Train STAGATE on {adata.n_obs} observations and {adata.n_vars} genes ({device})", flush=True)
adata = STAGATE_pyG.train_STAGATE(
  adata, n_epochs=par["n_epochs"], save_reconstrction=True, random_seed=0, device=device, verbose=False
)

# back from log CP10k; each observation keeps its training library size
rex = np.expm1(np.clip(np.asarray(adata.layers["STAGATE_ReX"], dtype=np.float64), 0, None))
sub = counts[keep_obs][:, keep_var].toarray().astype(np.float64)
if hv is not None:
  fitted = sub.copy()
  # the reconstructed genes share the counts of those genes in each observation
  hv_lib = sub[:, hv].sum(axis=1, keepdims=True)
  fitted[:, hv] = rex / np.maximum(rex.sum(axis=1, keepdims=True), 1e-12) * hv_lib
else:
  fitted = rex / np.maximum(rex.sum(axis=1, keepdims=True), 1e-12) * lib[keep_obs, None]
denoised = np.zeros(counts.shape, dtype=np.float64)
denoised[np.ix_(keep_obs, keep_var)] = fitted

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
