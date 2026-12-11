import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp
import SEDR
import torch

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "k_neighbors": 12,
  "n_top_genes": None,
  "use_dec": True,
  "n_epochs": 200,
}
meta = {"name": "sedr"}
## VIASH END

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = sp.csr_matrix(train.layers["counts"], dtype=np.float32)
lib = np.asarray(counts.sum(axis=1)).ravel()

# observations and genes without training counts are left at 0
keep_obs = lib > 0
keep_var = np.asarray(counts.sum(axis=0)).ravel() > 0
sub = counts[keep_obs][:, keep_var].toarray().astype(np.float64)
adata = ad.AnnData(X=sub.astype(np.float32))
adata.layers["count"] = adata.X.copy()
adata.obs_names = [f"o{i}" for i in range(adata.n_obs)]
adata.var_names = [f"g{i}" for i in range(adata.n_vars)]
adata.obsm["spatial"] = np.asarray(train.obsm["spatial"], dtype=float)[keep_obs, :2]

# SEDR's imputation tutorial: normalise to 1e6 per observation (no log), optionally keep the
# highly variable genes (Seurat v3 flavour on the counts), and scale each gene to mean 0, sd 1
sc.pp.normalize_total(adata, target_sum=1e6)
hv = None
if par["n_top_genes"] and par["n_top_genes"] < adata.n_vars:
  sc.pp.highly_variable_genes(adata, flavor="seurat_v3", layer="count", n_top_genes=par["n_top_genes"])
  hv = adata.var["highly_variable"].to_numpy()
  adata = adata[:, hv].copy()
del adata.layers["count"]
sc.pp.scale(adata)
gene_mean = adata.var["mean"].to_numpy()
gene_std = adata.var["std"].to_numpy()

graph_dict = SEDR.graph_construction(adata, par["k_neighbors"])
SEDR.fix_seed(2023)
device = "cuda:0" if torch.cuda.is_available() else "cpu"
print(f">> Train SEDR on {adata.n_obs} observations and {adata.n_vars} genes ({device})", flush=True)
net = SEDR.Sedr(np.asarray(adata.X, dtype=np.float32), graph_dict, mode="imputation", device=device)
if par["use_dec"]:
  # train_with_dec first runs train_without_dec with its defaults (200 epochs), then n_epochs
  # epochs with the deep embedded clustering loss
  net.train_with_dec(epochs=par["n_epochs"])
else:
  net.train_without_dec(epochs=par["n_epochs"])
# recon() standardises each reconstructed gene to mean 0, sd 1; put back the gene's mean and sd
# of the normalised training data
z = np.asarray(net.recon(), dtype=np.float64)
rec = np.clip(z * gene_std[None, :] + gene_mean[None, :], 0, None)
# an observation whose reconstruction is 0 everywhere after clipping keeps its training profile
empty = rec.sum(axis=1) <= 0
rec[empty] = (sub[:, hv] if hv is not None else sub)[empty]
print(f">> {int(empty.sum())} observations with an empty reconstruction", flush=True)

# each observation keeps its training library size
if hv is not None:
  fitted = sub.copy()
  # the reconstructed genes share the counts of those genes in each observation
  hv_lib = sub[:, hv].sum(axis=1, keepdims=True)
  fitted[:, hv] = rec / np.maximum(rec.sum(axis=1, keepdims=True), 1e-12) * hv_lib
else:
  fitted = rec / np.maximum(rec.sum(axis=1, keepdims=True), 1e-12) * lib[keep_obs, None]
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
