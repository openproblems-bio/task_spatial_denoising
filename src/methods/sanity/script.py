import os
import subprocess
import tempfile

import anndata as ad
import numpy as np
import scipy.io
import scipy.sparse as sp

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "variance_method": "MAP",
}
meta = {"name": "sanity", "cpus": None}
## VIASH END

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = sp.csr_matrix(train.layers["counts"], dtype=np.float64)
lib = np.asarray(counts.sum(axis=1)).ravel()

# observations and genes without counts are left at 0
keep_obs = lib > 0
keep_var = np.asarray(counts.sum(axis=0)).ravel() > 0
threads = meta.get("cpus") or os.cpu_count() or 1

with tempfile.TemporaryDirectory() as tmp:
  # genes x cells, sorted by gene so that Sanity reads it without sorting it first
  mat = sp.coo_matrix(counts[keep_obs][:, keep_var].T.tocsr())
  scipy.io.mmwrite(f"{tmp}/counts.mtx", mat, field="integer")
  np.savetxt(f"{tmp}/genes.txt", np.arange(mat.shape[0]), fmt="%d")
  np.savetxt(f"{tmp}/cells.txt", np.arange(mat.shape[1]), fmt="%d")
  os.makedirs(f"{tmp}/out")
  print(f">> Run Sanity on {mat.shape[1]} observations and {mat.shape[0]} genes, {threads} threads", flush=True)
  subprocess.run(
    [
      "Sanity", "-f", f"{tmp}/counts.mtx", "-mtx_genes", f"{tmp}/genes.txt", "-mtx_cells", f"{tmp}/cells.txt",
      "-d", f"{tmp}/out", "-n", str(threads), "-v_m", par["variance_method"], "-npy",
    ],
    check=True,
  )
  ltq = np.load(f"{tmp}/out/ltqs_posterior.npy").astype(np.float64)  # genes x cells
  # rows and columns in the order of the input
  gene_order = np.loadtxt(f"{tmp}/out/geneID.txt", dtype=int, ndmin=1)
  cell_order = np.loadtxt(f"{tmp}/out/cellID.txt", dtype=int, ndmin=1)
  assert len(gene_order) == mat.shape[0] and len(cell_order) == mat.shape[1], "Sanity left out genes or cells"
  ltq[gene_order[:, None], cell_order[None, :]] = ltq.copy()

# share exp(LTQ) (the log-normal's median, not its mean: exp(err^2/2) inflates uncertain genes, up to
# shares summing to ~30 per cell on sparse whole-transcriptome data), renormalised to sum to 1 per
# observation, times the observation's library size
share = np.exp(ltq).T
share /= share.sum(axis=1, keepdims=True)
denoised = np.zeros(counts.shape, dtype=np.float64)
denoised[np.ix_(keep_obs, keep_var)] = share * lib[keep_obs, None]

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
