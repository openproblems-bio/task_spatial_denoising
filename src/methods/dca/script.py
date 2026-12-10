import os
import subprocess
import tempfile

import anndata as ad
import numpy as np
import scipy.sparse as sp

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "ae_type": "nb-conddisp",
  "hidden_size": [64, 32, 64],
  "epochs": 300,
}
meta = {"name": "dca", "resources_dir": "src/methods/dca", "cpus": None}
## VIASH END

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = sp.csr_matrix(train.layers["counts"], dtype=np.float64)

# DCA drops observations and genes without counts; they are left at 0
keep_obs = np.asarray(counts.sum(axis=1)).ravel() > 0
keep_var = np.asarray(counts.sum(axis=0)).ravel() > 0
threads = meta.get("cpus") or os.cpu_count() or 1

with tempfile.TemporaryDirectory() as tmp:
  sp.save_npz(f"{tmp}/counts.npz", counts[keep_obs][:, keep_var].tocsr())
  print(f">> Run DCA on {keep_obs.sum()} observations and {keep_var.sum()} genes, {threads} threads", flush=True)
  subprocess.run(
    [
      "/opt/dca/bin/python", os.path.join(meta["resources_dir"], "dca_run.py"),
      f"{tmp}/counts.npz", f"{tmp}/denoised.npy", par["ae_type"],
      ",".join(str(h) for h in par["hidden_size"]), str(par["epochs"]), str(threads),
    ],
    check=True,
  )
  fitted = np.load(f"{tmp}/denoised.npy")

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
