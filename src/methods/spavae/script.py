import contextlib
import io
import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch
from sklearn.preprocessing import MinMaxScaler

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "gp_dim": 2,
  "normal_dim": 8,
  "inducing_point_steps": 6,
  "maxiter": 5000,
  "patience": 200,
  "n_samples": 25,
  "seed": 0,
}
meta = {"name": "spavae", "temp_dir": "/tmp"}
## VIASH END

# spaVAE is not a package: the image has its source at a fixed commit
sys.path.insert(0, "/opt/spaVAE/src/spaVAE")
from preprocess import normalize  # noqa: E402
from spaVAE import SPAVAE  # noqa: E402

torch.manual_seed(par["seed"])
LOC_RANGE = 20.0  # spaVAE scales the coordinates to [0, 20] on each axis

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = sp.csr_matrix(train.layers["counts"], dtype=np.float64)
lib = np.asarray(counts.sum(axis=1)).ravel()

# observations and genes without training counts cannot be fitted and are left at 0
keep_obs = lib > 0
keep_var = np.asarray(counts.sum(axis=0)).ravel() > 0
# spaVAE's preprocessing: size factors (library size over its median) for the likelihood, and
# log-normalised, scaled counts as the input of the encoder
adata = normalize(ad.AnnData(X=counts[keep_obs][:, keep_var].toarray()), size_factors=True, normalize_input=True, logtrans_input=True)
assert adata.shape == (keep_obs.sum(), keep_var.sum()), "spaVAE's preprocessing dropped observations or genes"
size_factors = adata.obs["size_factors"].to_numpy()

# as in spaVAE's run_spaVAE.py: scaled coordinates, a grid of inducing points and the batch size
loc = MinMaxScaler().fit_transform(np.asarray(train.obsm["spatial"], dtype=np.float64)[keep_obs, :2]) * LOC_RANGE
steps = par["inducing_point_steps"]
inducing_points = np.mgrid[0:(1 + 1e-5):(1 / steps), 0:(1 + 1e-5):(1 / steps)].reshape(2, -1).T * LOC_RANGE
batch_size = 128 if adata.n_obs <= 1024 else 256 if adata.n_obs <= 2048 else 512
device = "cuda" if torch.cuda.is_available() else "cpu"

print(f">> Train spaVAE on {adata.n_obs} observations and {adata.n_vars} genes ({device})", flush=True)
# spaVAE's default hyperparameters
model = SPAVAE(
  input_dim=adata.n_vars, GP_dim=par["gp_dim"], Normal_dim=par["normal_dim"], encoder_layers=[128, 64],
  decoder_layers=[128], noise=0, encoder_dropout=0, decoder_dropout=0, fixed_inducing_points=True,
  initial_inducing_points=inducing_points, fixed_gp_params=False, kernel_scale=20.0, N_train=adata.n_obs,
  KL_loss=0.025, dynamicVAE=True, init_beta=10, min_beta=4, max_beta=25, dtype=torch.float64, device=device,
)
log = io.StringIO()
with contextlib.redirect_stdout(log):  # spaVAE prints several lines per epoch
  model.train_model(
    pos=loc, ncounts=adata.X, raw_counts=adata.raw.X, size_factors=size_factors, lr=1e-3, weight_decay=1e-6,
    batch_size=batch_size, num_samples=1, train_size=0.95, maxiter=par["maxiter"], patience=par["patience"],
    save_model=False, model_weights=f"{meta['temp_dir']}/spavae_model.pt",
  )
print(log.getvalue().strip().splitlines()[-1], flush=True)

print(">> Posterior mean expression", flush=True)
# spaVAE computes the Gaussian process posterior of each batch from that batch alone: batches of
# random observations, as in training, rather than of neighbours in the order of the dataset
order = np.random.RandomState(par["seed"]).permutation(adata.n_obs)
with torch.no_grad():
  mean = model.batching_denoise_counts(X=loc[order], Y=adata.X[order], n_samples=par["n_samples"], batch_size=batch_size)
# the decoder's mean is per unit size factor; times the size factor, it is the expected training count
fitted = np.empty_like(mean)
fitted[order] = mean * size_factors[order, None]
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
