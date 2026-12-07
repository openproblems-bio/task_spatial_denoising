"""Shared helpers for the spatial denoising task.

Used by the data processor, the metrics and the baseline methods. Each component lists this
file as a resource and imports it from `meta["resources_dir"]`.
"""

from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors


# ---------------------------------------------------------------------------
# io
# ---------------------------------------------------------------------------

def read_anndata(path):
  """Read an AnnData from .h5ad, .anndata.zarr, or the `table` of a SpatialData zarr store."""
  path = Path(path)
  if path.suffix == ".h5ad":
    return ad.read_h5ad(path)
  table = path / "tables" / "table"
  if table.exists():
    return ad.read_zarr(table)
  return ad.read_zarr(path)


def to_dense(x, dtype=np.float64):
  if sp.issparse(x):
    x = x.toarray()
  return np.asarray(x, dtype=dtype)


def to_csr_int(x):
  x = sp.csr_matrix(x)
  x.data = np.rint(x.data).astype(np.int64)
  x.eliminate_zeros()
  return x


# ---------------------------------------------------------------------------
# subsetting
# ---------------------------------------------------------------------------

def spatial_crop(coords, n_obs, random_state):
  """Indices of a spatially contiguous patch of `n_obs` observations.

  The patch is the `n_obs` observations closest to a centre drawn from the observations in the
  inner half of the tissue (so the patch rarely touches the tissue border). Unlike a random
  subsample, this keeps the spatial neighbourhoods intact.
  """
  coords = np.asarray(coords, dtype=float)
  if n_obs >= coords.shape[0]:
    return np.arange(coords.shape[0])
  centroid = np.median(coords, axis=0)
  dist_to_centroid = np.linalg.norm(coords - centroid, axis=1)
  inner = np.where(dist_to_centroid <= np.quantile(dist_to_centroid, 0.5))[0]
  centre = coords[random_state.choice(inner)]
  dist = np.linalg.norm(coords - centre, axis=1)
  return np.sort(np.argpartition(dist, n_obs - 1)[:n_obs])


# ---------------------------------------------------------------------------
# count splitting
# ---------------------------------------------------------------------------

def split_poisson(counts, train_frac, random_state):
  """Binomial thinning (molecular cross-validation, Batson et al. 2019).

  If X ~ Poisson(mu), the train and test parts are independent Poisson(p * mu) and
  Poisson((1 - p) * mu) variables.
  """
  counts = to_csr_int(counts)
  train = counts.copy()
  train.data = random_state.binomial(counts.data, train_frac)
  test = counts.copy()
  test.data = counts.data - train.data
  train.eliminate_zeros()
  test.eliminate_zeros()
  return train, test


def estimate_nb_overdispersion(counts, min_b=1e-2, max_b=1e4):
  """Per-gene NB size parameter b (var = mu + mu^2 / b) by the method of moments.

  Genes without detectable overdispersion get `max_b` (i.e. close to Poisson).
  """
  counts = sp.csr_matrix(counts, dtype=np.float64)
  mu = np.asarray(counts.mean(axis=0)).ravel()
  ex2 = np.asarray(counts.multiply(counts).mean(axis=0)).ravel()
  var = ex2 - mu ** 2
  excess = var - mu
  with np.errstate(divide="ignore", invalid="ignore"):
    b = np.where(excess > 0, mu ** 2 / excess, max_b)
  return np.clip(np.nan_to_num(b, nan=max_b, posinf=max_b), min_b, max_b)


def split_negative_binomial(counts, train_frac, random_state, b=None):
  """Negative binomial count splitting (Neufeld et al. 2023, arXiv:2307.12985).

  If X ~ NB(mu, b), drawing X_train | X ~ BetaBinomial(X, p * b, (1 - p) * b) gives independent
  NB(p * mu, p * b) and NB((1 - p) * mu, (1 - p) * b) parts. `b` is estimated per gene when not
  given. Mis-specified `b` breaks independence, which is part of what this option is for.
  """
  counts = to_csr_int(counts).tocoo()
  if b is None:
    b = estimate_nb_overdispersion(counts)
  b_ij = b[counts.col]
  q = random_state.beta(train_frac * b_ij, (1 - train_frac) * b_ij)
  train_data = random_state.binomial(counts.data, q)
  shape = counts.shape
  train = sp.csr_matrix((train_data, (counts.row, counts.col)), shape=shape)
  test = sp.csr_matrix((counts.data - train_data, (counts.row, counts.col)), shape=shape)
  train.eliminate_zeros()
  test.eliminate_zeros()
  return train, test


# ---------------------------------------------------------------------------
# spatial graphs
# ---------------------------------------------------------------------------

def spatial_knn_graph(coords, k, include_self=True):
  """Binary (n_obs x n_obs) CSR adjacency of the k nearest spatial neighbours.

  With `include_self`, row i contains i itself plus its k - 1 nearest neighbours, so every
  neighbourhood ("meta-spot") has exactly k members.
  """
  coords = np.asarray(coords, dtype=float)
  n = coords.shape[0]
  k = int(min(k, n))
  n_query = k if include_self else min(k + 1, n)
  _, idx = NearestNeighbors(n_neighbors=n_query).fit(coords).kneighbors(coords)
  if not include_self:
    idx = idx[:, 1:]
  rows = np.repeat(np.arange(n), idx.shape[1])
  return sp.csr_matrix((np.ones(rows.size), (rows, idx.ravel())), shape=(n, n))


def row_normalize(adj):
  deg = np.asarray(adj.sum(axis=1)).ravel()
  deg[deg == 0] = 1
  return sp.diags(1.0 / deg) @ adj


# ---------------------------------------------------------------------------
# metric helpers
# ---------------------------------------------------------------------------

def rescale_prediction(denoised, train_sum, test_sum):
  """Rescale denoised values from the scale of the training counts to that of the held-out counts."""
  return np.clip(to_dense(denoised), 0, None) * (test_sum / train_sum)


def poisson_nll(y_pred, y_true, eps=1e-6):
  """Mean Poisson negative log likelihood (up to the log(y!) term) of y_true given rate y_pred.

  Same as `molecular_cross_validation.mcv_sweep.poisson_nll_loss(y_pred, y_true)`.
  """
  return float(np.mean(y_pred - y_true * np.log(y_pred + eps)))


def log_cp10k(x, target_sum=1e4):
  x = to_dense(x)
  lib = x.sum(axis=1, keepdims=True)
  lib[lib == 0] = 1
  return np.log1p(x / lib * target_sum)


def mse(a, b):
  return float(np.mean((a - b) ** 2))


def pearson(a, b):
  a = np.ravel(a) - np.mean(a)
  b = np.ravel(b) - np.mean(b)
  denom = np.sqrt((a ** 2).sum() * (b ** 2).sum())
  return float((a * b).sum() / denom) if denom > 0 else 0.0


def check_prediction(solution, prediction):
  assert prediction.n_obs == solution.n_obs and prediction.n_vars == solution.n_vars, (
    f"prediction shape {prediction.shape} does not match solution shape {solution.shape}"
  )
  assert (prediction.obs_names == solution.obs_names).all(), "obs_names of prediction and solution differ"
  assert (prediction.var_names == solution.var_names).all(), "var_names of prediction and solution differ"
  denoised = to_dense(prediction.layers["denoised"])
  assert np.isfinite(denoised).all(), "prediction contains non-finite values"
  return denoised


def score_json(solution, prediction, metric_ids, metric_values):
  return {
    "dataset_id": str(solution.uns["dataset_id"]),
    "normalization_id": str(prediction.uns.get("normalization_id", "counts")),
    "method_id": str(prediction.uns["method_id"]),
    "metric_ids": list(metric_ids),
    "metric_values": [float(v) for v in metric_values],
  }
