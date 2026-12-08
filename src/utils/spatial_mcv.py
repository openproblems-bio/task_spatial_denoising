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

DATASET_METADATA = [
  "dataset_id", "dataset_name", "dataset_url", "dataset_reference",
  "dataset_summary", "dataset_description", "dataset_organism",
]


def plain_strings(adata):
  """Store obs/var names and string columns as plain object arrays.

  Tables read from zarr v3 stores can use pandas' nullable string arrays, which anndata does
  not write by default (`allow_write_nullable_strings`).
  """
  import pandas as pd

  for df in [adata.obs, adata.var]:
    df.index = pd.Index(np.asarray(df.index.astype(str), dtype=object))
    for col in df.columns:
      if pd.api.types.is_string_dtype(df[col]) and not isinstance(df[col].dtype, pd.CategoricalDtype):
        df[col] = np.asarray(df[col].astype(str), dtype=object)
  return adata


def read_anndata(path):
  """Read an AnnData from .h5ad, .anndata.zarr, or the `table` of a SpatialData zarr store.

  For a SpatialData store, the dataset metadata stored in the attributes of the store
  (`dataset_id`, `dataset_name`, ...) is copied to `.uns` of the table.
  """
  import json

  path = Path(path)
  if path.suffix == ".h5ad":
    return plain_strings(ad.read_h5ad(path))
  table = path / "tables" / "table"
  if not table.exists():
    return plain_strings(ad.read_zarr(path))
  adata = plain_strings(ad.read_zarr(table))
  attrs = {}
  if (path / "zarr.json").exists():  # zarr v3
    attrs = json.loads((path / "zarr.json").read_text()).get("attributes", {})
  elif (path / ".zattrs").exists():  # zarr v2
    attrs = json.loads((path / ".zattrs").read_text())
  for key in DATASET_METADATA:
    if key in attrs and key not in adata.uns:
      adata.uns[key] = attrs[key]
  return adata


def spatial_coordinates(adata, obsm_key="spatial"):
  """The (n_obs, 2) spatial coordinates: `obsm[obsm_key]`, or else a pair of `obs` columns."""
  if obsm_key in adata.obsm:
    return np.asarray(adata.obsm[obsm_key], dtype=float)[:, :2]
  for x, y in [("x", "y"), ("array_col", "array_row"), ("col", "row")]:
    if x in adata.obs and y in adata.obs:
      print(f">> No obsm['{obsm_key}']; using obs['{x}'], obs['{y}'] as coordinates", flush=True)
      return adata.obs[[x, y]].to_numpy(dtype=float)
  raise ValueError(f"No spatial coordinates: neither obsm['{obsm_key}'] nor a pair of coordinate columns in obs")


def fill_dataset_metadata(uns):
  """Fill the required dataset metadata that is missing with the dataset id."""
  if "dataset_id" not in uns:
    raise ValueError("The dataset has no uns['dataset_id']")
  for key in ["dataset_name", "dataset_summary", "dataset_description"]:
    if not isinstance(uns.get(key), str) or uns.get(key) in ["", "..."]:
      uns[key] = str(uns["dataset_id"])
  return uns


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


def cluster_observations(counts, n_clusters=10, n_pcs=30, seed=0):
  """k-means cluster labels (0 .. n_clusters - 1) of the observations, on PCA of log CP10k."""
  from sklearn.cluster import KMeans
  from sklearn.decomposition import TruncatedSVD

  counts = sp.csr_matrix(counts, dtype=np.float64)
  n_obs, n_vars = counts.shape
  lib = np.asarray(counts.sum(axis=1)).ravel()
  norm = sp.diags(1e4 / np.maximum(lib, 1)) @ counts
  norm.data = np.log1p(norm.data)
  n_comp = int(min(n_pcs, n_obs - 1, n_vars - 1))
  emb = TruncatedSVD(n_components=n_comp, random_state=seed).fit_transform(norm)
  labels = KMeans(n_clusters=int(min(n_clusters, n_obs)), n_init=4, random_state=seed).fit_predict(emb)
  # renumber, in case a cluster is empty
  return np.unique(labels, return_inverse=True)[1]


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


def estimate_nb_overdispersion_clustered(counts, n_clusters=10, n_pcs=30, seed=0, min_b=1e-2, max_b=1e4):
  """Per-gene NB size parameter b, estimated around cluster-level means.

  A global method-of-moments estimate treats differences in expression between cell types or
  regions as overdispersion, which underestimates b. Here, the observations are clustered
  (k-means on PCA of log CP10k) and each count gets its own mean, mu_ij = lib_i * p_cj, where
  p_cj is the share of gene j in the counts of cluster c. With E[(x - mu)^2 - x] = mu^2 / b:

      b_j = sum_i mu_ij^2 / sum_i ((x_ij - mu_ij)^2 - x_ij)

  computed without densifying the count matrix.
  """
  counts = sp.csr_matrix(counts, dtype=np.float64)
  n_obs, n_vars = counts.shape
  lib = np.asarray(counts.sum(axis=1)).ravel()
  labels = cluster_observations(counts, n_clusters, n_pcs, seed)
  n_clusters = int(labels.max()) + 1

  # cluster indicator (n_clusters x n_obs)
  ind = sp.csr_matrix((np.ones(n_obs), (labels, np.arange(n_obs))), shape=(n_clusters, n_obs))
  lib_c = ind @ lib                                           # sum of lib per cluster
  p = np.asarray((ind @ counts).todense()) / np.maximum(lib_c, 1)[:, None]  # (clusters x genes)

  # sums over observations, per gene
  sum_mu2 = ((ind @ lib ** 2)[:, None] * p ** 2).sum(axis=0)
  sum_x_mu = (np.asarray((ind @ sp.diags(lib) @ counts).todense()) * p).sum(axis=0)
  sum_x2 = np.asarray(counts.multiply(counts).sum(axis=0)).ravel()
  sum_x = np.asarray(counts.sum(axis=0)).ravel()
  excess = sum_x2 - 2 * sum_x_mu + sum_mu2 - sum_x

  with np.errstate(divide="ignore", invalid="ignore"):
    b = np.where(excess > 0, sum_mu2 / excess, max_b)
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


def poisson_deviance(y_pred, y_true, eps=1e-6):
  """`poisson_nll(y_pred, y_true)` minus its minimum, `poisson_nll(y_true, y_true)`.

  Half the mean Poisson deviance: non-negative, 0 only when y_pred == y_true, and free of the
  data-dependent offset that makes the raw loss incomparable across datasets and scales.
  """
  return poisson_nll(y_pred, y_true, eps) - poisson_nll(y_true, y_true, eps)


def relative_improvement(loss_method, loss_baseline):
  """Fraction of the baseline's loss removed by the method: 1 - loss_method / loss_baseline.

  For a loss whose minimum is 0 (e.g. MSE, Poisson deviance): 0 = as good as the baseline,
  1 = loss 0 (the held-out counts are matched exactly), < 0 = worse than the baseline.
  """
  if loss_baseline <= 0:
    return float("nan")
  return float(1 - loss_method / loss_baseline)


def local_contrast(x, avg):
  """Expression of each observation minus the (weighted) mean of its spatial neighbours."""
  return x - np.asarray(avg @ x)


def contrast_noise_variance(y, avg):
  """Poisson noise variance of `local_contrast(y, avg)` for held-out counts y, estimated from y.

  With y_ij Poisson and independent, Var(y_ij - sum_n w_in y_nj) = mu_ij + sum_n w_in^2 mu_nj,
  and y is an unbiased estimate of mu. `avg` must not contain the diagonal.
  """
  return y + np.asarray(avg.multiply(avg) @ y)


def _expected_sqrt_grid(mu_max=64.0, n=4097):
  """E[sqrt(X)] for X ~ Poisson(mu), on a grid of mu in [0, mu_max], by summing over the pmf."""
  from scipy.stats import poisson

  mu = np.linspace(0, mu_max, n)
  k = np.arange(int(mu_max + 12 * np.sqrt(mu_max) + 30))
  pmf = poisson.pmf(k[None, :], mu[:, None])
  return mu, pmf @ np.sqrt(k)


_SQRT_GRID = None


def expected_sqrt_poisson(mu):
  """E[sqrt(X)] for X ~ Poisson(mu), elementwise.

  Exact (interpolated on a fine grid) for mu <= 64; above that, the asymptotic expansion
  sqrt(mu) - 1 / (8 sqrt(mu)) - 7 / (128 mu^1.5), which is accurate to < 1e-5 there. As in
  `molecular_cross_validation.util.expected_sqrt` (Batson et al. 2019).
  """
  global _SQRT_GRID
  if _SQRT_GRID is None:
    _SQRT_GRID = _expected_sqrt_grid()
  grid_mu, grid_val = _SQRT_GRID
  mu = np.clip(np.asarray(mu, dtype=np.float64), 0, None)
  out = np.interp(mu, grid_mu, grid_val)
  large = mu > grid_mu[-1]
  if large.any():
    m = mu[large]
    out[large] = np.sqrt(m) - 1 / (8 * np.sqrt(m)) - 7 / (128 * m ** 1.5)
  return out


def sqrt_mse(y_pred, y_true):
  """MSE on the sqrt scale, corrected for the nonlinearity of the sqrt (Batson et al. 2019).

  `y_pred` is the predicted Poisson rate of the held-out counts `y_true`. Comparing sqrt(y_true)
  with sqrt(y_pred) would be biased, since E[sqrt(y)] < sqrt(E[y]), most strongly for the low
  counts of the held-out data. Instead sqrt(y_true) is compared with E[sqrt(Poisson(y_pred))],
  whose expected error is minimised by the true rate.
  """
  return float(np.mean((np.sqrt(y_true) - expected_sqrt_poisson(y_pred)) ** 2))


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


# ---------------------------------------------------------------------------
# marker genes and double positives
# ---------------------------------------------------------------------------

def select_markers(observed, labels, fold=3, min_detect=0.1, min_cells=20, max_markers=None):
  """Marker genes of each cell type or cluster, chosen from the spatial data itself.

  A gene is a marker of type t if its mean expression share (counts / total counts of the
  observation) in t is at least `fold` times that in every other type, and it is detected in at
  least a fraction `min_detect` of t's observations. Types with fewer than `min_cells`
  observations get no markers and are not compared against. With `max_markers`, only that many
  markers are kept per type: those with the highest ratio to the next highest type (ties broken by
  the mean share in t).

  Returns {type: boolean mask over the genes}, for the types that have markers.
  """
  observed = np.asarray(observed, dtype=np.float64)
  labels = np.asarray(labels)
  prop = observed / np.maximum(observed.sum(axis=1, keepdims=True), 1)
  big = [t for t in np.unique(labels) if (labels == t).sum() >= min_cells]
  mean = {t: prop[labels == t].mean(axis=0) for t in big}
  markers = {}
  for t in big:
    others = [mean[u] for u in big if u != t]
    if not others:
      continue
    top_other = np.max(others, axis=0)
    detected = (observed[labels == t] > 0).mean(axis=0)
    is_marker = (detected >= min_detect) & (mean[t] >= fold * top_other) & (mean[t] > 0)
    if max_markers is not None and is_marker.sum() > max_markers:
      with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(top_other > 0, mean[t] / top_other, np.inf)
      ranked = np.lexsort((-mean[t], -ratio))  # by ratio, then by share, both descending
      is_marker = np.isin(np.arange(is_marker.size), ranked[is_marker[ranked]][:max_markers])
    if is_marker.any():
      markers[t] = is_marker
  return markers


def marker_pairs(markers):
  """The markers of `select_markers` as one list of gene indices, the type of each, and the pairs
  (indices into that list) of markers of different types."""
  genes = [g for m in markers.values() for g in np.where(m)[0]]
  types = [t for t, m in markers.items() for _ in range(int(m.sum()))]
  pairs = [(a, b) for a in range(len(genes)) for b in range(a + 1, len(genes)) if types[a] != types[b]]
  return np.asarray(genes, dtype=int), np.asarray(types), np.asarray(pairs, dtype=int).reshape(-1, 2)


def _posterior_positive(x, rate_neg, rate_pos, weight_pos, eps=1e-12):
  """Posterior probability of the positive component of a two-component Poisson mixture."""
  from scipy.special import expit

  lo, hi = np.maximum(rate_neg, eps), np.maximum(rate_pos, eps)
  w = np.clip(weight_pos, eps, 1 - eps)
  return expit(np.log(w / (1 - w)) + x * np.log(hi / lo) - (hi - lo))


def fit_poisson_mixture(x, max_iter=1000, tol=1e-6):
  """A two-component Poisson mixture for each column of x, fitted by expectation maximisation.

  Adapted from `double_positive_pmm` of the resolVI paper
  (github.com/YosefLab/resolvi-reproducibility, `_utils.py`), which fits one per marker gene with
  pomegranate on the GPU. There, the two rates start at 0.001 and 0.5 and move only slowly
  (inertia 0.99 and 0.999), which keeps the boundary between the components close to 0 counts: a
  cell is positive as soon as a gene is detected. On denoised values, which are rarely exactly 0,
  that would make almost every cell positive. Here the EM runs to convergence, starting from the
  top 10% of each column as the positive component, on the CPU and for all columns at once. x may
  be continuous: the Poisson log likelihood x log(rate) - rate is defined for any x >= 0, and the
  log(x!) term is the same for both components.

  Returns a dict with the rate of the negative (`rate_neg`) and of the positive component
  (`rate_pos`, the higher one), and the weight of the positive component (`weight_pos`), one value
  per column.
  """
  x = np.clip(np.asarray(x, dtype=np.float64), 0, None)
  n = x.shape[0]
  n_top = max(1, int(np.ceil(0.1 * n)))
  xs = np.sort(x, axis=0)
  rate_pos = xs[n - n_top:].mean(axis=0)
  rate_neg = xs[: n - n_top].mean(axis=0) if n > n_top else rate_pos / 2
  weight_pos = np.full(x.shape[1], n_top / n)
  for _ in range(max_iter):
    r = _posterior_positive(x, rate_neg, rate_pos, weight_pos)
    new_weight = r.mean(axis=0)
    new_pos = (r * x).sum(axis=0) / np.maximum(r.sum(axis=0), 1e-12)
    new_neg = ((1 - r) * x).sum(axis=0) / np.maximum((1 - r).sum(axis=0), 1e-12)
    # the positive component is the one with the higher rate
    swap = new_pos < new_neg
    new_pos, new_neg = np.where(swap, new_neg, new_pos), np.where(swap, new_pos, new_neg)
    new_weight = np.where(swap, 1 - new_weight, new_weight)
    change = max(
      np.max(np.abs(new_pos - rate_pos) / np.maximum(rate_pos, 1e-6), initial=0),
      np.max(np.abs(new_neg - rate_neg) / np.maximum(rate_neg, 1e-6), initial=0),
      np.max(np.abs(new_weight - weight_pos), initial=0),
    )
    rate_pos, rate_neg, weight_pos = new_pos, new_neg, new_weight
    if change < tol:
      break
  return {"rate_neg": rate_neg, "rate_pos": rate_pos, "weight_pos": weight_pos}


def positive_calls(x, fit, min_separation=0.01):
  """Whether each observation (row) is in the positive component of its column's Poisson mixture:
  the posterior probability of that component is above 1/2, as `predict` of pomegranate.

  A column whose two rates are within `min_separation` (relative) of each other has no positive
  observations: the fit has collapsed into a single population. This happens when the values vary
  less than Poisson counts would, e.g. after smoothing, and the two-component model cannot be fitted."""
  x = np.clip(np.asarray(x, dtype=np.float64), 0, None)
  p = _posterior_positive(x, fit["rate_neg"], fit["rate_pos"], fit["weight_pos"])
  return (p > 0.5) & (fit["rate_neg"] < (1 - min_separation) * fit["rate_pos"])


def double_positive_rates(pos, pairs):
  """The double-positive rate of each pair (i, j) of columns of the boolean matrix `pos`, as in the
  resolVI paper: the observations positive for both, divided by those positive for either (a
  Jaccard index). NaN where no observation is positive for either."""
  pos = np.asarray(pos, dtype=np.float64)
  pairs = np.asarray(pairs, dtype=int).reshape(-1, 2)
  both = pos.T @ pos
  n_pos = np.diag(both)
  i, j = pairs[:, 0], pairs[:, 1]
  either = n_pos[i] + n_pos[j] - both[i, j]
  with np.errstate(divide="ignore", invalid="ignore"):
    return np.where(either > 0, both[i, j] / either, np.nan)


def double_positive_scores(x, genes, gene_types, labels, pairs):
  """Double positives of the marker pairs in the expression x (observations x all genes).

  The Poisson mixture of each marker gene is fitted on x itself. Returns a dict with the `fit`,
  the `positive` calls (observations x markers), the `double_positive` rate of each pair (NaN where
  no observation is positive for either gene), and, per marker, the fraction of the observations of
  its own type (`labels`) that are positive for it (`own_positive`).
  """
  xm = np.asarray(x, dtype=np.float64)[:, genes]
  labels = np.asarray(labels)
  fit = fit_poisson_mixture(xm)
  pos = positive_calls(xm, fit)
  own = np.array([pos[labels == t, k].mean() for k, t in enumerate(gene_types)])
  return {"fit": fit, "positive": pos, "double_positive": double_positive_rates(pos, pairs), "own_positive": own}
