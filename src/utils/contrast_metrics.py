"""Spatial contrast metrics without noise subtraction: calibration slope, cross-split direction and
the spatial power spectrum (docs/contrast_metrics.md).

The training counts and the held-out counts have independent noise, so any product of a quantity
made from the training data (a prediction, or the training counts themselves) with the held-out
counts is unbiased for the same product with the true expression. These metrics use only such
products, and no `sum T^2 - noise` subtraction.

Notation, per dataset: every profile is normalised to the same depth per cell (the mean training
depth), genes are weighted by 1/m_j (m_j the gene's mean in the normalised training counts, as in
`cell_geometry`), and the held-out counts are scaled with the training depth factors
s_i = mean training depth / training depth of i, and by (training total / held-out total), so that
they estimate the true profile at the prediction's depth.

  * P: the prediction's contrast, a cell's profile minus the mean of its neighbours (10 nearest of
    any type, or of its own type).
  * T: the same for the held-out counts; C: the same for the training counts.
  * Calibration slope beta = sum(P T) / sum(P^2). For the true contrast beta = 1; a prediction that
    shrinks the contrast too much has beta > 1, one that keeps noise or sharpens has beta < 1.
    Distance |log beta| (capped at log 1000, which is also used for beta <= 0).
  * Cross-split direction r = sum(P T) / sqrt(sum(P^2) sum(C T)): sum(C T) is unbiased for the
    true contrast's sum of squares, so r estimates the (uncentred) correlation with the true
    contrast. Distance max(1 - r, 0).
  * Relative squared error to the true contrast: (sum P^2 - 2 sum P T + sum C T) / sum C T, an
    estimate of |P - C*|^2 / |C*|^2 with C* the true contrast; in terms of beta and r it is
    r^2 / beta^2 - 2 r^2 / beta + 1. Within a dataset it ranks predictions by sum P^2 - 2 sum P T,
    unbiased without any estimate of the true size. Distance as is (clipped at 0).
  * Spatial power spectrum: the eigenvectors U of the Laplacian L = D - A of the symmetrised
    10-nearest-neighbour graph of the cells, in dyadic bands of the eigenvalue index (the constant
    eigenvector left out). A profile matrix X (centred per gene) has power sum_{k in b} |U_k^T X|^2
    in band b. The true power is estimated by the cross-split product sum_{k in b} (U_k^T C)(U_k^T T),
    with C and T the training and held-out profiles. Distance: the mean over bands of
    |log(power_pred / power_true)|, with the true power floored at 1e-4 of its total; the two
    highest bands are also reported alone (where over-smoothing shows).
  * Band-wise calibration slope: per band, beta_b = sum_{k in b} (U_k^T P)(U_k^T T) / sum_{k in b} (U_k^T P)^2
    with P and T the prediction's and the held-out profiles; distance the mean over bands of
    |log beta_b| (capped as the slope). Unlike the power ratio, it needs the prediction's pattern in
    each band to match the truth's, not only its power.

With `true` (the true expression, e.g. a simulation's `true_mu`), the held-out estimates are
replaced by the exact true quantities (for validation).
"""

import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh
from sklearn.neighbors import NearestNeighbors

LOG_CAP = float(np.log(1000.0))
POWER_FLOOR = 1e-4
WEIGHT_FLOOR = float(__import__("os").environ.get("CONTRAST_WEIGHT_FLOOR", 0))  # experimental, see weight_floor


def _normalise(x, depth):
  x = np.clip(np.asarray(x, dtype=np.float64), 0, None)
  return x / np.maximum(x.sum(axis=1, keepdims=True), 1e-12) * depth


def _row_normalise(adj):
  d = np.asarray(adj.sum(axis=1)).ravel()
  return sp.diags(np.where(d > 0, 1.0 / np.where(d > 0, d, 1), 0.0)) @ adj


def contrast_graphs(coords, cell_type=None, k=10):
  """{name: (row-normalised neighbour averaging matrix, rows with neighbours)}, as in score_boards.py."""
  n = len(coords)
  _, idx = NearestNeighbors(n_neighbors=min(max(31, k + 1), n)).fit(coords).kneighbors(coords)
  rr = np.repeat(np.arange(n), min(k, n - 1))
  cc = idx[:, 1:min(k, n - 1) + 1].ravel()
  graphs = {"spatial_contrast": (_row_normalise(sp.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(n, n))),
                                 np.ones(n, bool))}
  if cell_type is not None:
    rr, cc = [], []
    for i in range(n):
      same = [j for j in idx[i, 1:] if cell_type[j] == cell_type[i]][:k]
      rr += [i] * len(same)
      cc += same
    adj = sp.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(n, n))
    graphs["within_type_contrast"] = (_row_normalise(adj), np.asarray(adj.sum(axis=1)).ravel() > 0)
  return graphs


def laplacian_bands(coords, k=10, n_bands=6):
  """Eigenvectors of the kNN graph Laplacian, grouped in dyadic bands of the index (lowest first):
  [1, n/2^(B-1)), ..., [n/4, n/2), [n/2, n), the constant eigenvector (index 0) left out."""
  n = len(coords)
  _, idx = NearestNeighbors(n_neighbors=min(k, n - 1) + 1).fit(coords).kneighbors(coords)
  rr = np.repeat(np.arange(n), idx.shape[1] - 1)
  a = sp.csr_matrix((np.ones(len(rr)), (rr, idx[:, 1:].ravel())), shape=(n, n))
  a = ((a + a.T) > 0).astype(np.float64)
  lap = sp.diags(np.asarray(a.sum(axis=1)).ravel()) - a
  _, u = eigh(lap.toarray())
  edges = [1] + [max(n >> (n_bands - 1 - b), 2) for b in range(n_bands - 1)] + [n]
  edges = np.maximum.accumulate(edges)
  bands = [(lo, hi) for lo, hi in zip(edges[:-1], edges[1:]) if hi > lo]
  return u, bands


class ContrastReference:
  """The truth side of the new contrast metrics for one dataset; `score(x)` scores a prediction.

  test, train: held-out and training counts (cells x genes); coords: spatial coordinates;
  cell_type: labels (for the within-type contrast) or None; true: optional true expression, which
  then replaces the held-out estimates (validation only).
  """

  def __init__(self, test, train, coords, cell_type=None, true=None, k=10, n_bands=6, max_genes=2000,
               spectrum=True, weight_floor=None, weights="train"):
    train = np.asarray(train, dtype=np.float64)
    lib = np.maximum(train.sum(axis=1), 1)
    self.depth = float(lib.mean())
    train_n = train / lib[:, None] * self.depth
    gm = train_n.mean(axis=0)
    if weights != "train" and test is not None:  # experimental: gene means from the held-out (or both) counts
      tn = np.asarray(test, dtype=np.float64) * (self.depth / lib)[:, None] * (train.sum() / max(np.sum(test), 1e-12))
      gm = tn.mean(axis=0) if weights == "test" else (train_n.mean(axis=0) + tn.mean(axis=0)) / 2
    genes = np.where(gm > 0)[0]
    if len(genes) > max_genes:
      genes = genes[np.argsort(-gm[genes], kind="stable")[:max_genes]]
    self.genes = genes
    floor = WEIGHT_FLOOR if weight_floor is None else weight_floor
    self.sw = np.sqrt(1.0 / np.maximum(gm[genes], np.quantile(gm[genes], floor) if floor > 0 else 0))
    self.exact = true is not None
    if self.exact:
      truth = _normalise(true, self.depth)[:, genes]
    else:
      test = np.asarray(test, dtype=np.float64)
      truth = test * (self.depth / lib)[:, None] * (train.sum() / max(test.sum(), 1e-12))
      truth = truth[:, genes]
    cross = train_n[:, genes]  # the training side of the cross-split products
    self.graphs = {}
    for key, (avg, rows) in contrast_graphs(coords, cell_type, k).items():
      t = self._contrast(truth, avg, rows)
      true_sq = float(np.sum(t * t)) if self.exact else float(np.sum(self._contrast(cross, avg, rows) * t))
      self.graphs[key] = (avg, rows, t, true_sq)
    self.spectrum = spectrum
    if spectrum:
      self.u, self.bands = laplacian_bands(coords, k, n_bands)
      yt = self._project(truth)
      yc = yt if self.exact else self._project(cross)
      prod = (yc * yt).sum(axis=1)
      self.true_power = np.array([prod[lo:hi].sum() for lo, hi in self.bands])
      self.yt = yt
      self.n_nonpositive = int((self.true_power <= 0).sum())
      self.floor = POWER_FLOOR * max(float(np.clip(self.true_power, 0, None).sum()), 1e-300)

  def _contrast(self, x, avg, rows):
    return (x - np.asarray(avg @ x))[rows] * self.sw

  def _project(self, x):
    return self.u.T @ ((x - x.mean(axis=0)) * self.sw)

  def score(self, x):
    xn = _normalise(x, self.depth)[:, self.genes]
    out = {}
    for key, (avg, rows, t, true_sq) in self.graphs.items():
      p = self._contrast(xn, avg, rows)
      pt, pp = float(np.sum(p * t)), float(np.sum(p * p))
      beta = pt / pp if pp > 0 else np.inf
      out[key + "_beta"] = beta
      out[key + "_slope"] = min(abs(np.log(beta)), LOG_CAP) if 0 < beta < np.inf else LOG_CAP
      # the prediction's contrast larger (+, beta < 1: noisy or sharpened) or smaller (-, beta > 1: shrunk) than the truth's
      out[key + "_slope_dir"] = float(-np.sign(np.log(beta))) if 0 < beta < np.inf else (-1.0 if beta == np.inf else 0.0)
      r = pt / np.sqrt(pp * true_sq) if pp > 0 and true_sq > 0 else np.nan
      out[key + "_xr"] = r
      out[key + "_xsplit"] = max(1.0 - r, 0.0) if np.isfinite(r) else np.nan
      # squared error to the true contrast, relative to the true contrast's size: (sum P^2 - 2 sum P T) / sum(C T) + 1
      out[key + "_nmse"] = max((pp - 2 * pt) / true_sq + 1.0, 0.0) if true_sq > 0 else np.nan
    if self.spectrum:
      y = self._project(xn)
      power = np.array([(y[lo:hi] ** 2).sum() for lo, hi in self.bands])
      ratio = np.log(np.maximum(power, self.floor) / np.maximum(self.true_power, self.floor))
      out["spatial_spectrum"] = float(np.mean(np.minimum(np.abs(ratio), LOG_CAP)))
      out["spatial_spectrum_high"] = float(np.mean(np.minimum(np.abs(ratio[-2:]), LOG_CAP)))
      out["spatial_spectrum_dir"] = float(np.sign(ratio[-2:].mean()))  # high bands above (+) or below (-) the truth
      # per band, the calibration slope beta_b = sum_{k in b} (U_k^T P)(U_k^T T) / sum_{k in b} (U_k^T P)^2
      cross = (y * self.yt).sum(axis=1)
      lb = np.full(len(self.bands), LOG_CAP)
      for b, (lo, hi) in enumerate(self.bands):
        num, den = cross[lo:hi].sum(), power[b]
        if den > 0 and num > 0:
          lb[b] = min(abs(np.log(num / den)), LOG_CAP)
        out[f"spectrum_beta_b{b}"] = num / den if den > 0 else np.inf
      out["spectrum_slope"] = float(lb.mean())
      out["spectrum_slope_high"] = float(lb[-2:].mean())
      for b, v in enumerate(ratio):
        out[f"spectrum_logratio_b{b}"] = float(v)
    return out
