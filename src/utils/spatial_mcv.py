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


def read_transcripts(path, adata, min_qv=20):
  """Molecule positions of a SpatialData store with `points/transcripts` (e.g. Xenium), or None.

  Returns a data frame with the observation (`cell`, an obs name of `adata`, empty for molecules
  outside the observations), the gene (`gene`, a var name), the position (`x`, `y`, scaled to the
  coordinates of the table with the scale transformation of the points) and `qv`. Molecules with
  a quality value below `min_qv` are left out, as Xenium leaves them out of its counts. Duplicate
  molecules (same `transcript_id`) are dropped.
  """
  import json

  import pandas as pd

  points = Path(path) / "points" / "transcripts"
  if not points.exists():
    return None
  tx = pd.read_parquet(points / "points.parquet")
  if "transcript_id" in tx:
    tx = tx.drop_duplicates("transcript_id")
  if "qv" in tx:
    tx = tx[tx["qv"] >= min_qv]
  # the positions are scaled to the coordinate system of the table; only a scale is handled
  scale = 1.0
  for meta in ["zarr.json", ".zattrs"]:
    if (points / meta).exists():
      attrs = json.loads((points / meta).read_text())
      transforms = attrs.get("attributes", attrs).get("coordinateTransformations", [])
      if any(tr.get("type") not in ("scale", "identity") for tr in transforms):
        print(">> Molecule positions have a transformation other than a scale; not used", flush=True)
        return None
      for tr in transforms:
        if tr.get("type") == "scale":
          scale = float(tr["scale"][0])
  cell_ids = adata.obs["cell_id"].astype(str).values if "cell_id" in adata.obs else adata.obs_names.astype(str)
  cell_index = pd.Index(cell_ids)
  gene_names = adata.var["feature_name"].astype(str).values if "feature_name" in adata.var else adata.var_names.astype(str)
  gene_index = pd.Index(gene_names)
  ci = cell_index.get_indexer(tx["cell_id"].astype(str)) if "cell_id" in tx else np.full(len(tx), -1)
  gi = gene_index.get_indexer(tx["feature_name"].astype(str))
  keep = gi >= 0
  obs_names = np.asarray(adata.obs_names.astype(str))
  out = pd.DataFrame({
    "cell": np.where(ci[keep] >= 0, obs_names[np.maximum(ci[keep], 0)], ""),
    "gene": np.asarray(adata.var_names.astype(str))[gi[keep]],
    "x": tx["x"].to_numpy(float)[keep] * scale,
    "y": tx["y"].to_numpy(float)[keep] * scale,
    "qv": tx["qv"].to_numpy(float)[keep] if "qv" in tx else np.full(keep.sum(), 40.0),
  })
  return out


def training_transcripts(tx, train_counts, obs_names, var_names, coords, train_frac, random_state):
  """The molecules of the training set, for methods that use molecule positions.

  The counts are split before the molecules, so for each observation and gene, as many of its
  molecules as it has training counts are chosen at random (molecules of one observation and gene
  are exchangeable, so this is a random split of the molecules). Held-out molecules are never
  included. Molecules outside the observations (in no observation's counts) are kept with
  probability `train_frac`, within the area of the observations. If the table has fewer molecules
  than the counts (e.g. at the edge of a crop), the rest are missing.
  """
  import pandas as pd

  obs_index = pd.Index(np.asarray(obs_names).astype(str))
  var_index = pd.Index(np.asarray(var_names).astype(str))
  in_cell = tx["cell"].to_numpy() != ""
  cells = tx[in_cell]
  ci, gi = obs_index.get_indexer(cells["cell"]), var_index.get_indexer(cells["gene"])
  ok = (ci >= 0) & (gi >= 0)
  cells, ci, gi = cells[ok], ci[ok], gi[ok]
  k = np.asarray(sp.csr_matrix(train_counts)[ci, gi]).ravel()
  order = random_state.permutation(len(cells))
  cells, ci, gi, k = cells.iloc[order], ci[order], gi[order], k[order]
  rank = pd.Series(np.zeros(len(cells))).groupby([ci, gi]).cumcount().to_numpy()
  chosen = cells[rank < k]
  outside = tx[~in_cell & tx["gene"].isin(var_index)]
  lo, hi = np.min(coords, axis=0), np.max(coords, axis=0)
  inside = (outside["x"].between(lo[0], hi[0]) & outside["y"].between(lo[1], hi[1])).to_numpy()
  outside = outside[inside & (random_state.uniform(size=len(outside)) < train_frac)]
  return pd.concat([chosen, outside], ignore_index=True)


def move_edge_molecules(tx, counts, obs_names, var_names, coords, frac):
  """Simulate segmentation errors: reassign the training molecules nearest to another cell.

  For each training molecule with a position (`tx`, from `training_transcripts`), the ratio of its
  distance to its own cell's centre and to the nearest other cell's centre says how close it is to
  the edge between them. The molecules with the highest ratio, `frac` of the training counts in
  all, are reassigned to that other cell, as a segmentation that draws the boundary in the wrong
  place would. Their positions do not change. Returns the new training counts, the molecules with
  their new cells, and the median ratio of the moved molecules.
  """
  import pandas as pd
  from scipy.spatial import cKDTree

  obs_index = pd.Index(np.asarray(obs_names).astype(str))
  var_index = pd.Index(np.asarray(var_names).astype(str))
  tx = tx.reset_index(drop=True).copy()
  idx = np.where(tx["cell"].to_numpy() != "")[0]
  ci = obs_index.get_indexer(tx["cell"].to_numpy()[idx])
  gi = var_index.get_indexer(tx["gene"].to_numpy()[idx])
  ok = (ci >= 0) & (gi >= 0)
  idx, ci, gi = idx[ok], ci[ok], gi[ok]
  coords = np.asarray(coords, dtype=float)[:, :2]
  pos = tx[["x", "y"]].to_numpy(float)[idx]
  dist, nn = cKDTree(coords).query(pos, k=2)
  own_first = nn[:, 0] == ci
  other = np.where(own_first, nn[:, 1], nn[:, 0])
  d_other = np.where(own_first, dist[:, 1], dist[:, 0])
  ratio = np.linalg.norm(pos - coords[ci], axis=1) / np.maximum(d_other, 1e-12)
  n_move = int(min(round(frac * float(counts.sum())), len(idx)))
  move = np.argsort(-ratio, kind="stable")[:n_move]
  delta = sp.csr_matrix(
    (np.concatenate([-np.ones(n_move), np.ones(n_move)]),
     (np.concatenate([ci[move], other[move]]), np.concatenate([gi[move], gi[move]]))),
    shape=counts.shape,
  )
  counts = to_csr_int(sp.csr_matrix(counts) + delta)
  cells = tx["cell"].to_numpy(dtype=object)
  cells[idx[move]] = np.asarray(obs_index)[other[move]]
  tx["cell"] = cells
  return counts, tx, float(np.median(ratio[move])) if n_move else float("nan")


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


def add_spillover(counts, coords, frac, k, random_state, kernel="gaussian", block=2000):
  """Move a random fraction `frac` of each observation's molecules to its `k` nearest neighbours.

  Simulates molecules assigned to the wrong cell or spot (segmentation errors, diffusion, spot
  swapping in Visium): every molecule of observation j leaves it with probability `frac` and goes
  to one of its k nearest spatial neighbours. With `kernel="gaussian"`, a neighbour at distance d
  is chosen with weight exp(-d^2 / (2 s^2)), with s the median distance between nearest
  neighbours, so most molecules go to the closest neighbours and few further away (as SpotClean
  models spot swapping); with `kernel="uniform"`, every neighbour is equally likely. The total
  number of molecules does not change. Done in blocks of genes to limit memory.
  """
  counts = to_csr_int(counts)
  k = int(min(k, counts.shape[0] - 1))
  if frac <= 0 or k < 1:
    return counts
  dist, idx = NearestNeighbors(n_neighbors=k + 1).fit(np.asarray(coords, dtype=float)).kneighbors(coords)
  dist, idx = dist[:, 1:], idx[:, 1:]
  if kernel == "gaussian":
    scale = max(float(np.median(dist[:, 0])), 1e-12)
    weight = np.exp(-(dist ** 2) / (2 * scale ** 2))
  else:
    weight = np.ones_like(dist)
  weight = weight / weight.sum(axis=1, keepdims=True)
  # conditional probabilities, to draw the multinomial over the neighbours as a series of binomials
  remaining = np.cumsum(weight[:, ::-1], axis=1)[:, ::-1]
  cond = np.clip(weight / np.maximum(remaining, 1e-300), 0, 1)
  blocks = []
  for start in range(0, counts.shape[1], block):
    x = counts[:, start:start + block].toarray().astype(np.int64)
    moved = random_state.binomial(x, frac)
    out = x - moved
    for m in range(k):
      share = moved if m == k - 1 else random_state.binomial(moved, cond[:, [m]])
      np.add.at(out, idx[:, m], share)
      moved = moved - share
    blocks.append(sp.csr_matrix(out))
  return to_csr_int(sp.hstack(blocks))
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
# replicate-informed held-out target (experimental)
# ---------------------------------------------------------------------------

def replicate_prior(replicates, var_names, min_cells=20, min_counts=20, min_phi=0.01, max_phi=100.0):
  """Per cell type and gene: expression share and overdispersion beyond Poisson, from other sections.

  `replicates` is a list of (counts, cell_type, var_names), one per section of the same tissue
  that is NOT the evaluated one. Cells of all sections are pooled. With n_i the counts of cell i
  over the genes shared with `var_names`, and x_ij ~ NB(n_i m_tj, phi_tj) (variance mu + phi mu^2)
  for a cell of type t:

      m_tj   = (sum_i x_ij + a p_j) / (sum_i n_i + a)
      phi_tj = sum_i ((x_ij - n_i m_tj)^2 - n_i m_tj) / sum_i (n_i m_tj)^2   (clipped to [min_phi, max_phi])

  with p_j the share of gene j in all cells and a the median n_i (a pseudo-cell, so that a gene
  never seen in a type keeps a small mean). Where a type has fewer than `min_counts` counts of a
  gene, the method-of-moments phi is too noisy and the type's median phi over the other genes is
  used. Differences in a type's mean between sections count as overdispersion, as they should for
  a prior used on a new section. Returns (types, m, phi) with m and phi of shape (genes, types),
  NaN for genes missing from a section and types with fewer than `min_cells` cells.
  """
  var_names = np.asarray(var_names).astype(str)
  shared = set(var_names)
  for _, _, names in replicates:
    shared &= set(np.asarray(names).astype(str))
  genes = np.array([g for g in var_names if g in shared])
  if len(genes) == 0:
    raise ValueError("no genes are shared with the replicate sections")
  xs, cts = [], []
  for counts, cell_type, names in replicates:
    pos = {g: i for i, g in enumerate(np.asarray(names).astype(str))}
    xs.append(sp.csr_matrix(counts, dtype=np.float64)[:, [pos[g] for g in genes]])
    cts.append(np.asarray(cell_type).astype(str))
  x = sp.vstack(xs).tocsr()
  cell_type = np.concatenate(cts)
  n = np.asarray(x.sum(axis=1)).ravel()
  ok = n > 0
  x, cell_type, n = x[ok], cell_type[ok], n[ok]
  types = np.array(sorted(t for t in set(cell_type) if (cell_type == t).sum() >= min_cells))
  p_all = np.asarray(x.sum(axis=0)).ravel() / n.sum()
  a = float(np.median(n))
  m = np.full((len(var_names), len(types)), np.nan)
  phi = np.full((len(var_names), len(types)), np.nan)
  pos = {g: i for i, g in enumerate(var_names)}
  rows = np.array([pos[g] for g in genes])
  for k, t in enumerate(types):
    sel = cell_type == t
    xt, nt = x[sel], n[sel]
    st = np.asarray(xt.sum(axis=0)).ravel()
    mt = (st + a * p_all) / (nt.sum() + a)
    sum_x2 = np.asarray(xt.multiply(xt).sum(axis=0)).ravel()
    sum_nx = np.asarray(xt.T @ nt).ravel()
    sum_n2 = (nt ** 2).sum()
    excess = sum_x2 - 2 * mt * sum_nx + mt ** 2 * sum_n2 - mt * nt.sum()
    with np.errstate(divide="ignore", invalid="ignore"):
      ph = np.clip(np.nan_to_num(excess / (mt ** 2 * sum_n2), nan=0.0, posinf=0.0), min_phi, max_phi)
    enough = st >= min_counts
    ph[~enough] = np.median(ph[enough]) if enough.any() else np.median(ph)
    m[rows, k] = mt
    phi[rows, k] = ph
  return types, m, phi


def replicate_heldout_target(test, cell_type, types, m, phi):
  """Shrink each cell's held-out counts toward the replicate-informed expectation (empirical Bayes).

  For cell i of type t and gene j, the prior mean of its held-out count is mu_ij = d_i m_tj, with
  d_i the cell's held-out counts over the genes with a prior. With a gamma prior of the rate
  (mean mu_ij, overdispersion phi_tj) and Poisson held-out counts y_ij, the posterior mean is

      T_ij = w_ij y_ij + (1 - w_ij) mu_ij,   w_ij = mu_ij phi_tj / (1 + mu_ij phi_tj).

  Where the cell type varies a lot between cells (large phi) or the gene is well covered (large
  mu), the target stays close to the counts; where the held-out counts are mostly sampling noise,
  it moves toward the type's mean in the other sections. Its noise variance around the true rate,
  w_ij^2 times the Poisson variance, is estimated by w_ij^2 T_ij. Cells of a type without a prior
  and genes without a prior keep their counts (w = 1). Returns (T, noise variance, w).
  """
  test = to_dense(test)
  cell_type = np.asarray(cell_type).astype(str)
  w = np.ones_like(test)
  mu = test.copy()
  has_gene = ~np.isnan(m).all(axis=1) if m.shape[1] else np.zeros(test.shape[1], bool)
  d = test[:, has_gene].sum(axis=1)
  for k, t in enumerate(types):
    cells = cell_type == t
    if not cells.any():
      continue
    mt, pt = m[has_gene, k], phi[has_gene, k]
    mu_t = d[cells, None] * mt[None, :]
    w_t = np.where(mt[None, :] > 0, mu_t * pt / (1 + mu_t * pt), 1.0)  # a gene never seen in the replicates keeps its counts
    w[np.ix_(cells, has_gene)] = w_t
    mu[np.ix_(cells, has_gene)] = mu_t
  target = w * test + (1 - w) * mu
  return target, w ** 2 * target, w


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


def nb_nll(y_pred, y_true, phi, eps=1e-6):
  """Mean negative-binomial negative log likelihood (up to terms free of y_pred) of y_true given mean
  y_pred and overdispersion phi (variance mu + phi mu^2; an array broadcastable to y_true).

  Per element (y + 1/phi) log(1 + phi mu) - y log(mu); for phi -> 0 this is mu - y log(mu), so with
  phi = 0 it equals `poisson_nll`.
  """
  mu = np.asarray(y_pred, dtype=np.float64)
  y = np.asarray(y_true, dtype=np.float64)
  phi = np.broadcast_to(np.asarray(phi, dtype=np.float64), y.shape)
  small = phi < 1e-8
  ph = np.where(small, 1.0, phi)
  nb = (y + 1.0 / ph) * np.log1p(ph * mu) - y * np.log(mu + eps)
  # the 1/phi log(1 + phi mu) term loses precision for tiny phi: use its Poisson limit there
  return float(np.mean(np.where(small, mu - y * np.log(mu + eps), nb)))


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
# cell-cell geometry
# ---------------------------------------------------------------------------

def geometry_reference(test, train, n_genes=2000, max_obs=5000, seed=0, test_var=None):
  """The held-out side of `geometry_correlation`, computed once per dataset.

  The held-out counts y are scaled to the same depth with factors from the training depth
  (s_i = mean training depth / training depth of i, so that the scaling does not depend on the
  held-out noise), centred per gene and scaled by the gene's mean (Pearson-residual-like):
  z_ij = (s_i y_ij - m_j) / sqrt(m_j). Only the `n_genes` genes with the most held-out counts are
  used. Their cell-cell inner products G = z z^T are, off the diagonal, unbiased for those of the
  true profiles under Poisson noise, since the noise of two different cells is independent. The
  noise still inflates the sum of squares of G; its expected excess, sum_j over each pair
  (v_ij z_kj^2 + z_ij^2 v_kj - v_ij v_kj) with v_ij = s_i^2 y_ij / m_j the estimated noise
  variance of z_ij, is subtracted. Datasets with more than `max_obs` observations are scored on
  a random subset of `max_obs` of them, to keep the (n_obs x n_obs) matrices small. `test_var`
  (experimental, same shape as `test`) replaces the Poisson estimate y_ij of the held-out counts'
  noise variance, e.g. by the negative-binomial y + phi y (y - 1).
  """
  n_obs = test.shape[0]
  cells = np.arange(n_obs)
  if n_obs > max_obs:
    cells = np.sort(np.random.default_rng(seed).choice(n_obs, max_obs, replace=False))
  test, train = to_dense(test[cells]), to_dense(train[cells])
  test_var = test if test_var is None else to_dense(test_var[cells])
  lib = np.maximum(train.sum(axis=1), 1)
  s = (lib.mean() / lib)[:, None]
  gm = (test * s).mean(axis=0)
  genes = np.where(gm > 0)[0]
  if len(genes) > n_genes:
    genes = genes[np.argsort(-gm[genes], kind="stable")[:n_genes]]
  w = 1.0 / gm[genes]
  z = (test[:, genes] * s - gm[genes]) * np.sqrt(w)
  v = s ** 2 * test_var[:, genes] * w
  gram = z @ z.T
  z2 = z ** 2
  noise = v @ z2.T + z2 @ v.T - v @ v.T
  true_sq = float((gram ** 2).sum() - (np.diag(gram) ** 2).sum() - (noise.sum() - np.trace(noise)))
  return {"cells": cells, "genes": genes, "gram": gram, "true_sq": true_sq, "depth": float(lib.mean())}


def geometry_correlation(x, ref):
  """Noise-corrected correlation between the cell-cell inner products of a prediction and the truth.

  The prediction x is normalised to the same depth per cell, centred per gene and scaled by its
  own gene means, like the held-out counts in `geometry_reference`. The score is

      r = sum_{i != k} Gp_ik Gt_ik / sqrt(sum_{i != k} Gp_ik^2 * (sum_{i != k} Gt_ik^2 - noise))

  an estimate of the (uncentred) correlation between the prediction's and the true cell-cell
  similarities. 1 is the same geometry up to scale, 0 unrelated (shuffled profiles). Predictions
  that contain the held-out noise (the held-out counts themselves) can exceed 1.
  """
  genes = ref["genes"]
  x = np.clip(to_dense(x[ref["cells"]]), 0, None)
  xn = x / np.maximum(x.sum(axis=1, keepdims=True), 1e-12) * ref["depth"]
  xn = xn[:, genes]
  # The mean of identical rows can round away from them and give a zero-variance prediction a score.
  if np.all(xn == xn[:1]):
    return 0.0
  m = xn.mean(axis=0)
  z = (xn - m) * np.sqrt(np.where(m > 0, 1.0 / np.maximum(m, 1e-300), 0.0))
  gp = z @ z.T
  gt = ref["gram"]
  num = float((gp * gt).sum() - (np.diag(gp) * np.diag(gt)).sum())
  sq = float((gp ** 2).sum() - (np.diag(gp) ** 2).sum())
  if sq <= 0 or ref["true_sq"] <= 0:
    return 0.0
  return num / np.sqrt(sq * ref["true_sq"])
