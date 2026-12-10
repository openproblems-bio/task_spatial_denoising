import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.spatial import cKDTree

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/mouse_brain_coronal/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "n_experts": 5,
  "max_genes": 2000,
  "n_pcs": 10,
  "min_region_size": 40,
  "radius": None,
}
meta = {"name": "mist", "cpus": None}
## VIASH END

# the MIST source (not a package), downloaded into the image
sys.path.insert(0, "/opt/MIST")
import detect_regions  # noqa: E402
import MIST2  # noqa: E402
import neighbors  # noqa: E402

_rank_min_impute_cpu = MIST2.rankMinImpute


def rank_min_impute_gpu(param):
  """MIST2.rankMinImpute on the GPU, step for step.

  The same updates, soft threshold, schedule of the penalty and stopping rules as MIST's NumPy
  code, in double precision; only the (full) SVDs and matrix products run on the GPU. Without a
  GPU, MIST's own function is used.
  """
  import torch

  if not torch.cuda.is_available():
    return _rank_min_impute_cpu(param)
  data, flag = param
  print(f"[{flag}] imputation (GPU) started with {data.shape[0]} observations and {data.shape[1]} variables.", flush=True)
  D = torch.as_tensor(np.ascontiguousarray(data.to_numpy(dtype=np.float64)), device="cuda")
  known = D != 0
  y = D[known]
  x = torch.zeros_like(D)
  err, tol, decfac, alpha = 1e-12, 1e-4, 0.7, 1.1
  lam_ini = decfac * float(y.abs().max())
  lam = lam_ini
  f1 = float(torch.linalg.norm(y - x[known]) + x.abs().sum() * lam)
  X = x
  while lam > lam_ini * tol:
    for _ in range(20):
      f0 = f1
      z = torch.zeros_like(D)
      z[known] = y - x[known]
      B = x + z / alpha
      U, S, Vh = torch.linalg.svd(B, full_matrices=False)
      s = torch.sign(S) * torch.abs(S - lam / (2 * alpha))  # MIST's softThreshold
      X = (U * s) @ Vh
      X.clamp_(min=0)
      x = X
      f1 = float(torch.linalg.norm(y - x[known]) + x.abs().sum() * lam)
      if abs(f1 - f0) / abs(f1 + f0) < tol:
        break
    if float(torch.linalg.norm(y - x[known])) < err:
      break
    lam = decfac * lam
  return pd.DataFrame(X.cpu().numpy(), index=data.index, columns=data.columns)


# MIST's experts run in processes started with "spawn", which import this script again, so they
# use this function too
MIST2.rankMinImpute = rank_min_impute_gpu


def construct_graph(meta_data, radius=2):
  """neighbors.construct_graph with a KD-tree instead of comparing every pair of observations."""
  xy = meta_data.iloc[:, :2].to_numpy(dtype=float)
  nodes = [neighbors.Node(x, y, name) for (x, y), name in zip(xy, meta_data.index)]
  for i, j in cKDTree(xy).query_pairs(r=radius, output_type="ndarray"):
    nodes[i].add_neighbor(nodes[j])
    nodes[j].add_neighbor(nodes[i])
  return nodes


neighbors.construct_graph = construct_graph


class Regions:
  """The minimal ReST object that MIST2.MIST reads."""

  def __init__(self, adata):
    self.adata = adata


def main():
  print(">> Load data", flush=True)
  train = ad.read_zarr(par["input_train"])
  counts = train.layers["counts"]
  counts = np.asarray(counts.toarray() if sp.issparse(counts) else counts, dtype=np.float64)
  lib = counts.sum(axis=1, keepdims=True)
  coords = np.asarray(train.obsm["spatial"], dtype=float)[:, :2]

  # MIST fills in zeros of the CPM values and keeps the non-zero values. Genes that are not
  # imputed (beyond max_genes) keep their observed counts.
  denoised = counts.copy()
  obs_idx = np.where(lib.ravel() > 0)[0]
  genes = np.argsort(-counts.sum(axis=0))[: par["max_genes"]]
  genes = np.sort(genes[counts[np.ix_(obs_idx, genes)].sum(axis=0) > 0])
  X = counts[np.ix_(obs_idx, genes)]
  X_lib = X.sum(axis=1, keepdims=True)
  cpm = X / np.maximum(X_lib, 1) * 1e6

  # MIST parses spot ids as "<x>x<y>" integers; the real coordinates are passed separately
  ids = [f"{i}x0" for i in range(len(obs_idx))]

  print(f">> Spot similarities on {len(obs_idx)} observations and {len(genes)} genes", flush=True)
  # as ReST.preprocess: log2 CPM, highly variable genes, scaled PCA, spearman correlation
  pp = ad.AnnData(X=np.log2(cpm + 1))
  sc.pp.highly_variable_genes(pp, flavor="seurat", n_top_genes=max(2, int(0.9 * pp.n_vars)))
  hvg = pp[:, pp.var["highly_variable"].to_numpy()].copy()
  sc.pp.scale(hvg)
  n_pcs = int(min(par["n_pcs"], hvg.n_obs - 1, hvg.n_vars - 1))
  sc.pp.pca(hvg, n_comps=n_pcs)
  cor_df = pd.DataFrame(hvg.obsm["X_pca"], index=ids).T.corr(method="spearman")

  # neighbours within a radius; by default 1.5 times the median nearest-neighbour distance
  radius = par["radius"]
  if radius is None:
    d, _ = cKDTree(coords[obs_idx]).query(coords[obs_idx], k=2)
    radius = 1.5 * float(np.median(d[:, 1][d[:, 1] > 0]))
  print(f">> Neighbourhood radius: {radius:.3g}", flush=True)
  meta_df = pd.DataFrame({"x": coords[obs_idx, 0], "y": coords[obs_idx, 1]}, index=ids)
  count_df = pd.DataFrame(hvg.X, index=ids)
  data = detect_regions.Data(count=count_df, meta=meta_df, radius=radius, n_pcs=n_pcs, cormat=cor_df)

  print(">> Detect regions", flush=True)
  min_region = int(min(par["min_region_size"], max(5, len(ids) // 10)))
  results = detect_regions.select_epsilon(
    data, min_sim=0.8, max_sim=0.96, gap=0.05, min_region=min_region, sigma=0.5, region_min=3
  )
  region_of = dict(zip(results["region_df"].index, results["region_df"]["region_ind"]))
  region_ind = [str(region_of[i]) if i in region_of else "isolated" for i in ids]
  regions = set(region_ind) - {"isolated"}
  n_isolated = region_ind.count("isolated")
  print(f">> {len(regions)} regions, {n_isolated} isolated observations", flush=True)

  # MIST imputes each region with experts that each add a share of the isolated observations
  # and of the other regions, so it needs at least n_experts of both
  n_experts = par["n_experts"]
  n_other_min = min((len(ids) - n_isolated - region_ind.count(r) for r in regions), default=0)
  if len(regions) >= 2 and n_isolated >= n_experts and n_other_min >= n_experts:
    ncores = meta["cpus"] or 1
    print(f">> MIST: {n_experts} experts per region on {ncores} cores", flush=True)
    adata = ad.AnnData(
      X=sp.csr_matrix(cpm),
      obs=pd.DataFrame({"new_idx": ids, "region_ind": region_ind}, index=ids),
      layers={"CPM": sp.csr_matrix(cpm)},
    )
    imputed = MIST2.MIST(Regions(adata), nExperts=n_experts, ncores=ncores, verbose=1, layer="CPM")
    imputed = imputed.loc[ids].to_numpy(dtype=np.float64)
  else:
    # too few regions for the region-wise ensemble: MIST's rank minimisation on the whole slide
    print(">> Too few regions for MIST's ensemble; rank minimisation on all observations", flush=True)
    df = pd.DataFrame(np.round(cpm, 2), index=ids)
    imputed = np.array(rank_min_impute_gpu([df, "all"]), dtype=np.float64)
    known = df.to_numpy() != 0
    imputed[known] = df.to_numpy()[known]

  # back to the scale of the training counts
  denoised[np.ix_(obs_idx, genes)] = np.clip(imputed, 0, None) / 1e6 * X_lib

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


# MIST runs its experts in processes started with "spawn", which import this script again
if __name__ == "__main__":
  main()
