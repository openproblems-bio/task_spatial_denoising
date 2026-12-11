# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata>=0.11", "zarr>=3", "pandas", "numpy", "scipy", "scikit-learn"]
# ///
"""scDesign3 simulations with a known true expression on the spots of spot and sequencing-based datasets.

scDesign3 (Song et al. 2024, Nat. Biotechnol.; github.com/SONGDONGYUAN1994/scDesign3, MIT licence) fits
one model per gene to real data and draws new counts from it. Here it is fitted to the crops of 2,500
neighbouring spots that scripts/create_test_resources/crop_datasets.py makes (`--base`), on the 500 genes
with the most counts (for time):

* per gene, a negative binomial GAM (mgcv) with mu ~ cell_type + s(x, y, bs = "gp", k = 50), the spatial
  model of the scDesign3 examples with the cell type (the real labels; k-means clusters of the
  log-normalised counts when the dataset has none) and the coordinates scaled to [0, 1];
* a Gaussian copula for the correlation between genes.

The true expression `layers['true_mu']` is scDesign3's fitted mean of each spot and gene
(`extract_para()$mean_mat`); the counts `layers['counts']` are drawn from it on the same spots by
`simu_new()` (one draw per seed; the fit, and so true_mu, does not depend on the seed). The spots keep
their real positions. Spillover comes from the benchmark itself (the _spillover20 versions of each
dataset, scripts/run_benchmark/run_test_local.sh).

Checks (it stops if one fails): the total of the counts over the total of true_mu is within 3% of 1; the
log-count correlation of the counts with true_mu is within 0.02 of that of a fresh negative binomial draw
from true_mu and the fitted dispersion (the copula only couples genes; each count is a negative binomial
draw); per gene, the mean of the counts over the mean of true_mu has a median within 3% of 1.

    uv run scripts/create_resources/scdesign3_spatial.py --base <crop dir> --name <short name> \\
      --base_id <id> --base_uid <uid> --assay Visium --out <dir> --work <dir>

The R part is scripts/create_resources/scdesign3_fit.R (R >= 4.3 with scDesign3 and SingleCellExperiment;
R_SCDESIGN3_LIB names an extra library path).
"""

import argparse
import json
import os
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("--base", required=True, help="a crop dir with dataset.h5ad or dataset.spatialdata.zarr")
parser.add_argument("--name", required=True, help="short name of the base, used in the dataset ids")
parser.add_argument("--base_id", required=True)
parser.add_argument("--base_uid", required=True)
parser.add_argument("--assay", required=True)
parser.add_argument("--out", required=True)
parser.add_argument("--work", required=True, help="a directory for the files exchanged with R")
parser.add_argument("--n_genes", type=int, default=500)
parser.add_argument("--seeds", nargs="*", type=int, default=[1, 2])
parser.add_argument("--n_types", type=int, default=10)
parser.add_argument("--n_cores", type=int, default=8)
args = parser.parse_args()
out, work = Path(args.out), Path(args.work)
out.mkdir(parents=True, exist_ok=True)
work.mkdir(parents=True, exist_ok=True)

base = Path(args.base)
if (base / "dataset.spatialdata.zarr").exists():
  real = ad.read_zarr(base / "dataset.spatialdata.zarr" / "tables" / "table")
  attrs = json.loads((base / "dataset.spatialdata.zarr" / "zarr.json").read_text())["attributes"]
  base_uns = {k: v for k, v in attrs.items() if k.startswith("dataset_")}
else:
  real = ad.read_h5ad(base / "dataset.h5ad")
  base_uns = {}
base_uns.update({k: real.uns[k] for k in real.uns if k.startswith("dataset_")})
# plain strings (some stores keep the metadata as arrays)
base_uns = {k: "; ".join(map(str, np.ravel(v))) if np.ndim(v) else str(v) for k, v in base_uns.items()}
counts = sp.csr_matrix(real.layers["counts"])
genes_all = np.array([str(g) for g in real.var_names])
top = np.sort(np.argsort(-np.asarray(counts.sum(0)).ravel(), kind="stable")[:args.n_genes])
counts, genes = counts[:, top], genes_all[top]
lib = np.asarray(counts.sum(1)).ravel()
keep = lib > 0
real, counts, lib = real[keep].copy(), counts[keep], lib[keep]
xy = np.asarray(real.obsm["spatial"], dtype=float)[:, :2]
if "cell_type" in real.obs and real.obs["cell_type"].notna().all():
  types = real.obs["cell_type"].astype(str).to_numpy()
  type_source = "the real labels"
else:
  norm = sp.diags(lib.mean() / lib) @ counts.astype(float)
  pcs = PCA(20, random_state=0).fit_transform(np.log1p(norm.toarray()))
  types = np.array([f"k{k}" for k in KMeans(args.n_types, n_init=10, random_state=0).fit_predict(pcs)])
  type_source = f"{args.n_types} k-means clusters of the log-normalised counts (the base has no labels)"
# types with very few spots make the GAM fits fail: merge them into "other"
vc = pd.Series(types).value_counts()
types = np.where(pd.Series(types).map(vc).to_numpy() < 10, "other", types)
spots = [f"spot_{i}" for i in range(real.n_obs)]
print(f"   {real.n_obs} spots, {len(genes)} genes, {len(set(types))} types ({type_source})", flush=True)

scipy.io.mmwrite(work / "counts.mtx", counts.T.tocoo().astype(np.int64))
(work / "genes.txt").write_text("\n".join(genes) + "\n")
pd.DataFrame({"spot": spots, "cell_type": types, "x": xy[:, 0], "y": xy[:, 1]}).to_csv(work / "obs.csv", index=False)

if not all((work / f"counts_seed{s}.mtx").exists() for s in args.seeds):
  env = dict(os.environ)
  subprocess.run(["Rscript", str(HERE / "scdesign3_fit.R"), str(work), str(args.n_cores), *map(str, args.seeds)],
                 check=True, env=env)

mu_df = pd.read_csv(work / "true_mu.csv.gz", index_col=0)
sigma_df = pd.read_csv(work / "sigma.csv.gz", index_col=0)
assert list(mu_df.index) == spots
fit_genes = [g for g in genes if g in mu_df.columns]
print(f"   scDesign3 kept {len(fit_genes)} of {len(genes)} genes", flush=True)
rng = np.random.default_rng(0)

for seed in args.seeds:
  did = f"scdesign3_{args.name}_seed{seed}"
  print(f">> {did}", flush=True)
  y = sp.csr_matrix(scipy.io.mmread(work / f"counts_seed{seed}.mtx")).T.tocsr()  # spots x genes
  y_genes = (work / f"genes_seed{seed}.txt").read_text().split()
  y = y[:, pd.Index(y_genes).get_indexer(fit_genes)]
  mu = mu_df[fit_genes].to_numpy(float)
  # scDesign3 draws with gamlss.dist's NBI(mu, sigma): var = mu + sigma mu^2, so the size theta = 1 / sigma
  theta = 1 / np.maximum(sigma_df[fit_genes].to_numpy(float), 1e-8)
  yd = y.toarray().astype(float)
  ratio = yd.sum() / mu.sum()
  draw = rng.poisson(rng.gamma(theta, mu / theta))
  corr = lambda a: np.corrcoef(np.log1p(a).ravel(), np.log1p(mu).ravel())[0, 1]  # noqa: E731
  c_data, c_draw = corr(yd), corr(draw)
  per_gene = np.median(yd.mean(0) / mu.mean(0))
  print(f"   counts / true_mu: {ratio:.4f} (per gene, median {per_gene:.4f}); log correlation with true_mu "
        f"{c_data:.4f} (a fresh draw: {c_draw:.4f})", flush=True)
  if not (0.97 < ratio < 1.03 and abs(c_data - c_draw) < 0.02 and 0.97 < per_gene < 1.03):
    raise SystemExit("true_mu does not explain the simulated counts; not written")
  checks = {"counts_over_true_mu": round(float(ratio), 4), "per_gene_median": round(float(per_gene), 4),
            "log_corr": round(float(c_data), 4), "log_corr_fresh_draw": round(float(c_draw), 4)}
  uns = {
    "dataset_id": did,
    "dataset_name": f"scDesign3 simulation on {args.base_id} (seed {seed})",
    "dataset_url": base_uns.get("dataset_url", ""),
    "dataset_reference": base_uns.get("dataset_reference", ""),
    "dataset_summary": f"Counts simulated with scDesign3 on the real spots of a {args.assay} crop ({args.base_id}), "
                       "with the true expression.",
    "dataset_description": (
      f"Base: {base_uns.get('dataset_name', args.base_id)} (LaminDB {args.base_uid}, crop of crop_datasets.py), "
      f"the {len(fit_genes)} genes with the most counts. scDesign3 negative binomial GAM per gene, "
      "mu ~ cell_type + s(x, y, bs = 'gp', k = 50), Gaussian copula; cell types: "
      f"{type_source}; seed {seed}. layers['true_mu'] is scDesign3's fitted mean per spot and gene "
      "(scripts/create_resources/scdesign3_spatial.py)."),
    "dataset_organism": base_uns.get("dataset_organism", ""),
    "dataset_simulator": "scDesign3",
    "dataset_base": args.base_id,
    "simulation_seed": seed,
    "simulation_checks": json.dumps(checks),
  }
  table = ad.AnnData(
    layers={"counts": y.astype(np.int32), "true_mu": mu.astype(np.float32)},
    obs=pd.DataFrame({"cell_type": types}, index=spots),
    var=pd.DataFrame({"feature_name": fit_genes}, index=fit_genes),
    obsm={"spatial": xy.copy()}, uns=uns)
  ad.settings.zarr_write_format = 3
  dest = out / f"{did}.anndata.zarr"
  import shutil
  shutil.rmtree(dest, ignore_errors=True)
  table.write_zarr(dest)
  print(f"   {dest}: {table.n_obs} spots x {table.n_vars} genes, {int(y.sum())} counts", flush=True)
