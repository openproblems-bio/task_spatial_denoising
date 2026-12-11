# /// script
# requires-python = ">=3.10,<3.13"
# dependencies = [
#   "STpuppeteer @ git+https://github.com/pkharchenko/STpuppeteer@d2110ff59bf13d5f1843348a206d32a31e73eace",
#   "anndata>=0.11", "zarr>=3", "pandas", "pyarrow", "numpy", "scipy", "scikit-learn", "shapely>=2", "geopandas",
# ]
# ///
"""STpuppeteer simulations with a known true expression on the real cells of several imaging datasets.

The first STpuppeteer simulations of the benchmark (stpuppeteer_kidney_*,
scripts/create_resources/stpuppeteer_leakage_truth.py) all use one Xenium kidney crop and a commit of
STpuppeteer that is not public. This script runs the public STpuppeteer (github.com/pkharchenko/STpuppeteer,
commit d2110ff, MIT licence) on the real cells of other imaging datasets: the crops of 2,500 neighbouring
cells that scripts/create_test_resources/crop_datasets.py makes (`--base`).

For each base crop:

1. Cells: one nucleus per real cell, a disc at the cell's real position with radius 0.5 x the median
   distance to the nearest cell; STpuppeteer grows the cells from the nuclei (expansion ratio 1.8, clipped to
   the Voronoi regions; `SpotlessSimulator.load_polygons`). The cell types are the real labels (k-means
   clusters of the log-normalised counts when the dataset has none).
2. Expression programs: a non-negative matrix factorisation with 10 programs of the real counts, each cell
   scaled to the mean library size: counts ~ H W. The programs are the rows of W (`ProgramSpec`); a cell
   type's activation of a program is the mean of H over its cells, its variability the standard deviation
   (at most the mean) (`CellTypeSpec`). The dispersion is that of the earlier kidney simulations
   (phi0 0.87, exponent 0.38).
3. STpuppeteer's program model (`sample_counts_program_model`) draws, for cell c and gene g,

       z_c = A_type(c) + eta_c,  eta_c ~ N(0, S_type(c)^2)
       mu*_cg = max(b + W_g . z_c, 1e-6),  lambda_cg ~ Gamma(mean mu*_cg, CV phi0 mu*_cg^-alpha)
       y_cg ~ Poisson(s_c lambda_cg)

   with s_c the cell's area over the mean area of its type. The true expression is

       true_mu_cg = s_c mu*_cg,

   the expected count of the cell's own molecules before the Gamma-Poisson noise and the leakage. The
   script recomputes z_c from the seed and checks that it reproduces STpuppeteer's counts exactly.
4. Molecules (`simulate_transcript_locations`): each of the y_cg molecules is placed in the cell; with the
   leakage probability (0, 10% or 20%) it is moved outside the cell instead, within one cell radius. The
   leakage moves molecules (the public STpuppeteer does not add them, unlike the kidney simulations). Each
   molecule is then counted in the cell polygon it lies in (`layers['counts']`, as an imaging assay counts),
   or in none.

Checks, per simulation (it stops if one fails): the counts reproduce from true_mu and the seed; the total of
y over the total of true_mu is within 2% of 1 and the log-count correlation of y with true_mu is within 0.01
of that of a fresh Gamma-Poisson draw; at leakage 0 the counts equal y; at every leakage, the counts of the
molecules that stayed in their cell (`layers['counts_without_leakage']`) plus the moved molecules counted in
another cell, in no cell or (at most 0.1% of them) back in their own cell add up to y, and the share of moved molecules is within 1% of the level.

The store has `tables/table` (counts, true_mu, counts_without_leakage; obs cell_id, cell_type, sim_scale;
obsm spatial; the dataset metadata with `dataset_simulator` and `dataset_base`) and `points/transcripts`
(x, y, z, feature_name, cell_id: the cell the molecule lies in or UNASSIGNED, transcript_id). STpuppeteer's
columns that give the answer away (the cell that made a molecule, its type, whether it leaked) are dropped.

    uv run scripts/create_resources/stpuppeteer_tissues.py --base <crop dir> --name <short name> --out <dir>
"""

import argparse
import json
import shutil
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import shapely
from shapely.geometry import Point
from shapely.strtree import STRtree
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans
from sklearn.decomposition import NMF, PCA

from STpuppeteer.simulation import SimulationConfig, SpotlessSimulator
from STpuppeteer.simulation.config import CellTypeSpec, ProgramSpec
from STpuppeteer.simulation.gene_params import sample_counts_program_model

COMMIT = "d2110ff59bf13d5f1843348a206d32a31e73eace"
N_PROGRAMS = 10
PHI0, ALPHA = 0.8703, 0.3834  # the dispersion of the kidney simulations
BASELINE = 1e-3
MU_FLOOR = 1e-6

parser = argparse.ArgumentParser()
parser.add_argument("--base", required=True, help="a crop dir with dataset.spatialdata.zarr or dataset.h5ad")
parser.add_argument("--name", required=True, help="short name of the base, used in the dataset ids")
parser.add_argument("--base_id", required=True, help="the benchmark id of the base dataset")
parser.add_argument("--base_uid", required=True, help="the LaminDB uid of the base dataset")
parser.add_argument("--assay", required=True)
parser.add_argument("--out", required=True)
parser.add_argument("--leakage", nargs="*", type=float, default=[0.0, 0.1, 0.2])
parser.add_argument("--seeds", nargs="*", type=int, default=[1, 2])
parser.add_argument("--n_types", type=int, default=12, help="k-means clusters if the base has no cell types")
args = parser.parse_args()
out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)

# ---- the base crop
base = Path(args.base)
store = base / "dataset.spatialdata.zarr"
if store.exists():
  real = ad.read_zarr(store / "tables" / "table")
  attrs = json.loads((store / "zarr.json").read_text())["attributes"]
  base_uns = {k: v for k, v in attrs.items() if k.startswith("dataset_")}
else:
  real = ad.read_h5ad(base / "dataset.h5ad")
  base_uns = {}
base_uns.update({k: real.uns[k] for k in real.uns if k.startswith("dataset_")})
# plain strings (some stores keep the metadata as arrays)
base_uns = {k: "; ".join(map(str, np.ravel(v))) if np.ndim(v) else str(v) for k, v in base_uns.items()}
counts_real = sp.csr_matrix(real.layers["counts"]).astype(float)
genes = [str(g) for g in real.var_names]
xy = np.asarray(real.obsm["spatial"], dtype=float)[:, :2]
lib = np.asarray(counts_real.sum(1)).ravel()
keep = lib > 0
if not keep.all():
  print(f"   dropping {int((~keep).sum())} cells without counts", flush=True)
  real, counts_real, xy, lib = real[keep].copy(), counts_real[keep], xy[keep], lib[keep]
norm = sp.diags(lib.mean() / lib) @ counts_real
if "cell_type" in real.obs and real.obs["cell_type"].notna().all():
  types = real.obs["cell_type"].astype(str).to_numpy()
  type_source = "the real cell type labels"
else:
  pcs = PCA(20, random_state=0).fit_transform(np.log1p(norm.toarray()))
  types = np.array([f"k{k}" for k in KMeans(args.n_types, n_init=10, random_state=0).fit_predict(pcs)])
  type_source = f"{args.n_types} k-means clusters of the log-normalised counts (the base has no labels)"
names, n_per_type = np.unique(types, return_counts=True)
print(f"   {real.n_obs} cells, {len(genes)} genes, {len(names)} types ({type_source}); "
      f"mean library {lib.mean():.1f}", flush=True)

# ---- programs from the real counts
nmf = NMF(N_PROGRAMS, init="nndsvda", max_iter=1000, random_state=0)
H = nmf.fit_transform(norm)
W = nmf.components_  # programs x genes
prog_names = [f"prog_{i}" for i in range(N_PROGRAMS)]
A = np.stack([H[types == t].mean(0) for t in names])
S = np.minimum(np.stack([H[types == t].std(0) for t in names]), A)
programs = ProgramSpec.from_loading_matrix(W, prog_names, genes)

# ---- the cells
nn = cKDTree(xy).query(xy, k=2)[0][:, 1]
r_nuc = 0.5 * np.median(nn)
nuclei = [Point(x, y).buffer(r_nuc, quad_segs=4) for x, y in xy]
cell_ids = [str(c) for c in (real.obs["cell_id"] if "cell_id" in real.obs else real.obs_names)]


def simulate(leakage, seed):
  specs = CellTypeSpec.from_activation_matrix(A, list(names), prog_names, S=S, n_cells=list(n_per_type))
  cfg = SimulationConfig(seed=seed, programs=programs, gene_names=genes, cell_type_specs=specs,
                         leakage_by_celltype=float(leakage), leak_dist_factor=1.0,
                         expression_baseline=BASELINE, overdispersion_cv=PHI0, overdispersion_exponent=ALPHA)
  sim = SpotlessSimulator(cfg)
  sim.load_polygons(nucleus_polygons=nuclei, cell_types=types, cell_ids=cell_ids)
  sim.set_counts(sample_counts_program_model(sim.cell_gdf, cfg, np.random.default_rng(seed)), gene_names=genes)
  sim.simulate_transcript_locations()
  return sim, cfg


def true_mu(sim, cfg, seed):
  """s_c * max(b + W . z_c, floor), z_c drawn as the first step of sample_counts_program_model."""
  ct_idx = np.array([list(cfg.cell_type_specs).index(t) for t in sim.cell_gdf["celltype"]])
  mu_k, sigma_k = cfg._A[ct_idx], cfg._S[ct_idx]
  rng = np.random.default_rng(seed)
  eta = np.where(sigma_k > 0, rng.normal(loc=0.0, scale=np.maximum(sigma_k, 0.0)), 0.0) if np.any(sigma_k > 0) \
    else np.zeros_like(mu_k)
  mu_star = np.maximum(cfg.expression_baseline + (mu_k + eta) @ cfg._W.T, MU_FLOOR)
  return mu_star * sim.cell_gdf["scale"].to_numpy(float)[:, None], mu_star


def check_counts(sim, cfg, seed, mu, mu_star, rng):
  y = np.asarray(sim.count_array, dtype=float)
  # exact: the generator reproduces the counts, so true_mu is the mean it drew them from
  again = sample_counts_program_model(sim.cell_gdf, cfg, np.random.default_rng(seed))
  assert np.array_equal(again, sim.count_array), "counts do not reproduce"
  ratio = y.sum() / mu.sum()
  phi = PHI0 * mu_star ** (-ALPHA)
  draw = rng.poisson(rng.gamma(1 / phi ** 2, mu_star * phi ** 2) * sim.cell_gdf["scale"].to_numpy(float)[:, None])
  corr = lambda a: np.corrcoef(np.log1p(a).ravel(), np.log1p(mu).ravel())[0, 1]  # noqa: E731
  c_data, c_draw = corr(y), corr(draw)
  print(f"   y / true_mu: {ratio:.4f}; log correlation with true_mu {c_data:.4f} (a fresh draw: {c_draw:.4f})",
        flush=True)
  if not (0.98 < ratio < 1.02 and abs(c_data - c_draw) < 0.01):
    raise SystemExit("true_mu does not explain the simulated counts; not written")
  return {"y_over_true_mu": round(float(ratio), 4), "log_corr": round(float(c_data), 4),
          "log_corr_fresh_draw": round(float(c_draw), 4)}


def assign(sim):
  """The cell polygon each molecule lies in (index into cell_gdf), -1 for none."""
  tx = sim.trs_df
  pts = shapely.points(tx["x_location"].to_numpy(), tx["y_location"].to_numpy())
  polys = list(sim.cell_gdf["cell_geometry"])
  pt_idx, poly_idx = STRtree(polys).query(pts, predicate="within")
  where = np.full(len(tx), -1)
  where[pt_idx] = poly_idx  # polygons do not overlap (Voronoi clipping)
  return where


for seed in args.seeds:
  mu = None
  for leakage in args.leakage:
    did = f"stpuppeteer_{args.name}_leak{round(100 * leakage):02d}_seed{seed}"
    print(f">> {did}", flush=True)
    sim, cfg = simulate(leakage, seed)
    mu, mu_star = true_mu(sim, cfg, seed)
    checks = check_counts(sim, cfg, seed, mu, mu_star, np.random.default_rng(1000 + seed))
    tx = sim.trs_df
    gene_idx = pd.Index(genes).get_indexer(tx["feature_name"])
    own = sim.cell_gdf.reset_index(drop=True).reset_index().set_index("cell_id")["index"]
    own_idx = own.loc[tx["cell_id"]].to_numpy()
    where = assign(sim)
    n, g = len(sim.cell_gdf), len(genes)
    leaked = tx["is_leaked"].to_numpy().astype(bool)
    counted = where >= 0
    obs_counts = sp.csr_matrix((np.ones(counted.sum()), (where[counted], gene_idx[counted])), shape=(n, g))
    stayed = ~leaked
    assert np.array_equal(where[stayed], own_idx[stayed]), "a molecule that stayed is not counted in its own cell"
    # STpuppeteer samples moved molecules in a ring around the cell; a very few land back in it
    back = leaked & (where == own_idx)
    if back.sum() > 0.001 * max(leaked.sum(), 1):
      raise SystemExit(f"{int(back.sum())} moved molecules lie in their own cell")
    without = sp.csr_matrix((np.ones(stayed.sum()), (own_idx[stayed], gene_idx[stayed])), shape=(n, g))
    y_total = int(sim.count_array.sum())
    n_other, n_none = int((leaked & counted & ~back).sum()), int((leaked & ~counted).sum())
    assert int(without.sum()) + n_other + n_none + int(back.sum()) == y_total == len(tx)
    share = leaked.mean()
    if abs(share - leakage) > 0.01:
      raise SystemExit(f"moved share {share:.4f} is not the leakage {leakage}")
    if leakage == 0:
      assert np.array_equal(obs_counts.toarray(), sim.count_array), "at leakage 0 the counts are not y"
    checks.update({"moved_share": round(float(share), 4), "moved_to_other_cell": n_other, "moved_to_no_cell": n_none,
                   "moved_back_to_own_cell": int(back.sum())})
    print(f"   {len(tx)} molecules, moved {share:.4f} ({n_other} counted in another cell, {n_none} in none, "
          f"{int(back.sum())} back in their own)",
          flush=True)

    leak_pct = round(100 * leakage)
    base_name = base_uns.get("dataset_name", args.base_id)
    uns = {
      "dataset_id": did,
      "dataset_name": f"STpuppeteer simulation on {args.base_id}, {leak_pct}% leakage (seed {seed})",
      "dataset_url": base_uns.get("dataset_url", ""),
      "dataset_reference": base_uns.get("dataset_reference", ""),
      "dataset_summary": f"RNA simulated with STpuppeteer on the real cells of a {args.assay} crop "
                         f"({args.base_id}), {leak_pct}% of each cell's molecules moved to neighbours, with the "
                         "true expression.",
      "dataset_description": (
        f"Base: {base_name} (LaminDB {args.base_uid}, crop of crop_datasets.py). STpuppeteer commit {COMMIT}, seed "
        f"{seed}, leakage {leakage}; cell types: {type_source}; {N_PROGRAMS} expression programs fitted by NMF to the "
        "real counts. layers['true_mu'] is the expected count per cell and gene before the Gamma-Poisson noise and "
        "the leakage (scripts/create_resources/stpuppeteer_tissues.py)."),
      "dataset_organism": base_uns.get("dataset_organism", ""),
      "dataset_simulator": "STpuppeteer",
      "dataset_base": args.base_id,
      "simulation_seed": seed,
      "simulation_leakage": float(leakage),
      "simulation_checks": json.dumps(checks),
    }
    gdf = sim.cell_gdf
    obs = pd.DataFrame({"cell_id": gdf["cell_id"].astype(str).to_numpy(),
                        "cell_type": gdf["celltype"].astype(str).to_numpy(),
                        "sim_scale": gdf["scale"].to_numpy(float)}, index=[f"cell_{i}" for i in range(n)])
    table = ad.AnnData(
      layers={"counts": obs_counts.astype(np.int32), "true_mu": mu.astype(np.float32),
              "counts_without_leakage": without.astype(np.int32)},
      obs=obs, var=pd.DataFrame({"feature_name": genes}, index=genes), obsm={"spatial": xy.copy()}, uns=uns)

    cell_names = np.append(obs["cell_id"].to_numpy(), "UNASSIGNED")
    points = pd.DataFrame({
      "x": tx["x_location"].to_numpy(float), "y": tx["y_location"].to_numpy(float),
      "z": tx["z_location"].to_numpy(float), "feature_name": tx["feature_name"].astype(str).to_numpy(),
      "cell_id": cell_names[where], "transcript_id": np.arange(len(tx), dtype=np.int64)})
    points = points.sample(frac=1, random_state=seed).reset_index(drop=True)  # no order by source cell

    ad.settings.zarr_write_format = 3
    dest = out / f"{did}.spatialdata.zarr"
    tmp = dest.with_name(dest.name + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    (tmp / "tables").mkdir(parents=True)
    table.write_zarr(tmp / "tables" / "table")
    (tmp / "points" / "transcripts" / "points.parquet").mkdir(parents=True)
    points.to_parquet(tmp / "points" / "transcripts" / "points.parquet" / "part.0.parquet")
    axes = [{"name": a, "type": "space", "unit": "unit"} for a in "xyz"]
    (tmp / "points" / "transcripts" / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": {
      "encoding-type": "ngff:points", "axes": ["x", "y", "z"],
      "coordinateTransformations": [{"type": "identity", "input": {"name": "xyz", "axes": axes},
                                     "output": {"name": "global", "axes": axes}}],
      "spatialdata_attrs": {"instance_key": "cell_id", "feature_key": "feature_name", "version": "0.2"}}}))
    for group in ["tables", "points"]:
      (tmp / group / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": {}}))
    store_attrs = {"spatialdata_attrs": {"version": "0.2"}, **{k: v for k, v in uns.items() if k.startswith("dataset_")}}
    (tmp / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": store_attrs}))
    shutil.rmtree(dest, ignore_errors=True)
    tmp.rename(dest)
    print(f"   {dest}: {n} cells x {g} genes, {int(obs_counts.sum())} counts, true_mu total {mu.sum():.0f}",
          flush=True)
