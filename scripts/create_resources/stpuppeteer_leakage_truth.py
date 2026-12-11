# /// script
# requires-python = ">=3.10"
# dependencies = ["lamindb==2.12.2", "anndata>=0.11", "zarr>=3", "pandas", "pyarrow", "numpy", "scipy"]
# ///
"""Benchmark datasets with a known true expression, from the STpuppeteer leakage simulations.

The LaminDB instance openproblems-bio/openproblems-staging has STpuppeteer simulations of RNA on the
real cells of the Xenium kidney crop (`Bt2CAJ8H4ZpqR6tE0003`), made by A. Lederer for the multimodal
niche detection task: `hackathon/multimodal_niche_detection/rcccrop_leakage_<L>_seed<s>.spatialdata.zarr`
(their README is artifact `1GI0GntiEAEaoO5N0000`). In each, a share L of every cell's transcripts is
placed outside the cell and counted in the cell it lands in (`layers['counts']`, as Xenium would
count them).

STpuppeteer draws the counts of cell c and gene g as

    mu*_cg = max(baseline_g + W_g . z_c, floor),  lambda_cg ~ Gamma(mean mu*_cg, CV phi(mu*_cg)),
    y_cg ~ Poisson(s_c * lambda_cg)

(`generate_program_counts` in STpuppeteer's `simulation/gene_params.py`), and with leakage adds
leaked transcripts on top of y. The stores keep every parameter: the per-cell program activations
z_c (`obsm['sim_program_activation']`, after the neighbourhood gradient), the loadings W
(`var['sim_loading_prog_*']`), the baselines (`var['sim_baseline_mu']`, with the gene overrides) and
the size factors s_c (`obs['sim_scale']`). The true expression is therefore

    true_mu_cg = s_c * mu*_cg,

the expected count of a cell's own molecules that stay inside it, before the Gamma-Poisson noise
and the leakage. Checks (seed 1): at leakage 0 the counts match a Gamma-Poisson draw from true_mu
(total ratio 0.9985; the log-count correlation with true_mu 0.8104, 0.8102 for a fresh draw), and
at every leakage the counts of the molecules that stayed inside their own cell
(`counts_simulated_inside`) do too. The script repeats these checks and stops if they fail.

For each simulation, the store written has:
  * `tables/table`: `layers['counts']` (the observed counts, leakage included), `layers['true_mu']`
    (the true expression), `layers['counts_without_leakage']` (each cell's own molecules that stayed
    in it: one noisy draw of true_mu), `obs` `cell_id`, `cell_type` (the simulated type, a 10x
    cluster), `spatial_domain`, `sim_scale`, `obsm['spatial']` (µm, from the crop's corner) and the
    dataset metadata;
  * `points/transcripts`: the simulated molecules with `x`, `y`, `z`, `feature_name`, `cell_id` (the
    cell they lie in) and `transcript_id`. The simulation's own columns that give the answer away
    (`true_cell_id`, `true_cell_type`, `is_leaked`, `is_background`) are dropped.

    uv run scripts/create_resources/stpuppeteer_leakage_truth.py --download <dir> --out <dir> [--uids ...]

Then upload each `<out>/<id>.spatialdata.zarr` with scripts/upload_dataset.py.
"""

import argparse
import json
import shutil
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

# leakage level, seed -> uid of the simulation (all 15 on the instance)
SIMULATIONS = {
  ("0.00", 1): "tkirP8lcb7ke1p550000", ("0.00", 2): "CBsmgx2Wqir7XIHP0000", ("0.00", 3): "7LICIb9p8jqXYewx0000",
  ("0.05", 1): "PFHMusCrpIamuJoi0000", ("0.05", 2): "y6KmEnk8eA7CIP9E0000", ("0.05", 3): "NWRMxaHmaYWEWtB00000",
  ("0.10", 1): "E7cGGxP44XKHiH2W0000", ("0.10", 2): "F8DTApu4IigL502F0000", ("0.10", 3): "pbPl3JOKNonECwBV0000",
  ("0.20", 1): "35sqLjLcjVmpHT1W0001", ("0.20", 2): "hnmwEStm3nAQhL3D0000", ("0.20", 3): "xal3un1XS8NDpKSz0000",
  ("0.40", 1): "x1hwxJ3EVTLwWCjM0000", ("0.40", 2): "xlOC1cRxlKPk0dQK0000", ("0.40", 3): "XFw8EISrSnzbuc8Q0000",
}
MU_FLOOR = 1e-6
HIDDEN = ["true_cell_id", "true_cell_type", "is_leaked", "is_background"]

parser = argparse.ArgumentParser()
parser.add_argument("--download", required=True, help="an empty directory for the downloads")
parser.add_argument("--out", required=True, help="where to write the converted stores")
parser.add_argument("--leakage", nargs="*", default=["0.00", "0.05", "0.10", "0.20", "0.40"])
parser.add_argument("--seeds", nargs="*", type=int, default=[1])
args = parser.parse_args()
download, out = Path(args.download), Path(args.out)
out.mkdir(parents=True, exist_ok=True)


def dataset_id(leakage, seed):
  return f"stpuppeteer_kidney_leak{round(100 * float(leakage)):02d}_seed{seed}"


def true_mu(t):
  """The expected count per cell and gene before noise and leakage: s_c * max(b_g + W_g . z_c, floor)."""
  z = np.asarray(t.obsm["sim_program_activation"], dtype=float)
  w = t.var[[f"sim_loading_prog_{i}" for i in range(z.shape[1])]].to_numpy(float)
  b = t.var["sim_baseline_mu"].to_numpy(float)
  cfg = json.loads(t.uns["simulation_config_json"])
  assert cfg["program_order"] == [f"prog_{i}" for i in range(z.shape[1])], cfg["program_order"]
  mu_star = np.maximum(b[None, :] + z @ w.T, MU_FLOOR)
  return mu_star * t.obs["sim_scale"].to_numpy(float)[:, None], mu_star, cfg


def check(t, mu, mu_star, cfg, rng):
  """The counts of molecules that stayed in their own cell are a Gamma-Poisson draw from true_mu."""
  y = t.layers["counts_simulated_inside"].toarray().astype(float)
  ratio = y.sum() / mu.sum()
  e = cfg["expression"]
  phi = e["overdispersion_cv"] * mu_star ** (-e["overdispersion_exponent"])
  draw = rng.poisson(rng.gamma(1 / phi ** 2, mu_star * phi ** 2) * t.obs["sim_scale"].to_numpy(float)[:, None])
  corr = lambda a: np.corrcoef(np.log1p(a).ravel(), np.log1p(mu).ravel())[0, 1]  # noqa: E731
  c_data, c_draw = corr(y), corr(draw)
  print(f"   own molecules / true_mu: {ratio:.4f}; log correlation with true_mu {c_data:.4f} "
        f"(a fresh draw: {c_draw:.4f})", flush=True)
  if not (0.98 < ratio < 1.02 and abs(c_data - c_draw) < 0.01):
    raise SystemExit("true_mu does not explain the simulated counts; not written")


def fetch(db, uid, dest):
  artifact = db.Artifact.get(uid)
  if not dest.exists():
    artifact.path.fs.get(artifact.path.path.rstrip("/"), str(dest), recursive=True)
  return artifact


import lamindb as ln  # noqa: E402

ad.settings.zarr_write_format = 3  # as the SpatialData stores it reads

db = ln.DB("openproblems-bio/openproblems-staging")
rng = np.random.default_rng(0)
for leakage in args.leakage:
  for seed in args.seeds:
    uid = SIMULATIONS[(leakage, seed)]
    did = dataset_id(leakage, seed)
    print(f">> {did} ({uid})", flush=True)
    src = download / f"{uid}.spatialdata.zarr"
    artifact = fetch(db, uid, src)
    t = ad.read_zarr(src / "tables" / "table")
    assert np.allclose(t.obs["sim_leakage_percentage"].astype(float), float(leakage))
    mu, mu_star, cfg = true_mu(t)
    check(t, mu, mu_star, cfg, rng)
    counts = sp.csr_matrix(t.layers["counts"]).astype(np.int32)

    attrs = json.loads((src / "zarr.json").read_text())["attributes"]
    leak_pct = round(100 * float(leakage))
    uns = {
      "dataset_id": did,
      "dataset_name": f"STpuppeteer kidney simulation, {leak_pct}% leakage (seed {seed})",
      "dataset_url": "https://www.10xgenomics.com/datasets/xenium-protein-ffpe-human-renal-carcinoma",
      "dataset_reference": "",
      "dataset_summary": f"RNA simulated with STpuppeteer on the real cells of a 10x Xenium kidney cancer crop, "
                         f"{leak_pct}% of each cell's molecules leaked to neighbours, with the true expression.",
      "dataset_description": (
        f"{attrs.get('dataset_description', '')} Simulation {artifact.key} ({uid}) by A. Lederer, STpuppeteer commit "
        f"{attrs.get('simulator_commit', '')}, seed {seed}, leakage {leakage}. layers['true_mu'] is the simulation's "
        "expected count per cell and gene before the Gamma-Poisson noise and the leakage "
        "(scripts/create_resources/stpuppeteer_leakage_truth.py)."),
      "dataset_organism": "homo_sapiens",
      "simulation_uid": uid,
      "simulation_leakage": float(leakage),
      "simulation_seed": seed,
    }
    obs = pd.DataFrame({
      "cell_id": t.obs["cell_id"].astype(str).to_numpy(),
      "cell_type": t.obs["cell_type"].astype(str).to_numpy(),
      "spatial_domain": t.obs["spatial_domain"].astype(str).to_numpy(),
      "sim_scale": t.obs["sim_scale"].to_numpy(float),
    }, index=t.obs_names.astype(str))
    var = pd.DataFrame({"feature_name": t.var_names.astype(str)}, index=t.var_names.astype(str))
    table = ad.AnnData(
      layers={"counts": counts, "true_mu": mu.astype(np.float32),
              "counts_without_leakage": sp.csr_matrix(t.layers["counts_simulated_inside"]).astype(np.int32)},
      obs=obs, var=var, obsm={"spatial": np.asarray(t.obsm["spatial"], dtype=float)[:, :2]}, uns=uns)

    dest = out / f"{did}.spatialdata.zarr"
    tmp = dest.with_name(dest.name + ".tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    (tmp / "tables").mkdir(parents=True)
    table.write_zarr(tmp / "tables" / "table")
    tx = pd.read_parquet(src / "points" / "transcripts" / "points.parquet")
    tx = tx.drop(columns=[c for c in HIDDEN if c in tx.columns]).reset_index(drop=True)
    (tmp / "points" / "transcripts" / "points.parquet").mkdir(parents=True)
    tx.to_parquet(tmp / "points" / "transcripts" / "points.parquet" / "part.0.parquet")
    shutil.copy(src / "points" / "transcripts" / "zarr.json", tmp / "points" / "transcripts" / "zarr.json")
    for group in ["tables", "points"]:
      (tmp / group / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": {}}))
    store_attrs = {"spatialdata_attrs": attrs.get("spatialdata_attrs", {"version": "0.2"}),
                   **{k: v for k, v in uns.items() if k.startswith("dataset_")}}
    (tmp / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": store_attrs}))
    shutil.rmtree(dest, ignore_errors=True)
    tmp.rename(dest)
    print(f"   {dest}: {table.n_obs} cells x {table.n_vars} genes, {len(tx)} molecules, "
          f"{int(counts.sum())} counts, true_mu total {mu.sum():.0f}", flush=True)
