# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata>=0.11", "zarr>=3", "numpy", "scipy", "pandas", "scikit-learn"]
# ///
"""Does the replicate overdispersion recover the STpuppeteer simulation's true overdispersion?
usage: sim_phi.py <repo> <converted dir> <download dir>
For each leakage L: phi_hat_tj from seeds 2+3 counts (replicate_prior, as the noise-aware board),
vs the truth: tech_tj (the Gamma noise, CV^2 = (cv mu*^-e)^2, mu^2-weighted mean over cells of type t)
and bio_tj (variation of true_mu around n_i m_tj, the within-type biology)."""
import json, sys
import numpy as np, anndata as ad, scipy.sparse as sp
repo, conv, down = sys.argv[1:4]
sys.path.insert(0, repo + "/src/utils")
from spatial_mcv import replicate_prior
UID = {("00", 2): "CBsmgx2Wqir7XIHP0000", ("00", 3): "7LICIb9p8jqXYewx0000"}
cfg = json.loads(ad.read_zarr(f"{down}/CBsmgx2Wqir7XIHP0000.spatialdata.zarr/tables/table").uns["simulation_config_json"])["expression"]
cv, ex = cfg["overdispersion_cv"], cfg["overdispersion_exponent"]
print(f"simulation: CV = {cv} * mu*^-{ex}")
def w_mean(num, den):
  return num.sum(0) / np.maximum(den.sum(0), 1e-300)
rows = []
for L in ["00", "05", "10", "20", "40"]:
  reps, truth = [], []
  for s in (2, 3):
    t = ad.read_zarr(f"{conv}/stpuppeteer_kidney_leak{L}_seed{s}.spatialdata.zarr/tables/table")
    x = sp.csr_matrix(t.layers["counts"], dtype=float)
    ok = np.asarray(x.sum(1)).ravel() >= 10
    reps.append((x[ok], t.obs["cell_type"].astype(str).to_numpy()[ok], t.var_names))
    truth.append((np.asarray(t.layers["true_mu"].toarray() if sp.issparse(t.layers["true_mu"]) else t.layers["true_mu"])[ok],
                  t.obs["sim_scale"].to_numpy(float)[ok], t.obs["cell_type"].astype(str).to_numpy()[ok], np.asarray(x[ok].sum(1)).ravel()))
  types, m, phi = replicate_prior(reps, reps[0][2])
  mu = np.vstack([a[0] for a in truth]); sc = np.concatenate([a[1] for a in truth])
  ct = np.concatenate([a[2] for a in truth]); n = np.concatenate([a[3] for a in truth])
  mustar = np.maximum(mu / sc[:, None], 1e-6)
  tech_c = (cv * mustar ** (-ex)) ** 2
  est, tech, bio, wts = [], [], [], []
  for k, t in enumerate(types):
    c = ct == t
    nm = n[c, None] * m[:, k][None, :]
    tech.append(w_mean(tech_c[c] * mu[c] ** 2, mu[c] ** 2))
    bio.append(((mu[c] - nm) ** 2).sum(0) / np.maximum((nm ** 2).sum(0), 1e-300))
    est.append(phi[:, k]); wts.append(mu[c].sum(0))
  est, tech, bio, wts = map(np.concatenate, (est, tech, bio, wts))
  good = wts >= 20  # as replicate_prior: enough counts for a moment estimate
  med = lambda a: float(np.median(a[good]))
  wm = lambda a: float(np.sum(a[good] * wts[good]) / np.sum(wts[good]))
  frac = tech / np.maximum(est, 1e-12)
  r = dict(leak=L, n_pairs=int(good.sum()), phi_hat_median=med(est), tech_median=med(tech), bio_median=med(bio),
           total_median=med(tech + bio + tech * bio), log_corr_hat_total=float(np.corrcoef(np.log(est[good]), np.log((tech + bio + tech * bio)[good]))[0, 1]),
           tech_share_of_hat_median=med(frac), tech_share_of_hat_weighted=wm(tech) / wm(est),
           tech_share_of_truth_weighted=wm(tech) / wm(tech + bio + tech * bio))
  rows.append(r); print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}), flush=True)
import pandas as pd
pd.DataFrame(rows).to_csv(sys.argv[4] if len(sys.argv) > 4 else "sim_phi.tsv", sep="\t", index=False)
