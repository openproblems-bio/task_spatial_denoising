import sys

import anndata as ad
import numpy as np

## VIASH START
par = {
  "input": "resources_test/common/visium_mouse_brain_coronal/dataset.anndata.zarr",
  "output_train": "train.anndata.zarr",
  "output_solution": "solution.anndata.zarr",
  "split_method": "poisson",
  "nb_dispersion": "cluster",
  "nb_n_clusters": 10,
  "train_frac": 0.9,
  "spillover_frac": 0.0,
  "spillover_k": 18,
  "spillover_kernel": "gaussian",
  "n_obs_limit": 30000,
  "n_vars_limit": None,
  "min_counts_per_obs": 10,
  "layer_counts": "counts",
  "obsm_spatial": "spatial",
  "obs_batch": "batch",
  "obs_cell_type": "cell_type",
  "n_cell_type_clusters": 8,
  "dataset_id": None,
  "seed": 0,
  "replicates": [],
  "replicate_min_cells": 20,
}
meta = {"resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from spatial_mcv import (
  add_spillover,
  cluster_observations,
  estimate_nb_overdispersion,
  estimate_nb_overdispersion_clustered,
  fill_dataset_metadata,
  read_anndata,
  read_transcripts,
  replicate_prior,
  training_transcripts,
  move_edge_molecules,
  spatial_coordinates,
  spatial_crop,
  split_negative_binomial,
  split_poisson,
  to_csr_int,
)

rng = np.random.RandomState(par["seed"])

print(">> Load data", flush=True)
adata = read_anndata(par["input"])
transcripts = read_transcripts(par["input"], adata)
if transcripts is not None:
  print(f">> {len(transcripts)} molecules with positions", flush=True)
print(adata, flush=True)

counts = adata.X if par["layer_counts"] == "X" else adata.layers[par["layer_counts"]]
coords = spatial_coordinates(adata, par["obsm_spatial"])
adata = ad.AnnData(
  layers={"counts": to_csr_int(counts)},
  obs=adata.obs.copy(),
  var=adata.var[[]].copy(),
  obsm={"spatial": coords},
  uns=fill_dataset_metadata(dict(adata.uns)),
)
adata.var_names_make_unique()

if par["obs_batch"] in adata.obs:
  largest = adata.obs[par["obs_batch"]].value_counts().index[0]
  print(f">> Keeping largest batch '{largest}'", flush=True)
  adata = adata[adata.obs[par["obs_batch"]] == largest].copy()

if par["n_obs_limit"] and adata.n_obs > par["n_obs_limit"]:
  print(f">> Cropping to a contiguous patch of {par['n_obs_limit']} observations", flush=True)
  adata = adata[spatial_crop(adata.obsm["spatial"], par["n_obs_limit"], rng)].copy()

obs_sums = np.asarray(adata.layers["counts"].sum(axis=1)).ravel()
keep = obs_sums >= par["min_counts_per_obs"]
print(f">> Removing {(~keep).sum()} observations with < {par['min_counts_per_obs']} counts", flush=True)
adata = adata[keep].copy()

if par["n_vars_limit"] and adata.n_vars > par["n_vars_limit"]:
  print(f">> Keeping the {par['n_vars_limit']} genes with the most counts", flush=True)
  var_sums = np.asarray(adata.layers["counts"].sum(axis=0)).ravel()
  top = np.sort(np.argsort(-var_sums)[: par["n_vars_limit"]])
  adata = adata[:, top].copy()

print(f">> Splitting counts ({par['split_method']}, train_frac={par['train_frac']})", flush=True)
if par["split_method"] == "poisson":
  X_train, X_test = split_poisson(adata.layers["counts"], par["train_frac"], rng)
else:
  if par["nb_dispersion"] == "cluster":
    b = estimate_nb_overdispersion_clustered(adata.layers["counts"], n_clusters=par["nb_n_clusters"], seed=par["seed"])
  else:
    b = estimate_nb_overdispersion(adata.layers["counts"])
  print(f">> NB size parameter b ({par['nb_dispersion']}): median {np.median(b):.3g}, IQR {np.quantile(b, 0.25):.3g} to {np.quantile(b, 0.75):.3g}", flush=True)
  X_train, X_test = split_negative_binomial(adata.layers["counts"], par["train_frac"], rng, b=b)

# molecule positions of the training set, for methods that use them (datasets with positions only)
tx_train = None
if transcripts is not None:
  tx_train = training_transcripts(
    transcripts, X_train, adata.obs_names, adata.var_names, adata.obsm["spatial"][:, :2], par["train_frac"], rng,
  )

spillover_mode = "none"
X_train_original = None
if par["spillover_frac"] and par["spillover_frac"] > 0:
  # the training counts before spillover: the ideal answer, for metrics on spillover data
  X_train_original = X_train.copy()
  if tx_train is not None:
    # with molecule positions: the molecules nearest to another cell are assigned to it
    X_train, tx_train, ratio = move_edge_molecules(
      tx_train, X_train, adata.obs_names, adata.var_names, adata.obsm["spatial"][:, :2], par["spillover_frac"],
    )
    spillover_mode = "molecules"
    print(f">> Reassigned {par['spillover_frac']:.0%} of the training molecules, those nearest to another cell, "
          f"to that cell (median distance ratio own / other centre {ratio:.2f})", flush=True)
  else:
    X_train = add_spillover(X_train, adata.obsm["spatial"], par["spillover_frac"], par["spillover_k"], rng, kernel=par["spillover_kernel"])
    spillover_mode = "counts"
    print(f">> Moved {par['spillover_frac']:.0%} of the training molecules to the {par['spillover_k']} nearest neighbours ({par['spillover_kernel']} weights)", flush=True)

is_expressed = np.asarray(X_train.sum(axis=0)).ravel() > 0
print(f">> Removing {(~is_expressed).sum()} genes without training counts", flush=True)
X_train = X_train[:, is_expressed]
X_test = X_test[:, is_expressed]
var = adata.var[[]].iloc[is_expressed]

dataset_id = par["dataset_id"] or adata.uns["dataset_id"]
if not par["dataset_id"] and par["spillover_frac"] and par["spillover_frac"] > 0:
  dataset_id += f"_spillover{round(100 * par['spillover_frac'])}"
meta_keys = ["dataset_name", "dataset_url", "dataset_reference", "dataset_summary", "dataset_description", "dataset_organism"]

obs_solution = adata.obs[[]].copy()
if "assay" in adata.obs:
  obs_solution["assay"] = np.asarray(adata.obs["assay"].astype(str), dtype=object)
# the expected false detections of one gene per cell, from negative controls (only for the metrics)
if "negcontrol_background" in adata.obs:
  obs_solution["negcontrol_background"] = adata.obs["negcontrol_background"].to_numpy(dtype=float)

# cell types, for the metrics only: the dataset's labels, or clusters of the observed counts
if par["obs_cell_type"] in adata.obs and adata.obs[par["obs_cell_type"]].notna().all():
  cell_type = np.asarray(adata.obs[par["obs_cell_type"]].astype(str), dtype=object)
  cell_type_source = "labels"
else:
  clusters = cluster_observations(adata.layers["counts"], par["n_cell_type_clusters"], seed=par["seed"])
  cell_type = np.asarray([f"cluster_{c}" for c in clusters], dtype=object)
  cell_type_source = "clusters"
obs_solution["cell_type"] = cell_type
print(f">> Cell types from {cell_type_source}: {len(set(cell_type))} types", flush=True)

# experimental: a prior of each cell type's expression from other sections of the same tissue, from
# which the metrics can make a replicate-informed held-out target (the split itself is unchanged)
replicate_uns, replicate_varm = {}, {}
if par.get("replicates"):
  if cell_type_source != "labels":
    print(">> WARNING: --replicates needs cell type labels (clusters differ between sections); no replicate prior", flush=True)
  else:
    reps, names = [], []
    for path in par["replicates"]:
      rep = read_anndata(path)
      rep.var_names_make_unique()
      if par["obs_cell_type"] not in rep.obs:
        print(f">> WARNING: replicate {path} has no '{par['obs_cell_type']}'; skipped", flush=True)
        continue
      rc = to_csr_int(rep.X if par["layer_counts"] == "X" else rep.layers[par["layer_counts"]])
      ok = (np.asarray(rc.sum(axis=1)).ravel() >= par["min_counts_per_obs"]) & rep.obs[par["obs_cell_type"]].notna().to_numpy()
      reps.append((rc[ok], rep.obs[par["obs_cell_type"]].astype(str).to_numpy()[ok], rep.var_names))
      names.append(str(rep.uns.get("dataset_id", path)))
      print(f">> Replicate {names[-1]}: {ok.sum()} cells", flush=True)
    if reps:
      types, m, phi = replicate_prior(reps, var.index, min_cells=par["replicate_min_cells"])
      covered = np.isin(cell_type, types).mean()
      print(f">> Replicate prior: {len(types)} cell types (covering {covered:.0%} of the cells), "
            f"{int((~np.isnan(m[:, 0])).sum()) if len(types) else 0} of {len(var)} genes, "
            f"median overdispersion {np.nanmedian(phi) if len(types) else float('nan'):.3g}", flush=True)
      replicate_varm = {"replicate_mean": m, "replicate_overdispersion": phi}
      replicate_uns = {"replicate_cell_types": np.asarray(types, dtype=object), "replicate_sections": np.asarray(names, dtype=object)}

output_train = ad.AnnData(
  layers={"counts": X_train},
  obs=adata.obs[[]].copy(),
  var=var.copy(),
  obsm={"spatial": adata.obsm["spatial"]},
  uns={"dataset_id": dataset_id, "normalization_id": "counts"},
)
if "dataset_organism" in adata.uns:
  output_train.uns["dataset_organism"] = adata.uns["dataset_organism"]

if tx_train is not None:
  tx_out = tx_train[tx_train["gene"].isin(output_train.var_names)].reset_index(drop=True)
  in_cells = int((tx_out["cell"] != "").sum())
  print(f">> Training molecules with positions: {in_cells} in observations ({in_cells / max(int(X_train.sum()), 1):.0%} "
        f"of the training counts), {len(tx_out) - in_cells} outside", flush=True)
  output_train.uns["transcripts"] = tx_out

output_solution = ad.AnnData(
  # the training counts are stored with the solution, so that metrics can compare a prediction
  # to the no-denoising baseline on the same dataset and scale
  layers={"counts": X_test, "train_counts": X_train,
          **({"train_counts_original": X_train_original[:, is_expressed]} if X_train_original is not None else {})},
  obs=obs_solution,
  var=var.copy(),
  obsm={"spatial": adata.obsm["spatial"]},
  varm=replicate_varm,
  uns={
    **replicate_uns,
    "dataset_id": dataset_id,
    "normalization_id": "counts",
    **{k: adata.uns[k] for k in meta_keys if k in adata.uns},
    "train_sum": int(X_train.sum()),
    "train_frac": float(par["train_frac"]),
    "spillover_frac": float(par["spillover_frac"] or 0),
    "spillover_mode": spillover_mode,
    "cell_type_source": cell_type_source,
    "split_method": par["split_method"] + (f"_{par['nb_dispersion']}" if par["split_method"] == "negative_binomial" else ""),
  },
)

print("train:", output_train, flush=True)
print("solution:", output_solution, flush=True)
print(f">> train counts: {int(X_train.sum())}, held-out counts: {int(X_test.sum())}", flush=True)

output_train.write_zarr(par["output_train"])
output_solution.write_zarr(par["output_solution"])
