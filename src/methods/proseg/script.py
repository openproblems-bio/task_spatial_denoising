import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy.spatial import cKDTree

## VIASH START
par = {
  "input_train": "resources_test/task_spatial_denoising/xenium_human_kidney/train.anndata.zarr",
  "output": "prediction.anndata.zarr",
  "samples": 200,
  "burnin_samples": 200,
  "recorded_samples": 100,
  "voxel_layers": 1,
  "coordinate_scale": None,
  "min_molecules": 1000,
}
meta = {"name": "proseg", "cpus": None, "temp_dir": None}
## VIASH END

print(">> Load data", flush=True)
train = ad.read_zarr(par["input_train"])
counts = train.layers["counts"]
counts = counts.toarray() if sp.issparse(counts) else np.asarray(counts)
counts = counts.astype(np.float64)
denoised = counts.copy()
obs_names = np.asarray(train.obs_names).astype(str)
var_names = np.asarray(train.var_names).astype(str)

tx = train.uns.get("transcripts")
if tx is not None:
  tx = pd.DataFrame(tx)
  tx = tx[tx["gene"].astype(str).isin(var_names)].reset_index(drop=True)
  in_cells = tx["cell"].astype(str).isin(obs_names)
n_in_cells = 0 if tx is None else int(in_cells.sum())

if n_in_cells < par["min_molecules"]:
  # no molecule positions (or too few): Proseg cannot run, the training counts are returned
  print(f">> {n_in_cells} molecules with positions in cells (fewer than {par['min_molecules']}): "
        "returning the training counts unchanged", flush=True)
else:
  print(f">> {len(tx)} training molecules with positions, {n_in_cells} in cells "
        f"({n_in_cells / max(counts.sum(), 1):.1%} of the training counts), {len(tx) - n_in_cells} outside", flush=True)

  scale = par["coordinate_scale"]
  if scale is None:
    coords = np.asarray(train.obsm["spatial"], dtype=float)[:, :2]
    dist, _ = cKDTree(coords).query(coords, k=2)
    median_nn = float(np.median(dist[:, 1]))
    scale = 1.0 if 3 <= median_nn <= 40 else 10.0 / median_nn
    print(f">> Median distance between neighbouring cell centres {median_nn:.3g}: coordinate scale {scale:.4g}", flush=True)

  work = Path(tempfile.mkdtemp(dir=meta.get("temp_dir") or None))
  # cells as the prior segmentation: the input cell of each molecule, "UNASSIGNED" outside cells
  table = pd.DataFrame({
    "transcript_id": np.arange(len(tx)),
    "gene": tx["gene"].astype(str).to_numpy(),
    "x": tx["x"].to_numpy(float),
    "y": tx["y"].to_numpy(float),
    "z": np.zeros(len(tx)),
    "cell_id": np.where(in_cells, tx["cell"].astype(str), "UNASSIGNED"),
  })
  table.to_csv(work / "transcripts.csv.gz", index=False)

  threads = meta.get("cpus") or os.cpu_count() or 1
  cmd = [
    "proseg", str(work / "transcripts.csv.gz"),
    "--gene-column", "gene", "--transcript-id-column", "transcript_id",
    "--x-column", "x", "--y-column", "y", "--z-column", "z",
    "--cell-id-column", "cell_id", "--cell-id-unassigned", "UNASSIGNED",
    "--use-cell-initialization", "--ignore-z-coord",
    "--coordinate-scale", str(scale),
    "--voxel-layers", str(par["voxel_layers"]),
    "--samples", str(par["samples"]),
    "--burnin-samples", str(par["burnin_samples"]),
    "--recorded-samples", str(par["recorded_samples"]),
    "--nthreads", str(threads),
    "--output-path", str(work),
    "--output-spatialdata", "proseg-output.zarr",
    "--exclude-spatialdata-transcripts", "--overwrite",
    "--output-expected-counts", "expected-counts.mtx.gz",
    "--output-cell-metadata", "cell-metadata.csv.gz",
    "--output-gene-metadata", "gene-metadata.csv.gz",
  ]
  print(">> " + " ".join(cmd), flush=True)
  t0 = time.time()
  subprocess.run(cmd, check=True)
  print(f">> Proseg ran in {time.time() - t0:.0f} s", flush=True)

  expected = sp.csr_matrix(scipy.io.mmread(work / "expected-counts.mtx.gz", spmatrix=True))
  cell_meta = pd.read_csv(work / "cell-metadata.csv.gz")
  gene_meta = pd.read_csv(work / "gene-metadata.csv.gz")
  cells = cell_meta["original_cell_id"].astype(str).to_numpy()
  genes = gene_meta["gene"].astype(str).to_numpy()
  assert expected.shape == (len(cells), len(genes)), f"expected counts {expected.shape} vs {len(cells)} cells, {len(genes)} genes"

  # map Proseg's cells and genes back to the input cells and genes
  obs_index, var_index = pd.Index(obs_names), pd.Index(var_names)
  ci, gi = obs_index.get_indexer(cells), var_index.get_indexer(genes)
  assert (ci >= 0).all() and (gi >= 0).all(), "Proseg returned cells or genes that are not in the input"
  assert len(np.unique(ci)) == len(ci), "Proseg returned a cell more than once"
  denoised[np.ix_(ci, gi)] = expected.toarray()

  n_dropped = len(obs_names) - len(ci)
  n_genes_kept = len(var_names) - len(gi)
  shutil.rmtree(work, ignore_errors=True)
  print(f">> Proseg kept {len(ci)} of {len(obs_names)} cells; {n_dropped} dropped cells keep their training counts", flush=True)
  print(f">> {len(gi)} of {len(var_names)} genes from Proseg; {n_genes_kept} genes keep their training counts", flush=True)
  diff = denoised[ci] - counts[ci]
  print(f">> Of the training counts in Proseg's cells, {np.clip(-diff, 0, None).sum() / max(counts[ci].sum(), 1):.1%} removed "
        f"and {np.clip(diff, 0, None).sum() / max(counts[ci].sum(), 1):.1%} added", flush=True)
  before, after = counts[ci].sum(), denoised[ci].sum()
  ratio = denoised[ci].sum(axis=1) / np.maximum(counts[ci].sum(axis=1), 1)
  print(f">> Counts in Proseg's cells: {before:.0f} training, {after:.0f} expected "
        f"({1 - after / max(before, 1):.1%} net removed); per-cell ratio expected / training: "
        f"median {np.median(ratio):.3f}, IQR {np.quantile(ratio, 0.25):.3f} to {np.quantile(ratio, 0.75):.3f}", flush=True)

print(">> Write output", flush=True)
ad.AnnData(
  layers={"denoised": np.asarray(denoised, dtype=np.float64)},
  obs=train.obs[[]],
  var=train.var[[]],
  uns={
    "dataset_id": train.uns["dataset_id"],
    "normalization_id": train.uns["normalization_id"],
    "method_id": meta["name"],
  },
).write_zarr(par["output"])
