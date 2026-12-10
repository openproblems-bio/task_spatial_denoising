"""Run Proseg on a small simulated dataset with molecule positions (`uns['transcripts']`).

The common component test (test_component.py) has no dataset with molecule positions, so there
the method only returns the training counts. This test runs Proseg itself and checks that its
output is mapped back to the input cells and genes.
"""

import subprocess

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

## VIASH START
meta = {"executable": "target/executable/methods/proseg/proseg", "temp_dir": "/tmp"}
## VIASH END

rng = np.random.default_rng(1)
# 200 cells on a jittered grid 10 µm apart, two cell types with different marker genes
n_side, n_genes = 14, 30
grid = np.stack(np.meshgrid(np.arange(n_side), np.arange(n_side)), -1).reshape(-1, 2) * 10.0
centres = grid + rng.normal(0, 1, grid.shape)
n_cells = len(centres)
cell_type = rng.integers(0, 2, n_cells)
rates = np.full((2, n_genes), 0.5)
rates[0, :10] = 6
rates[1, 10:20] = 6
cells, genes, xy = [], [], []
for c in range(n_cells):
  n = rng.poisson(rates[cell_type[c]])
  for g in np.repeat(np.arange(n_genes), n):
    cells.append(f"cell_{c}")
    genes.append(f"gene_{g}")
    xy.append(centres[c] + rng.normal(0, 2.5, 2))
# background molecules
n_bg = 500
lo, hi = centres.min(0), centres.max(0)
cells += [""] * n_bg
genes += [f"gene_{g}" for g in rng.integers(0, n_genes, n_bg)]
xy += list(rng.uniform(lo, hi, (n_bg, 2)))
xy = np.asarray(xy)
tx = pd.DataFrame({"cell": cells, "gene": genes, "x": xy[:, 0], "y": xy[:, 1], "qv": 40.0})

obs_names = [f"cell_{c}" for c in range(n_cells)]
var_names = [f"gene_{g}" for g in range(n_genes)]
inside = tx[tx["cell"] != ""]
counts = sp.csr_matrix(
  (np.ones(len(inside)), (pd.Index(obs_names).get_indexer(inside["cell"]), pd.Index(var_names).get_indexer(inside["gene"]))),
  shape=(n_cells, n_genes),
)
# a gene without molecule positions keeps its training counts
counts = sp.hstack([counts, sp.csr_matrix(np.full((n_cells, 1), 2.0))]).tocsr()
var_names.append("gene_no_positions")
train = ad.AnnData(
  layers={"counts": counts},
  obs=pd.DataFrame(index=obs_names),
  var=pd.DataFrame(index=var_names),
  obsm={"spatial": centres},
  uns={"dataset_id": "simulated", "normalization_id": "counts", "transcripts": tx},
)
work = f"{meta['temp_dir']}/test_molecules"
train.write_zarr(f"{work}_train.anndata.zarr")

subprocess.run([
  meta["executable"], "--input_train", f"{work}_train.anndata.zarr", "--output", f"{work}_prediction.anndata.zarr",
  "--samples", "40", "--burnin_samples", "40", "--recorded_samples", "20",
], check=True)

pred = ad.read_zarr(f"{work}_prediction.anndata.zarr")
denoised = np.asarray(pred.layers["denoised"])
train_counts = counts.toarray()
assert pred.shape == train.shape and (pred.obs_names == train.obs_names).all() and (pred.var_names == train.var_names).all()
assert np.isfinite(denoised).all() and (denoised >= 0).all()
assert pred.uns["method_id"] == "proseg"
assert not np.allclose(denoised[:, :-1], train_counts[:, :-1]), "Proseg did not change the counts"
assert np.allclose(denoised[:, -1], train_counts[:, -1]), "the gene without positions must keep its training counts"
ratio = denoised.sum() / train_counts.sum()
assert 0.5 < ratio < 2, f"total counts changed too much: {ratio:.2f}"
print(f">> Proseg on simulated molecules: total expected / training counts {ratio:.3f}", flush=True)
