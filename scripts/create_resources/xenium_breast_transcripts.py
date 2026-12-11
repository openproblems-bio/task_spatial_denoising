# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "h5py", "pandas", "pyarrow", "numpy", "scipy", "openpyxl"]
# ///
"""The 10x Xenium human breast cancer section (Janesick et al. 2023), with molecule positions.

Source: 10x Genomics, "FFPE Human Breast using the Entire Sample Area" (Xenium preview data,
Xenium_FFPE_Human_Breast_Cancer_Rep1, CC BY 4.0), the data of Janesick et al., Nat Commun 14,
8353 (2023), doi:10.1038/s41467-023-43458-x. Files used, from
https://cf.10xgenomics.com/samples/xenium/1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1/:

  Xenium_FFPE_Human_Breast_Cancer_Rep1_cell_feature_matrix.h5  (counts, 313 genes + controls)
  Xenium_FFPE_Human_Breast_Cancer_Rep1_cells.parquet           (cell centres, µm)
  Xenium_FFPE_Human_Breast_Cancer_Rep1_transcripts.parquet     (molecules, µm, with their cell)

and the paper's cell types, sheet "Xenium R1 Fig1-5 (supervised)" of
https://cdn.10xgenomics.com/raw/upload/v1695234604/Xenium%20Preview%20Data/Cell_Barcode_Type_Matrices.xlsx.

Processing:
* Only the 313 genes ("Gene Expression"); negative control probes, negative control codewords and
  blank codewords are dropped from the table and from the molecules (their numbers are recorded in
  the store's attributes, `molecule_stats`).
* A square region around the centre of the section with about `--n_cells` cells (default 50,000)
  is kept, to keep the upload small; the benchmark takes a crop of a few thousand cells anyway.
* Molecules: those with a quality value of at least 20 (as in Xenium's counts), of the kept cells,
  and those in no cell inside the region. Positions are in µm, like the cell centres.
* The counts recomputed from the molecules are compared with the table (`molecule_stats`).

    uv run scripts/create_resources/xenium_breast_transcripts.py --raw <download dir> --out <out dir>
Then upload with scripts/upload_dataset.py (--max_obs 60000).
"""

import argparse
import json
import shutil
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

parser = argparse.ArgumentParser()
parser.add_argument("--raw", required=True, help="directory with rep1_cell_feature_matrix.h5, rep1_cells.parquet, "
                    "rep1_transcripts.parquet and Cell_Barcode_Type_Matrices.xlsx")
parser.add_argument("--out", required=True)
parser.add_argument("--n_cells", type=int, default=50_000)
args = parser.parse_args()
raw, out = Path(args.raw), Path(args.out)
out.mkdir(parents=True, exist_ok=True)
DATASET_ID = "xenium_human_breast_cancer"
stats = {}

# the table
with h5py.File(raw / "rep1_cell_feature_matrix.h5", "r") as f:
  m = f["matrix"]
  X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:])).T.tocsr()
  barcodes = m["barcodes"][:].astype(str)
  ftype = m["features/feature_type"][:].astype(str)
  fname = m["features/name"][:].astype(str)
  fid = m["features/id"][:].astype(str)
is_gene = ftype == "Gene Expression"
for t in np.unique(ftype[~is_gene]):
  stats[f"table_{t.lower().replace(' ', '_')}_counts"] = int(X[:, ftype == t].sum())
X = X[:, is_gene]
print(f">> {X.shape[0]} cells x {X.shape[1]} genes, {int(X.sum())} counts", flush=True)

cells = pd.read_parquet(raw / "rep1_cells.parquet")
cells["cell_id"] = cells["cell_id"].astype(str)
cells = cells.set_index("cell_id").reindex(barcodes)
assert cells["x_centroid"].notna().all()
xy = cells[["x_centroid", "y_centroid"]].to_numpy(float)

labels = pd.read_excel(raw / "Cell_Barcode_Type_Matrices.xlsx", sheet_name="Xenium R1 Fig1-5 (supervised)")
labels = labels.astype({"Barcode": str}).set_index("Barcode")["Cluster"].astype(str)
cell_type = labels.reindex(barcodes)
print(f">> {cell_type.notna().sum()} of {len(barcodes)} cells with a cell type from the paper", flush=True)

# a square region around the centre with about n_cells cells
centre = np.median(xy, axis=0)
cheb = np.abs(xy - centre).max(axis=1)
half = float(np.sort(cheb)[min(args.n_cells, len(cheb)) - 1])
box = (centre - half, centre + half)
keep = cheb <= half
stats["region_um"] = {"x": [float(box[0][0]), float(box[1][0])], "y": [float(box[0][1]), float(box[1][1])]}
print(f">> region x {box[0][0]:.0f}-{box[1][0]:.0f}, y {box[0][1]:.0f}-{box[1][1]:.0f} µm: {keep.sum()} cells", flush=True)

adata = ad.AnnData(
  X=None, layers={"counts": X[keep].astype(np.int32)},
  obs=pd.DataFrame({"cell_id": barcodes[keep], "cell_type": cell_type[keep].fillna("Unlabeled").to_numpy()},
                   index=[f"cell_{b}" for b in barcodes[keep]]),
  var=pd.DataFrame({"feature_id": fid[is_gene], "feature_name": fname[is_gene]}, index=fname[is_gene]),
  obsm={"spatial": xy[keep]},
)
adata.uns.update({
  "dataset_id": DATASET_ID,
  "dataset_name": "Xenium human breast cancer",
  "dataset_url": "https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast",
  "dataset_reference": "10.1038/s41467-023-43458-x",
  "dataset_summary": "Xenium (313 genes) FFPE human breast cancer section, with molecule positions (Janesick et al. 2023).",
  "dataset_description": (
    "10x Genomics Xenium preview data, FFPE human breast cancer, replicate 1 of block 1 (Janesick et al. 2023, "
    "Nat Commun; CC BY 4.0). Counts of the 313 genes from the cell_feature_matrix (controls dropped), cell centres "
    f"in µm, the paper's supervised cell types (Fig. 1-5). A square region of {keep.sum()} cells around the "
    "centre of the section. points/transcripts holds the molecules (quality value >= 20) of these cells and the "
    "unassigned molecules in the region, in µm."),
  "dataset_organism": "homo_sapiens",
})

# the molecules
tx = pd.read_parquet(raw / "rep1_transcripts.parquet", columns=["cell_id", "feature_name", "x_location", "y_location", "qv"])
tx["feature_name"] = tx["feature_name"].map(lambda b: b.decode() if isinstance(b, bytes) else b).astype("category")
stats["molecules"] = int(len(tx))
genes = set(adata.var["feature_name"])
is_tx_gene = tx["feature_name"].isin(genes).to_numpy()
fn = tx["feature_name"].astype(str)
for prefix in ["NegControlProbe", "NegControlCodeword", "BLANK"]:
  stats[f"molecules_{prefix}"] = int(fn.str.startswith(prefix).sum())
stats["molecules_other"] = int((~is_tx_gene).sum()) - sum(stats[f"molecules_{p}"] for p in ["NegControlProbe", "NegControlCodeword", "BLANK"])
good = tx["qv"].to_numpy() >= 20
stats["molecules_of_genes_qv_below_20"] = int((is_tx_gene & ~good).sum())
tx = tx[is_tx_gene & good]
tx["cell_id"] = tx["cell_id"].astype(str)
tx.loc[tx["cell_id"] == "-1", "cell_id"] = ""
print(f">> {stats['molecules']} molecules, {len(tx)} of the genes with qv >= 20", flush=True)

# match with the table (all cells of the section)
per_cell = tx.loc[tx["cell_id"] != ""].groupby(["cell_id", "feature_name"], observed=True).size()
rows = pd.Index(barcodes).get_indexer(per_cell.index.get_level_values(0))
cols = pd.Index(fname[is_gene]).get_indexer(per_cell.index.get_level_values(1).astype(str))
assert (rows >= 0).all() and (cols >= 0).all()
M = sp.csr_matrix((per_cell.to_numpy(), (rows, cols)), shape=X.shape)
tab_tot, mol_tot = np.asarray(X.sum(axis=1)).ravel(), np.asarray(M.sum(axis=1)).ravel()
stats["match"] = {
  "table_cells": int(X.shape[0]), "table_cells_with_molecules": int((mol_tot > 0).sum()),
  "table_counts": int(tab_tot.sum()), "molecules_in_table_cells": int(mol_tot.sum()),
  "cells_with_equal_totals": float((tab_tot == mol_tot).mean()),
  "entries_equal": float(1 - (abs(X - M) > 0).sum() / max(X.nnz, 1)),
  "count_correlation": float(np.corrcoef(tab_tot, mol_tot)[0, 1]),
  "median_centroid_offset_um": float(np.nanmedian(np.linalg.norm(
    tx[tx["cell_id"] != ""].groupby("cell_id")[["x_location", "y_location"]].mean().reindex(barcodes).to_numpy() - xy, axis=1))),
}
print(f">> match: {json.dumps(stats['match'])}", flush=True)

kept_ids = set(barcodes[keep])
in_box = tx["x_location"].between(box[0][0], box[1][0]) & tx["y_location"].between(box[0][1], box[1][1])
tx = tx[tx["cell_id"].isin(kept_ids) | ((tx["cell_id"] == "") & in_box)]
stats["molecules_kept"] = int(len(tx))
stats["molecules_kept_outside_cells"] = int((tx["cell_id"] == "").sum())
print(f">> {len(tx)} molecules kept, {stats['molecules_kept_outside_cells']} outside cells", flush=True)
points = pd.DataFrame({"x": tx["x_location"].to_numpy(np.float32), "y": tx["y_location"].to_numpy(np.float32),
                       "feature_name": tx["feature_name"].cat.remove_unused_categories().to_numpy(),
                       "cell_id": tx["cell_id"].to_numpy(), "qv": tx["qv"].to_numpy(np.float32)})
points["feature_name"] = points["feature_name"].astype("category")

store = out / f"{DATASET_ID}.spatialdata.zarr"
shutil.rmtree(store, ignore_errors=True)
(store / "tables").mkdir(parents=True)
adata.write_zarr(store / "tables" / "table")
pts = store / "points" / "transcripts"
(pts / "points.parquet").mkdir(parents=True)
points.to_parquet(pts / "points.parquet" / "part.0.parquet", row_group_size=2_000_000)
axes = [{"name": a, "type": "space", "unit": "unit"} for a in ["x", "y"]]
(pts / "zarr.json").write_text(json.dumps({"attributes": {
  "encoding-type": "ngff:points", "axes": ["x", "y"],
  "coordinateTransformations": [{"type": "identity", "input": {"name": "xy", "axes": axes}, "output": {"name": "global", "axes": axes}}],
  "spatialdata_attrs": {"instance_key": "cell_id", "feature_key": "feature_name", "version": "0.2"},
}, "zarr_format": 3, "node_type": "group"}))
attrs = {k: v for k, v in adata.uns.items() if k.startswith("dataset_")}
attrs["molecule_stats"] = stats
(store / "zarr.json").write_text(json.dumps({"zarr_format": 3, "node_type": "group", "attributes": attrs}, default=str))
(out / "stats.json").write_text(json.dumps(stats, indent=2))
print(f">> Wrote {store}")
