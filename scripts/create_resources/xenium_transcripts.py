# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "h5py", "pandas", "pyarrow", "numpy", "scipy", "openpyxl"]
# ///
"""10x Xenium sections with molecule positions, as SpatialData stores for the crops.

`--dataset breast`: the human breast cancer section of Janesick et al., Nat Commun 14, 8353 (2023),
doi:10.1038/s41467-023-43458-x; 10x Genomics preview data "FFPE Human Breast using the Entire
Sample Area", replicate 1, CC BY 4.0. Files (prefix
https://cf.10xgenomics.com/samples/xenium/1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1/Xenium_FFPE_Human_Breast_Cancer_Rep1),
saved as `rep1<suffix>`: `_cell_feature_matrix.h5`, `_cells.parquet`, `_transcripts.parquet`; and
the paper's cell types, sheet "Xenium R1 Fig1-5 (supervised)" of
https://cdn.10xgenomics.com/raw/upload/v1695234604/Xenium%20Preview%20Data/Cell_Barcode_Type_Matrices.xlsx.

`--dataset lung`: the 10x Genomics preview data "FFPE Human Lung Cancer with Xenium Multimodal Cell
Segmentation" (Xenium Onboard Analysis 2.0, CC BY 4.0), used in the Proseg paper. Files (prefix
https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_humanLung_Cancer_FFPE/Xenium_V1_humanLung_Cancer_FFPE),
saved as `lung<suffix>`: `_cell_feature_matrix.h5`, `_cells.parquet`, `_transcripts.parquet`,
`_analysis.tar.gz` (the 10x graph-based clusters, kept as `obs['cluster_10x']`; no cell types).

`--dataset mouse_brain`: the 10x Genomics demo data "Fresh Frozen Mouse Brain for Xenium Explorer
Demo" (one coronal section, 248 genes, Xenium Onboard Analysis 1.0.2, CC BY 4.0), the Xenium data of
the resolVI paper. Files (prefix
https://cf.10xgenomics.com/samples/xenium/1.0.2/Xenium_V1_FF_Mouse_Brain_Coronal/Xenium_V1_FF_Mouse_Brain_Coronal),
saved as `brain<suffix>`, as for the lung. The resolVI cell types (Dryad 10.5061/dryad.z08kprrqd)
could not be downloaded (Dryad needs a login), so the 10x graph-based clusters are kept instead.

Processing:
* Only the genes ("Gene Expression"); negative control probes, negative control, blank, unassigned
  and deprecated codewords are dropped from the table and from the molecules (their numbers are
  recorded in the store's attributes, `molecule_stats`).
* A square region around the centre of the section with about `--n_cells` cells (default 50,000)
  is kept, to keep the upload small; the benchmark takes a crop of a few thousand cells anyway.
* Molecules: those with a quality value of at least 20 (as in Xenium's counts), of the kept cells,
  and those in no cell inside the region. Positions are in µm, like the cell centres.
* The counts recomputed from the molecules are compared with the table (`molecule_stats`).

    uv run scripts/create_resources/xenium_transcripts.py --dataset breast --raw <download dir> --out <out dir>
Then upload with scripts/upload_dataset.py (--max_obs 60000).
"""

import argparse
import json
import shutil
import tarfile
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

parser = argparse.ArgumentParser()
parser.add_argument("--dataset", required=True, choices=["breast", "lung", "mouse_brain"])
parser.add_argument("--raw", required=True, help="directory with the downloaded files (see above)")
parser.add_argument("--out", required=True)
parser.add_argument("--n_cells", type=int, default=50_000)
args = parser.parse_args()
raw, out = Path(args.raw), Path(args.out)
out.mkdir(parents=True, exist_ok=True)
prefix = {"breast": "rep1", "lung": "lung", "mouse_brain": "brain"}[args.dataset]
DATASET_ID = {"breast": "xenium_human_breast_cancer", "lung": "xenium_human_lung_cancer",
              "mouse_brain": "xenium_mouse_brain_coronal"}[args.dataset]
stats = {}

# the table
with h5py.File(raw / f"{prefix}_cell_feature_matrix.h5", "r") as f:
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
n_genes = X.shape[1]
print(f">> {X.shape[0]} cells x {n_genes} genes, {int(X.sum())} counts", flush=True)

cells = pd.read_parquet(raw / f"{prefix}_cells.parquet")
cells["cell_id"] = cells["cell_id"].astype(str)
cells = cells.set_index("cell_id").reindex(barcodes)
assert cells["x_centroid"].notna().all()
xy = cells[["x_centroid", "y_centroid"]].to_numpy(float)

if args.dataset == "breast":
  labels = pd.read_excel(raw / "Cell_Barcode_Type_Matrices.xlsx", sheet_name="Xenium R1 Fig1-5 (supervised)")
  labels = labels.astype({"Barcode": str}).set_index("Barcode")["Cluster"].astype(str)
  obs = {"cell_type": labels.reindex(barcodes).fillna("Unlabeled").to_numpy()}
  print(f">> {labels.reindex(barcodes).notna().sum()} of {len(barcodes)} cells with a cell type from the paper", flush=True)
else:
  with tarfile.open(raw / f"{prefix}_analysis.tar.gz") as tf:
    member = next(m for m in tf.getmembers() if m.name.endswith("gene_expression_graphclust/clusters.csv"))
    clusters = pd.read_csv(tf.extractfile(member)).astype(str).set_index("Barcode")["Cluster"]
  obs = {"cluster_10x": clusters.reindex(barcodes).fillna("none").to_numpy()}
  print(f">> {clusters.reindex(barcodes).notna().sum()} of {len(barcodes)} cells with a 10x cluster", flush=True)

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
  obs=pd.DataFrame({"cell_id": barcodes[keep], **{k: v[keep] for k, v in obs.items()}},
                   index=[f"cell_{b}" for b in barcodes[keep]]),
  var=pd.DataFrame({"feature_id": fid[is_gene], "feature_name": fname[is_gene]}, index=fname[is_gene]),
  obsm={"spatial": xy[keep]},
)
common = (f"points/transcripts holds the molecules (quality value >= 20) of these cells and the unassigned "
          f"molecules in the region, in µm. A square region of {keep.sum()} cells around the centre of the section.")
if args.dataset == "breast":
  adata.uns.update({
    "dataset_name": "Xenium human breast cancer",
    "dataset_url": "https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast",
    "dataset_reference": "10.1038/s41467-023-43458-x",
    "dataset_summary": f"Xenium ({n_genes} genes) FFPE human breast cancer section, with molecule positions (Janesick et al. 2023).",
    "dataset_description": (
      "10x Genomics Xenium preview data, FFPE human breast cancer, replicate 1 of block 1 (Janesick et al. 2023, "
      f"Nat Commun; CC BY 4.0). Counts of the {n_genes} genes from the cell_feature_matrix (controls dropped), cell "
      "centres in µm, the paper's supervised cell types (Fig. 1-5). " + common),
  })
elif args.dataset == "mouse_brain":
  adata.uns.update({
    "dataset_name": "Xenium mouse brain coronal section",
    "dataset_url": "https://www.10xgenomics.com/datasets/fresh-frozen-mouse-brain-for-xenium-explorer-demo-1-standard",
    "dataset_reference": "10.1038/s41592-026-03212-9",
    "dataset_summary": f"Xenium ({n_genes} genes) fresh frozen mouse brain coronal section, with molecule positions.",
    "dataset_description": (
      "10x Genomics Xenium demo data, fresh frozen mouse brain, one coronal section (Xenium Onboard Analysis 1.0.2, "
      "CC BY 4.0), the Xenium data of the resolVI paper (Ergen and Yosef 2026, Nat Methods; the reference). "
      f"Counts of the {n_genes} genes from the cell_feature_matrix (controls dropped), cell centres in µm, the 10x "
      "graph-based clusters in obs['cluster_10x'] (no cell types). " + common),
  })
else:
  adata.uns.update({
    "dataset_name": "Xenium human lung cancer",
    "dataset_url": "https://www.10xgenomics.com/datasets/preview-data-ffpe-human-lung-cancer-with-xenium-multimodal-cell-segmentation-1-standard",
    "dataset_reference": "10.1038/s41592-025-02697-0",
    "dataset_summary": f"Xenium ({n_genes} genes) FFPE human lung cancer section with multimodal cell segmentation, with molecule positions.",
    "dataset_description": (
      "10x Genomics Xenium preview data, FFPE human lung cancer, Xenium Onboard Analysis 2.0 with the multimodal "
      "cell segmentation (CC BY 4.0), as used in the Proseg paper (Jones et al. 2025, Nat Methods; the reference). "
      f"Counts of the {n_genes} genes from the cell_feature_matrix (controls dropped), cell centres in µm, the 10x "
      "graph-based clusters in obs['cluster_10x'] (no cell types). " + common),
  })
adata.uns.update({"dataset_id": DATASET_ID, "dataset_organism": "mus_musculus" if args.dataset == "mouse_brain" else "homo_sapiens"})

# the molecules
tx = pd.read_parquet(raw / f"{prefix}_transcripts.parquet", columns=["cell_id", "feature_name", "x_location", "y_location", "qv"])
tx["feature_name"] = tx["feature_name"].map(lambda b: b.decode() if isinstance(b, bytes) else b).astype("category")
stats["molecules"] = int(len(tx))
genes = set(adata.var["feature_name"])
is_tx_gene = tx["feature_name"].isin(genes).to_numpy()
# the dropped features, by kind (the part of the name before "_", e.g. NegControlProbe, BLANK, antisense)
dropped = tx.loc[~is_tx_gene, "feature_name"].astype(str).str.split("_").str[0].value_counts()
stats["molecules_dropped_features"] = {k: int(v) for k, v in dropped.items()}
good = tx["qv"].to_numpy() >= 20
stats["molecules_of_genes_qv_below_20"] = int((is_tx_gene & ~good).sum())
tx = tx[is_tx_gene & good]
tx["cell_id"] = tx["cell_id"].astype(str)
tx.loc[tx["cell_id"].isin(["-1", "UNASSIGNED"]), "cell_id"] = ""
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
