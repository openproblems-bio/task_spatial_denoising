# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "h5py", "pandas", "pyarrow", "numpy", "scipy"]
# ///
"""Several 10x Xenium sections of one study with molecule positions, as one SpatialData store.

Like xenium_transcripts.py (one section), but for several sections, with `obs['section_id']`, so that
the crops form a replicate group. Cell ids are prefixed with the section (`<section>_<cell id>`).

`--dataset renal_cancer`: the clear-cell renal cell carcinoma Xenium data of the Proseg paper (Jones
et al. 2025, Nat Methods, doi:10.1038/s41592-025-02697-0), figshare "Xenium Renal Cell Carcinoma
Unprocessed", doi:10.6084/m9.figshare.29886158 (no licence stated; public, no login). Four patients,
380 genes (10x breast panel and 100 custom genes), Xenium Onboard Analysis output with the original
Xenium segmentation. One region per patient: tumor1_region4, tumor2_region4, tumor3_region1,
tumor4_region1. Files of the figshare folder `xenium-rcc-unprocessed/<region>/` saved as
`<region>_cell_feature_matrix.h5`, `<region>_cells.csv.gz`, `<region>_transcripts.csv.gz`. No labels.

`--dataset lung_fibrosis`: samples of Vannan et al. 2025, Nat Genet, doi:10.1038/s41588-025-02080-x,
GEO GSE250346 (no licence stated; public, no login): VUHD069 (GSM7990537) and VUHD095 (GSM7990538),
unaffected donors, and VUILD91MA (GSM7990556) and VUILD102MA (GSM7990542), more affected tissue of
two IPF patients. 343 genes. From each sample's `GSM..._output-XETG...tar.gz` (Xenium Onboard
Analysis 1.1.0.2, relabelled with the corrected gene panel by Xenium Ranger 1.7.0.2), the files of
`outs/` are extracted to `x_<sample>/`: `cell_feature_matrix.h5`, `cells.parquet`,
`transcripts.parquet`, `analysis/clustering/gene_expression_graphclust/clusters.csv` (the 10x
graph-based clusters, kept as `obs['cluster_10x']`; the authors' cell types are only in a large Seurat
object and are not used).

Processing, per section (as in xenium_transcripts.py):
* Only the genes ("Gene Expression") in the table and the molecules. The control features per cell
  (from the cell_feature_matrix, so with quality value >= 20, like the counts) are kept as
  `obs['n_neg_control_probe']`, `obs['n_neg_control_codeword']`, `obs['n_unassigned_codeword']`
  (and `obs['n_deprecated_codeword']` if the panel has them), with `cell_area` and `nucleus_area`.
* A square region around the centre of the section with about `--n_cells` cells (default 14,000;
  smaller sections are kept whole).
* Molecules: quality value >= 20, of the kept cells and those in no cell inside the region, in µm
  like the cell centres, with the section in `section_id`.
* The counts recomputed from the molecules are compared with the table, and the dropped molecules
  counted by kind (`molecule_stats` in the store's attributes, per section).

    uv run scripts/create_resources/xenium_sections.py --dataset renal_cancer --raw <download dir> --out <out dir>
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
import pyarrow as pa
import pyarrow.csv as pacsv
import scipy.sparse as sp

SECTIONS = {
  "renal_cancer": ["tumor1_region4", "tumor2_region4", "tumor3_region1", "tumor4_region1"],
  "lung_fibrosis": ["VUHD069", "VUHD095", "VUILD91MA", "VUILD102MA"],
}
DATASET_ID = {"renal_cancer": "xenium_human_renal_cancer", "lung_fibrosis": "xenium_human_lung_fibrosis"}
CONTROLS = {"Negative Control Probe": "n_neg_control_probe", "Negative Control Codeword": "n_neg_control_codeword",
            "Unassigned Codeword": "n_unassigned_codeword", "Blank Codeword": "n_unassigned_codeword",
            "Deprecated Codeword": "n_deprecated_codeword"}

parser = argparse.ArgumentParser()
parser.add_argument("--dataset", required=True, choices=list(SECTIONS))
parser.add_argument("--raw", required=True, help="directory with the downloaded files (see above)")
parser.add_argument("--out", required=True)
parser.add_argument("--n_cells", type=int, default=14_000, help="cells per section (about)")
args = parser.parse_args()
pa.set_cpu_count(4)  # leave cores free on a shared machine
raw, out = Path(args.raw), Path(args.out)
out.mkdir(parents=True, exist_ok=True)


def files(section):
  if args.dataset == "renal_cancer":
    return {"h5": raw / f"{section}_cell_feature_matrix.h5", "cells": raw / f"{section}_cells.csv.gz",
            "tx": raw / f"{section}_transcripts.csv.gz", "clusters": None}
  d = raw / f"x_{section}"
  return {"h5": d / "cell_feature_matrix.h5", "cells": d / "cells.parquet", "tx": d / "transcripts.parquet",
          "clusters": d / "analysis" / "clustering" / "gene_expression_graphclust" / "clusters.csv"}


def read_table(path, columns):
  if path.name.endswith(".parquet"):
    return pd.read_parquet(path, columns=columns)
  return pacsv.read_csv(path, convert_options=pacsv.ConvertOptions(
    include_columns=columns, column_types={"cell_id": "string"})).to_pandas()


def process(section):
  f = files(section)
  stats = {}
  with h5py.File(f["h5"], "r") as h:
    m = h["matrix"]
    X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:])).T.tocsr()
    barcodes = m["barcodes"][:].astype(str)
    ftype = m["features/feature_type"][:].astype(str)
    fname = m["features/name"][:].astype(str)
    fid = m["features/id"][:].astype(str)
  is_gene = ftype == "Gene Expression"
  obs = {}
  for t in np.unique(ftype[~is_gene]):
    per_cell = np.asarray(X[:, ftype == t].sum(axis=1)).ravel()
    stats[f"table_{t.lower().replace(' ', '_')}_counts"] = int(per_cell.sum())
    col = CONTROLS.get(t, "n_" + t.lower().replace(" ", "_"))
    obs[col] = obs.get(col, 0) + per_cell.astype(np.int32)
  X = X[:, is_gene]
  print(f">> {section}: {X.shape[0]} cells x {X.shape[1]} genes, {int(X.sum())} counts", flush=True)

  cells = read_table(f["cells"], ["cell_id", "x_centroid", "y_centroid", "cell_area", "nucleus_area"])
  cells["cell_id"] = cells["cell_id"].astype(str)
  cells = cells.set_index("cell_id").reindex(barcodes)
  assert cells["x_centroid"].notna().all()
  xy = cells[["x_centroid", "y_centroid"]].to_numpy(float)
  obs["cell_area"] = cells["cell_area"].to_numpy(np.float32)
  obs["nucleus_area"] = cells["nucleus_area"].to_numpy(np.float32)
  if f["clusters"] is not None:
    clusters = pd.read_csv(f["clusters"]).astype(str).set_index("Barcode")["Cluster"]
    obs["cluster_10x"] = clusters.reindex(barcodes).fillna("none").to_numpy()
    print(f"   {clusters.reindex(barcodes).notna().sum()} cells with a 10x cluster", flush=True)

  # a square region around the centre with about n_cells cells
  centre = np.median(xy, axis=0)
  cheb = np.abs(xy - centre).max(axis=1)
  half = float(np.sort(cheb)[min(args.n_cells, len(cheb)) - 1])
  box = (centre - half, centre + half)
  keep = cheb <= half
  stats["cells_in_section"] = int(len(barcodes))
  stats["region_um"] = {"x": [float(box[0][0]), float(box[1][0])], "y": [float(box[0][1]), float(box[1][1])]}
  print(f"   region x {box[0][0]:.0f}-{box[1][0]:.0f}, y {box[0][1]:.0f}-{box[1][1]:.0f} µm: {keep.sum()} cells", flush=True)

  # the molecules
  tx = read_table(f["tx"], ["cell_id", "feature_name", "x_location", "y_location", "qv"])
  tx["feature_name"] = tx["feature_name"].map(lambda b: b.decode() if isinstance(b, bytes) else b).astype("category")
  stats["molecules"] = int(len(tx))
  genes = fname[is_gene]
  is_tx_gene = tx["feature_name"].isin(set(genes)).to_numpy()
  dropped = tx.loc[~is_tx_gene, "feature_name"].astype(str).str.split("_").str[0].value_counts()
  stats["molecules_dropped_features"] = {k: int(v) for k, v in dropped.items()}
  good = tx["qv"].to_numpy() >= 20
  stats["molecules_of_genes_qv_below_20"] = int((is_tx_gene & ~good).sum())
  tx = tx[is_tx_gene & good].copy()
  tx["cell_id"] = tx["cell_id"].astype(str)
  tx.loc[tx["cell_id"].isin(["-1", "0", "UNASSIGNED", ""]), "cell_id"] = ""
  print(f"   {stats['molecules']} molecules, {len(tx)} of the genes with qv >= 20", flush=True)

  # match with the table (all cells of the section)
  per_cell = tx.loc[tx["cell_id"] != ""].groupby(["cell_id", "feature_name"], observed=True).size()
  rows = pd.Index(barcodes).get_indexer(per_cell.index.get_level_values(0))
  cols = pd.Index(genes).get_indexer(per_cell.index.get_level_values(1).astype(str))
  ok = (rows >= 0) & (cols >= 0)
  stats["molecules_in_cells_not_in_table"] = int(per_cell.to_numpy()[~ok].sum())
  M = sp.csr_matrix((per_cell.to_numpy()[ok], (rows[ok], cols[ok])), shape=X.shape)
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
  print(f"   match: {json.dumps(stats['match'])}", flush=True)

  kept_ids = set(barcodes[keep])
  in_box = tx["x_location"].between(box[0][0], box[1][0]) & tx["y_location"].between(box[0][1], box[1][1])
  tx = tx[tx["cell_id"].isin(kept_ids) | ((tx["cell_id"] == "") & in_box)]
  stats["molecules_kept"] = int(len(tx))
  stats["molecules_kept_outside_cells"] = int((tx["cell_id"] == "").sum())
  print(f"   {len(tx)} molecules kept, {stats['molecules_kept_outside_cells']} outside cells", flush=True)
  ids = np.array([f"{section}_{b}" for b in barcodes[keep]])
  points = pd.DataFrame({
    "x": tx["x_location"].to_numpy(np.float32), "y": tx["y_location"].to_numpy(np.float32),
    "feature_name": tx["feature_name"].astype(str).to_numpy(),
    "cell_id": np.where(tx["cell_id"].to_numpy() == "", "", section + "_" + tx["cell_id"].to_numpy()),
    "qv": tx["qv"].to_numpy(np.float32), "section_id": section,
  })
  adata = ad.AnnData(
    X=None, layers={"counts": X[keep].astype(np.int32)},
    obs=pd.DataFrame({"cell_id": ids, "section_id": section, **{k: v[keep] for k, v in obs.items()}}, index=ids),
    var=pd.DataFrame({"feature_id": fid[is_gene], "feature_name": genes}, index=genes),
    obsm={"spatial": xy[keep]},
  )
  return adata, points, stats


tables, points, stats = [], [], {}
for section in SECTIONS[args.dataset]:
  a, p, s = process(section)
  if tables:
    assert list(a.var_names) == list(tables[0].var_names), f"{section}: other genes"
  tables.append(a)
  points.append(p)
  stats[section] = s
var = tables[0].var.copy()
adata = ad.concat(tables, join="outer", fill_value=0)
adata.var = var
for col in adata.obs.columns:
  if col.startswith("n_"):
    adata.obs[col] = adata.obs[col].fillna(0).astype(np.int32)
adata.obs["section_id"] = adata.obs["section_id"].astype("category")
points = pd.concat(points, ignore_index=True)
for col in ["feature_name", "section_id"]:
  points[col] = points[col].astype("category")
n_genes = adata.n_vars
per_section = ", ".join(f"{s} {int((adata.obs['section_id'] == s).sum())}" for s in SECTIONS[args.dataset])
common = (f"Per section a square region of about {args.n_cells} cells around its centre (cells: {per_section}); "
          "obs['section_id'] holds the section and cell ids are prefixed with it. points/transcripts holds the "
          "molecules (quality value >= 20) of these cells and the unassigned molecules in each region, in µm, with "
          "obs-matching cell_id and section_id. Negative control and unassigned codeword counts per cell (quality "
          "value >= 20) are in obs['n_neg_control_probe'], obs['n_neg_control_codeword'], obs['n_unassigned_codeword'].")
if args.dataset == "renal_cancer":
  adata.uns.update({
    "dataset_name": "Xenium human renal cell carcinoma",
    "dataset_url": "https://doi.org/10.6084/m9.figshare.29886158",
    "dataset_reference": "10.1038/s41592-025-02697-0",
    "dataset_summary": f"Xenium ({n_genes} genes) FFPE clear-cell renal cell carcinoma, four patients, with molecule positions (Proseg paper).",
    "dataset_description": (
      "Xenium data of four clear-cell renal cell carcinoma patients (tumour and adjacent tissue) from the Proseg paper "
      "(Jones et al. 2025, Nat Methods; figshare 10.6084/m9.figshare.29886158, 'Xenium Renal Cell Carcinoma Unprocessed', "
      "no licence stated). One region per patient: tumor1_region4, tumor2_region4, tumor3_region1, tumor4_region1. "
      f"Counts of the {n_genes} genes (10x breast panel and 100 custom genes) from the cell_feature_matrix of the original "
      "Xenium segmentation, cell centres in µm, no labels. " + common),
  })
else:
  adata.uns.update({
    "dataset_name": "Xenium human lung fibrosis",
    "dataset_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346",
    "dataset_reference": "10.1038/s41588-025-02080-x",
    "dataset_summary": f"Xenium ({n_genes} genes) FFPE human lung, two unaffected donors and two IPF patients, with molecule positions (Vannan et al. 2025).",
    "dataset_description": (
      "Four samples of Vannan et al. 2025 (Nat Genet; GEO GSE250346, no licence stated): VUHD069 and VUHD095 (unaffected "
      "donors), VUILD91MA and VUILD102MA (more affected tissue of two IPF patients). Xenium Onboard Analysis 1.1.0.2 output "
      "relabelled with the corrected gene panel (Xenium Ranger 1.7.0.2). "
      f"Counts of the {n_genes} genes from the cell_feature_matrix, cell centres in µm, the 10x graph-based clusters in "
      "obs['cluster_10x'] (no cell types). " + common),
  })
adata.uns.update({"dataset_id": DATASET_ID[args.dataset], "dataset_organism": "homo_sapiens"})
print(f">> {adata.n_obs} cells x {adata.n_vars} genes, {len(points)} molecules", flush=True)

store = out / f"{DATASET_ID[args.dataset]}.spatialdata.zarr"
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
