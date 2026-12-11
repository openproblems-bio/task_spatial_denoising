# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "h5py", "scipy", "pandas", "numpy"]
# ///
"""Convert the 12 human DLPFC Visium sections of Maynard et al. 2021 (spatialLIBD) into one common
spatial dataset with a `section_id` column, as used by STAGATE (Dong & Zhang 2022).

Inputs (in the directory given as the first argument; the output store is the second argument):

  <sample>_filtered_feature_bc_matrix.h5   https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/<sample>_filtered_feature_bc_matrix.h5
  <sample>_tissue_positions_list.txt       https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/<sample>/tissue_positions_list.txt
  <sample>_scalefactors_json.json          https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/<sample>/scalefactors_json.json
  barcode_level_layer_map.tsv              https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/barcode_level_layer_map.tsv

for the samples 151507-151510 and 151669-151676. The raw UMI counts of the Space Ranger filtered
matrices are kept for all genes with counts. Spots without a manual layer annotation (L1-L6, WM) are
dropped, as in STAGATE and spatialLIBD. Coordinates are the full-resolution pixel positions
(x = pxl_col, y = pxl_row) converted to µm with the 55 µm spot diameter.

    uv run scripts/create_resources/convert_dlpfc.py ~/a2data/stagate/dlpfc ~/a2data/stagate/out/visium_human_dlpfc.anndata.zarr
"""
import json, os, shutil, sys
import anndata as ad, h5py, numpy as np, pandas as pd, scipy.sparse as sp

RAW, OUT = sys.argv[1], sys.argv[2]
SAMPLES = ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672",
           "151673", "151674", "151675", "151676"]


def read_10x_h5(path):
  with h5py.File(path, "r") as f:
    m = f["matrix"]
    shape = tuple(m["shape"][:])  # genes x barcodes
    x = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape).T.tocsr()
    bc = m["barcodes"][:].astype(str)
    gid = m["features"]["id"][:].astype(str); gname = m["features"]["name"][:].astype(str)
  return x, bc, gid, gname


layers = pd.read_csv(os.path.join(RAW, "barcode_level_layer_map.tsv"), sep="\t", header=None,
                     names=["barcode", "sample", "layer"], dtype=str)
parts, gene_ids = [], None
for s in SAMPLES:
  x, bc, gid, gname = read_10x_h5(os.path.join(RAW, f"{s}_filtered_feature_bc_matrix.h5"))
  if gene_ids is None: gene_ids, gene_names = gid, gname
  assert (gid == gene_ids).all(), s
  pos = pd.read_csv(os.path.join(RAW, f"{s}_tissue_positions_list.txt"), header=None,
                    names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]).set_index("barcode")
  scale = 55.0 / json.load(open(os.path.join(RAW, f"{s}_scalefactors_json.json")))["spot_diameter_fullres"]
  lab = layers[layers["sample"] == s].set_index("barcode")["layer"]
  keep = np.isin(bc, lab.index)
  x, bc = x[keep], bc[keep]
  p = pos.loc[bc]
  assert (p["in_tissue"] == 1).all(), s
  obs = pd.DataFrame({"section_id": s, "cell_type": lab.loc[bc].values,
                      "array_row": p["array_row"].values, "array_col": p["array_col"].values},
                     index=[f"{s}_{b}" for b in bc])
  coords = p[["pxl_col", "pxl_row"]].to_numpy(float) * scale
  parts.append((x, obs, coords))
  print(f"{s}: {keep.sum()} of {len(keep)} spots with a layer label", flush=True)

counts = sp.vstack([p[0] for p in parts]).tocsr()
counts.data = np.rint(counts.data).astype(np.int64); counts.eliminate_zeros()
obs = pd.concat([p[1] for p in parts]); coords = np.vstack([p[2] for p in parts])
for c in ["section_id", "cell_type"]: obs[c] = obs[c].astype("category")
# unique gene symbols (as anndata's var_names_make_unique): the crops use feature_name as var_names
names = pd.Index(gene_names); dup = names.duplicated(keep="first")
names = np.where(dup, names + "-" + pd.Series(names).groupby(names).cumcount().astype(str).values, names)
var = pd.DataFrame({"feature_id": gene_ids, "feature_name": names}, index=names)
ro = np.asarray(counts.sum(1)).ravel() > 0; co = np.asarray(counts.sum(0)).ravel() > 0
adata = ad.AnnData(layers={"counts": counts[ro][:, co]}, obs=obs[ro].copy(), var=var[co].copy(), obsm={"spatial": coords[ro]})
adata.obs["assay"] = "Visium"
adata.uns = {
  "dataset_id": "visium_human_dlpfc",
  "dataset_name": "Visium - Human DLPFC (spatialLIBD, 12 sections)",
  "dataset_url": "http://research.libd.org/spatialLIBD/",
  "dataset_reference": "maynard2021transcriptome",
  "dataset_summary": "Transcriptome-scale spatial gene expression in the human dorsolateral prefrontal cortex.",
  "dataset_description": "12 Visium sections of human dorsolateral prefrontal cortex from 3 donors (per donor, "
    "two pairs of directly adjacent 10 µm sections, the pairs 300 µm apart), with manual annotation of the cortical layers "
    "L1-L6 and white matter (obs['cell_type']). Maynard et al. 2021, Nat Neurosci, "
    "doi:10.1038/s41593-020-00787-0. Raw UMI counts of the Space Ranger filtered matrices, all genes with "
    "counts, spots with a layer annotation; duplicated gene symbols made unique; coordinates in µm. Data: LieberInstitute/HumanPilot (Artistic-2.0) "
    "and the spatialLIBD S3 bucket.",
  "dataset_organism": "Homo sapiens",
}
shutil.rmtree(OUT, ignore_errors=True); os.makedirs(os.path.dirname(OUT), exist_ok=True)
adata.write_zarr(OUT)
lib = np.asarray(adata.layers["counts"].sum(1)).ravel()
print(f"{adata.n_obs} x {adata.n_vars}, median counts {np.median(lib):.0f}, max value {adata.layers['counts'].max()}")
print(adata.obs.groupby("section_id", observed=True).size().to_string())
print(adata.obs["cell_type"].value_counts().to_string())
