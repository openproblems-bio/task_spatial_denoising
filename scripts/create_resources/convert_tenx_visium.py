# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "h5py", "scipy", "pandas", "numpy"]
# ///
"""Convert a 10x Genomics Visium example dataset (Space Ranger outputs) into a common spatial dataset.

    uv run scripts/create_resources/convert_tenx_visium.py <dataset id> <sample> <input dir> <output .anndata.zarr>

The input dir holds <sample>_filtered_feature_bc_matrix.h5 and the extracted <sample>_spatial.tar.gz
(spatial/tissue_positions_list.csv, spatial/scalefactors_json.json), from
https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/<sample>/<sample>_<file>. The raw UMI counts of
all in-tissue spots and all genes with counts are kept; duplicated gene symbols are made unique;
coordinates are the full-resolution pixel positions (x = pxl_col, y = pxl_row) converted to µm with
the 55 µm spot diameter. No labels.

Used for the 10x Visium mouse brain sections of the STAGATE paper (Dong & Zhang 2022):
  visium_mouse_brain_coronal_ff      V1_Adult_Mouse_Brain_Coronal_Section_1
  visium_mouse_brain_sagittal_posterior  V1_Mouse_Brain_Sagittal_Posterior
"""
import json, os, shutil, sys
import anndata as ad, h5py, numpy as np, pandas as pd, scipy.sparse as sp

DID, SAMPLE, RAW, OUT = sys.argv[1:5]
META = {
  "visium_mouse_brain_coronal_ff": dict(
    dataset_name="Visium - Adult Mouse Brain Coronal Section 1 (fresh frozen)",
    dataset_url="https://www.10xgenomics.com/datasets/adult-mouse-brain-coronal-section-1-fresh-frozen-1-standard-1-1-0",
    dataset_description="Coronal section of a fresh frozen adult mouse brain (C57BL/6) profiled by Visium Spatial Gene "
      "Expression, 10x Genomics example dataset V1_Adult_Mouse_Brain_Coronal_Section_1 (Space Ranger 1.1.0; CC BY 4.0); "
      "the coronal mouse brain section of the STAGATE paper."),
  "visium_mouse_brain_sagittal_posterior": dict(
    dataset_name="Visium - Mouse Brain Sagittal Posterior Section 1",
    dataset_url="https://www.10xgenomics.com/datasets/mouse-brain-serial-section-1-sagittal-posterior-1-standard-1-1-0",
    dataset_description="Sagittal section of the posterior half of a fresh frozen adult mouse brain (C57BL/6) profiled by "
      "Visium Spatial Gene Expression, 10x Genomics example dataset V1_Mouse_Brain_Sagittal_Posterior (serial section 1, "
      "Space Ranger 1.1.0; CC BY 4.0); the posterior mouse brain section of the STAGATE paper."),
}[DID]

with h5py.File(os.path.join(RAW, f"{SAMPLE}_filtered_feature_bc_matrix.h5"), "r") as f:
  m = f["matrix"]
  counts = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:])).T.tocsr()
  bc = m["barcodes"][:].astype(str)
  gid = m["features"]["id"][:].astype(str); gname = m["features"]["name"][:].astype(str)
pos = pd.read_csv(os.path.join(RAW, "spatial", "tissue_positions_list.csv"), header=None,
                  names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]).set_index("barcode").loc[bc]
assert (pos["in_tissue"] == 1).all()
scale = 55.0 / json.load(open(os.path.join(RAW, "spatial", "scalefactors_json.json")))["spot_diameter_fullres"]
coords = pos[["pxl_col", "pxl_row"]].to_numpy(float) * scale

counts.data = np.rint(counts.data).astype(np.int64); counts.eliminate_zeros()
names = pd.Index(gname); dup = names.duplicated(keep="first")
names = np.where(dup, names + "-" + pd.Series(names).groupby(names).cumcount().astype(str).values, names)
var = pd.DataFrame({"feature_id": gid, "feature_name": names}, index=names)
obs = pd.DataFrame({"array_row": pos["array_row"].values, "array_col": pos["array_col"].values}, index=bc)
ro = np.asarray(counts.sum(1)).ravel() > 0; co = np.asarray(counts.sum(0)).ravel() > 0
adata = ad.AnnData(layers={"counts": counts[ro][:, co]}, obs=obs[ro].copy(), var=var[co].copy(), obsm={"spatial": coords[ro]})
adata.obs["assay"] = "Visium"
adata.uns = {"dataset_id": DID, "dataset_reference": "10x Genomics example dataset",
             "dataset_summary": "Spatial gene expression of a mouse brain section (10x Genomics Visium example dataset).",
             "dataset_organism": "Mus musculus", **META}
adata.uns["dataset_description"] += " Raw UMI counts of all in-tissue spots, all genes with counts; coordinates in µm."
shutil.rmtree(OUT, ignore_errors=True); os.makedirs(os.path.dirname(OUT), exist_ok=True)
adata.write_zarr(OUT)
print(f"{DID}: {adata.n_obs} x {adata.n_vars}, median counts {np.median(np.asarray(adata.layers['counts'].sum(1)).ravel()):.0f}")
