# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "scipy", "pandas", "numpy"]
# ///
"""Convert the single-section datasets of the STAGATE paper (Dong & Zhang 2022) into common spatial
datasets (all genes with counts, raw counts as integers). The DLPFC sections are converted by
convert_dlpfc.py.

    uv run scripts/create_resources/convert_stagate.py <dataset id> <input dir> <output .anndata.zarr>

slideseqv2_mouse_hippocampus: Slide-seqV2 puck 200115_08 (Stickels et al. 2021, SCP815), as re-hosted
  in Zenodo 10.5281/zenodo.12785822. Input dir holds
    Slide-seqV2_stickels2020highly_stickels2021highly_Slide-seqV2_Mouse_Hippocampus_Puck_200115_08_data_whole.h5ad
    Slide-seqV2_stickels2020highly_palla2021squidpy_Slide-seqV2_Mouse_Cortex_data_whole.h5ad
  (https://zenodo.org/records/12785822/files/<name>?download=1). The second file is the squidpy version
  of the same puck: 41,786 of the 53,208 beads (squidpy's filter of at least 100 counts and its crop to
  the tissue), at the same coordinates, with bead labels (`cluster`) made by A. Goeva and E. Macosko
  (third-party, method not documented). Only these labelled beads are kept, with `cluster` as
  obs['cell_type'], as the openproblems-bio/datasets loader zenodo/slideseqv2/mouse_hippocampus_puck
  does. Coordinates are the authors' bead positions (unit not stated, about 0.65 µm).
"""
import os, shutil, sys
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp

DID, RAW, OUT = sys.argv[1:4]


def slideseqv2_mouse_hippocampus():
  a = ad.read_h5ad(os.path.join(RAW, "Slide-seqV2_stickels2020highly_stickels2021highly_Slide-seqV2_Mouse_Hippocampus_Puck_200115_08_data_whole.h5ad"))
  lab = ad.read_h5ad(os.path.join(RAW, "Slide-seqV2_stickels2020highly_palla2021squidpy_Slide-seqV2_Mouse_Cortex_data_whole.h5ad"), backed="r")
  keep = a.obs_names.isin(lab.obs_names)
  a = a[keep]
  lpos = pd.DataFrame(np.asarray(lab.obsm["spatial"]), index=lab.obs_names).loc[a.obs_names].to_numpy()
  assert np.allclose(lpos, np.asarray(a.obsm["spatial"])), "bead positions differ"
  counts = sp.csr_matrix(a.X)
  obs = pd.DataFrame({"cell_type": lab.obs["cluster"].astype(str).reindex(a.obs_names).values}, index=a.obs_names.astype(str))
  var = pd.DataFrame({"feature_name": a.var_names.astype(str)}, index=a.var_names.astype(str))
  meta = {
    "dataset_name": "Slide-seqV2 - Mouse Hippocampus Puck",
    "dataset_url": "https://singlecell.broadinstitute.org/single_cell/study/SCP815",
    "dataset_reference": "stickels2020highly",
    "dataset_summary": "Highly sensitive spatial transcriptomics at near-cellular resolution with Slide-seqV2.",
    "dataset_description": "Gene expression library of mouse hippocampus puck 200115_08 profiled using Slide-seq V2 "
      "(Stickels et al. 2021, SCP815; used by STAGATE). The 41,786 beads of the squidpy version of the puck "
      "(at least 100 counts, cropped to the tissue), with its bead labels (A. Goeva and E. Macosko; third-party, "
      "method not documented) as cell types. All genes with counts; from Zenodo record 10.5281/zenodo.12785822 "
      "(original data under the Single Cell Portal terms).",
    "dataset_organism": "Mus musculus",
  }
  return counts, obs, var, np.asarray(a.obsm["spatial"], float)[:, :2], "Slide-seqV2", meta


counts, obs, var, coords, assay, meta = {"slideseqv2_mouse_hippocampus": slideseqv2_mouse_hippocampus}[DID]()
counts.data = np.rint(counts.data).astype(np.int64); counts.eliminate_zeros()
ro = np.asarray(counts.sum(1)).ravel() > 0; co = np.asarray(counts.sum(0)).ravel() > 0
adata = ad.AnnData(layers={"counts": counts[ro][:, co]}, obs=obs[ro].copy(), var=var[co].copy(), obsm={"spatial": coords[ro]})
adata.obs["assay"] = assay
if "cell_type" in adata.obs: adata.obs["cell_type"] = adata.obs["cell_type"].astype("category")
adata.var_names_make_unique(); adata.obs_names_make_unique()
adata.var["feature_name"] = adata.var_names.astype(str)
adata.uns = {"dataset_id": DID, **meta}
shutil.rmtree(OUT, ignore_errors=True); os.makedirs(os.path.dirname(OUT), exist_ok=True)
adata.write_zarr(OUT)
lib = np.asarray(adata.layers["counts"].sum(1)).ravel()
print(f"{DID}: {adata.n_obs} x {adata.n_vars}, median counts {np.median(lib):.0f}, max value {adata.layers['counts'].max()}")
if "cell_type" in adata.obs: print(adata.obs["cell_type"].value_counts().to_string())
