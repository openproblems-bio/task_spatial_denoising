# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "h5py", "scipy", "pandas", "numpy"]
# ///
"""Convert the 10x Genomics Visium datasets used by the MIST paper into common spatial datasets.

MIST (Wang et al. 2022, Nat Commun, doi:10.1038/s41467-022-34567-0), Supplementary Table 1, used
nine 10x Genomics Visium datasets. Eight are converted here; the ninth (Human Breast Cancer: Ductal
Carcinoma In Situ, Invasive Carcinoma, FFPE) is already loaded by openproblems-bio/datasets as
`spatial/tenx_visium/visium/human_breast_cancer_2`. All are CC BY 4.0 (10x Genomics dataset pages).

For each sample, download into its own empty directory <raw>/<sample>/ the files
https://cf.10xgenomics.com/samples/spatial-exp/<version>/<sample>/<sample>_<file> with <file> in
filtered_feature_bc_matrix.h5, spatial.tar.gz and analysis.tar.gz, and extract both tarballs there
(`tar --no-same-owner -xzf`). Then:

    uv run scripts/create_resources/tenx_visium_mist.py --raw ~/a2data/mist_denoist/visium --out <dir>

Processing: the filtered matrix (spots under tissue), "Gene Expression" features only, raw UMI
counts as they are; spots and genes without counts removed; coordinates are the spot centres in
full-resolution image pixels (x = column, y = row); `cell_type` is the Space Ranger graph-based
clustering (`analysis/clustering/graphclust`), not a cell type annotation. The two Breast Cancer
Block A sections (serial sections of one block) are one dataset with `section_id`.
"""
import argparse
import os
import shutil

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

parser = argparse.ArgumentParser()
parser.add_argument("--raw", required=True)
parser.add_argument("--out", required=True)
args = parser.parse_args()

TENX = "https://www.10xgenomics.com/datasets/"
COMMON = (" Space Ranger filtered matrix (spots under tissue), raw UMI counts, all genes with counts;"
          " cell_type is the Space Ranger graph-based clustering. 10x Genomics example dataset, CC BY 4.0."
          " Used by MIST (Wang et al. 2022, Nat Commun).")
D = {
  "visium_human_breast_cancer_block_a": dict(
    samples={"section_1": "V1_Breast_Cancer_Block_A_Section_1", "section_2": "V1_Breast_Cancer_Block_A_Section_2"},
    dataset_name="10X Visium - Human Breast Cancer Block A (2 serial sections)",
    dataset_url=TENX + "human-breast-cancer-block-a-section-1-1-standard-1-1-0",
    dataset_summary="Two serial fresh frozen sections of one invasive ductal carcinoma block, profiled with Visium v1.",
    dataset_description="10x Genomics obtained fresh frozen human breast tissue (invasive ductal carcinoma, from BioIVT Asterand) and profiled two serial sections (Block A Section 1 and Section 2) with Visium Spatial Gene Expression, Space Ranger 1.1.0."),
  "visium_human_prostate_acinar_carcinoma": dict(
    samples={"": "Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma"},
    dataset_name="10X Visium - Human Prostate Cancer, Acinar Cell Carcinoma (FFPE)",
    dataset_url=TENX + "human-prostate-cancer-acinar-cell-carcinoma-ffpe-1-standard",
    dataset_summary="FFPE human prostate acinar cell carcinoma profiled with Visium for FFPE (human whole transcriptome probe set).",
    dataset_description="10x Genomics FFPE human prostate cancer (acinar cell carcinoma) section, Visium Spatial Gene Expression for FFPE with the Human Whole Transcriptome Probe Set, Space Ranger 1.3.0."),
  "visium_human_prostate_adenocarcinoma": dict(
    samples={"": "Visium_FFPE_Human_Prostate_Cancer"},
    dataset_name="10X Visium - Human Prostate Cancer, Adenocarcinoma with Invasive Carcinoma (FFPE)",
    dataset_url=TENX + "human-prostate-cancer-adenocarcinoma-with-invasive-carcinoma-ffpe-1-standard-1-3-0",
    dataset_summary="FFPE human prostate adenocarcinoma with invasive carcinoma profiled with Visium for FFPE (human whole transcriptome probe set).",
    dataset_description="10x Genomics FFPE human prostate cancer (adenocarcinoma with invasive carcinoma) section, Visium Spatial Gene Expression for FFPE with the Human Whole Transcriptome Probe Set, Space Ranger 1.3.0."),
  "visium_human_breast_idc_cd3": dict(
    samples={"": "V1_Human_Invasive_Ductal_Carcinoma"},
    dataset_name="10X Visium - Human Invasive Ductal Carcinoma (CD3 immunofluorescence)",
    dataset_url=TENX + "invasive-ductal-carcinoma-stained-with-fluorescent-cd-3-antibody-1-standard-1-2-0",
    dataset_summary="Fresh frozen human breast invasive ductal carcinoma stained with a fluorescent CD3 antibody, profiled with Visium v1.",
    dataset_description="10x Genomics fresh frozen human invasive ductal carcinoma section, immunofluorescence for CD3 and DAPI, Visium Spatial Gene Expression, Space Ranger 1.2.0."),
  "visium_human_ovarian_cancer": dict(
    samples={"": "Parent_Visium_Human_OvarianCancer"},
    dataset_name="10X Visium - Human Ovarian Cancer (whole transcriptome)",
    dataset_url=TENX + "human-ovarian-cancer-whole-transcriptome-analysis-stains-dapi-anti-pan-ck-anti-cd-45-1-standard-1-2-0",
    dataset_summary="Fresh frozen human ovarian cancer stained for DAPI, PanCK and CD45, profiled with Visium v1 (whole transcriptome).",
    dataset_description="10x Genomics fresh frozen human ovarian tumour section, immunofluorescence for DAPI, anti-PanCK and anti-CD45, Visium Spatial Gene Expression whole transcriptome library (parent of the targeted panels), Space Ranger 1.2.0."),
  "visium_human_glioblastoma": dict(
    samples={"": "Parent_Visium_Human_Glioblastoma"},
    dataset_name="10X Visium - Human Glioblastoma (whole transcriptome)",
    dataset_url=TENX + "human-glioblastoma-whole-transcriptome-analysis-1-standard-1-2-0",
    dataset_summary="Fresh frozen human glioblastoma profiled with Visium v1 (whole transcriptome).",
    dataset_description="10x Genomics fresh frozen human glioblastoma section, H&E, Visium Spatial Gene Expression whole transcriptome library (parent of the targeted panels), Space Ranger 1.2.0."),
  "visium_human_colorectal_cancer_wta": dict(
    samples={"": "Parent_Visium_Human_ColorectalCancer"},
    dataset_name="10X Visium - Human Colorectal Cancer (whole transcriptome)",
    dataset_url=TENX + "human-colorectal-cancer-whole-transcriptome-analysis-1-standard-1-2-0",
    dataset_summary="Fresh frozen human colorectal cancer profiled with Visium v1 (whole transcriptome).",
    dataset_description="10x Genomics fresh frozen human colorectal cancer section, H&E, Visium Spatial Gene Expression whole transcriptome library (parent of the targeted panels), Space Ranger 1.2.0."),
}


def read_10x_h5(path):
  with h5py.File(path, "r") as f:
    m = f["matrix"]
    shape = tuple(m["shape"][:])
    x = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape).T.tocsr()  # spots x features
    bc = m["barcodes"][:].astype(str)
    feat = m["features"]
    var = pd.DataFrame({"feature_id": feat["id"][:].astype(str), "feature_name": feat["name"][:].astype(str),
                        "feature_type": feat["feature_type"][:].astype(str)})
  keep = (var["feature_type"] == "Gene Expression").to_numpy()
  return x[:, keep], bc, var[keep].drop(columns="feature_type").reset_index(drop=True)


def read_sample(d, sample):
  x, bc, var = read_10x_h5(f"{d}/{sample}_filtered_feature_bc_matrix.h5")
  pos_file = next(f for f in ["tissue_positions.csv", "tissue_positions_list.csv"] if os.path.exists(f"{d}/spatial/{f}"))
  pos = pd.read_csv(f"{d}/spatial/{pos_file}", header=0 if pos_file == "tissue_positions.csv" else None)
  pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
  pos = pos.set_index("barcode").loc[bc]
  clusters = pd.read_csv(f"{d}/analysis/clustering/graphclust/clusters.csv").set_index("Barcode")["Cluster"]
  obs = pd.DataFrame({"barcode": bc, "array_row": pos["array_row"].to_numpy(), "array_col": pos["array_col"].to_numpy(),
                      "cell_type": ["cluster_" + str(c) for c in clusters.reindex(bc).fillna(-1).astype(int)]}, index=bc)
  coords = pos[["pxl_col", "pxl_row"]].to_numpy(float)
  return x, obs, var, coords


os.makedirs(args.out, exist_ok=True)
for did, s in D.items():
  parts = []
  for section, sample in s["samples"].items():
    x, obs, var, coords = read_sample(os.path.join(args.raw, sample), sample)
    if section:
      obs["section_id"] = section
      obs.index = [f"{section}_{b}" for b in obs.index]
    parts.append((x, obs, var, coords))
  var = parts[0][2]
  for p in parts[1:]:
    assert (p[2]["feature_id"].to_numpy() == var["feature_id"].to_numpy()).all(), "different genes between sections"
  counts = sp.vstack([p[0] for p in parts]).tocsr().astype(np.int64)
  obs = pd.concat([p[1] for p in parts])
  coords = np.vstack([p[3] for p in parts])
  counts.eliminate_zeros()
  ro = np.asarray(counts.sum(1)).ravel() > 0
  co = np.asarray(counts.sum(0)).ravel() > 0
  var = var[co].copy()
  var.index = var["feature_name"].to_numpy()
  adata = ad.AnnData(layers={"counts": counts[ro][:, co]}, obs=obs[ro].copy(), var=var, obsm={"spatial": coords[ro]})
  adata.var_names_make_unique()
  adata.obs["assay"] = "Visium"
  adata.uns = {"dataset_id": did, "dataset_organism": "Homo sapiens",
               **{k: s[k] for k in ["dataset_name", "dataset_url", "dataset_summary", "dataset_description"]}}
  adata.uns["dataset_description"] += COMMON
  out = f"{args.out}/{did}.anndata.zarr"
  shutil.rmtree(out, ignore_errors=True)
  adata.write_zarr(out)
  tot = np.asarray(adata.layers["counts"].sum(1)).ravel()
  print(f"{did}: {adata.n_obs} spots x {adata.n_vars} genes, median counts {np.median(tot):.0f}, "
        f"{adata.obs['cell_type'].nunique()} clusters" + (f", sections {dict(adata.obs['section_id'].value_counts())}" if "section_id" in adata.obs else ""), flush=True)
