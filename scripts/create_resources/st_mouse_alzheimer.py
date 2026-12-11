# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "scipy", "pandas", "numpy"]
# ///
"""Convert the two Spatial Transcriptomics (ST) mouse brain sections used by MIST into a common dataset.

Source: Chen et al. 2020, Cell, "Spatial Transcriptomics and In Situ Sequencing to Study
Alzheimer's Disease" (doi:10.1016/j.cell.2020.06.038), GEO GSE152506, file
GSE152506_raw_counts.txt.gz (spots x genes, comma-separated; spot names `<section>__<x>_<y>`, with
x and y the spot's position on the ST array). MIST (Wang et al. 2022, Supplementary Table 1) used
sections B06_E1 (C57Bl/6J, 12 months, "MouseWT") and N06_D2 (App NL-G-F knock-in, 12 months,
"MouseAD").

    curl -o <raw>/GSE152506_raw_counts.txt.gz \\
      https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152506/suppl/GSE152506_raw_counts.txt.gz
    uv run scripts/create_resources/st_mouse_alzheimer.py --raw <raw> --out <dir>

Processing: the rows of the two sections; empty values (a gene not in that section's matrix) are 0;
counts are integers already; spots and genes without counts are removed. Coordinates are the array
positions times the ST spot spacing of 200 µm (no image registration is published). No labels.
"""
import argparse
import os
import shutil

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

parser = argparse.ArgumentParser()
parser.add_argument("--raw", required=True)
parser.add_argument("--out", required=True)
args = parser.parse_args()

SECTIONS = {"B06_E1": "wild type (C57Bl/6J), 12 months", "N06_D2": "App NL-G-F knock-in, 12 months"}
parts = []
for chunk in pd.read_csv(f"{args.raw}/GSE152506_raw_counts.txt.gz", index_col=0, chunksize=1000, dtype=np.float32,
                         converters={0: str}):
  chunk = chunk[chunk.index.str.split("__").str[0].isin(list(SECTIONS))]
  if len(chunk):
    parts.append(chunk)
df = pd.concat(parts)
print(f"{df.shape[0]} spots x {df.shape[1]} genes, {df.isna().values.mean():.3f} empty", flush=True)
x = df.fillna(0).to_numpy()
assert np.allclose(x, np.round(x)) and x.min() >= 0, "counts are not non-negative integers"
counts = sp.csr_matrix(np.round(x).astype(np.int64))
section = df.index.str.split("__").str[0].to_numpy()
pos = df.index.str.split("__").str[1].str.split("_", expand=True)
array_xy = np.column_stack([pos.get_level_values(0).astype(float), pos.get_level_values(1).astype(float)])
obs = pd.DataFrame({"section_id": section, "genotype": [SECTIONS[s] for s in section],
                    "array_x": array_xy[:, 0], "array_y": array_xy[:, 1]}, index=df.index.astype(str))
ro = np.asarray(counts.sum(1)).ravel() > 0
co = np.asarray(counts.sum(0)).ravel() > 0
var = pd.DataFrame({"feature_name": df.columns.astype(str)[co]}, index=df.columns.astype(str)[co])
adata = ad.AnnData(layers={"counts": counts[ro][:, co]}, obs=obs[ro].copy(), var=var, obsm={"spatial": array_xy[ro] * 200.0})
adata.var_names_make_unique()
adata.obs["assay"] = "Spatial Transcriptomics"
adata.uns = {
  "dataset_id": "st_mouse_brain_alzheimer",
  "dataset_name": "Spatial Transcriptomics - Mouse Brain, wild type and Alzheimer's model (2 sections)",
  "dataset_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152506",
  "dataset_reference": "10.1016/j.cell.2020.06.038",
  "dataset_summary": "Coronal mouse brain sections profiled with Spatial Transcriptomics (100 µm spots), one wild type and one App NL-G-F knock-in, both at 12 months.",
  "dataset_description": (
    "Chen et al. 2020 profiled coronal sections of App NL-G-F knock-in and C57Bl/6J mice at 3, 6, 12 and 18 months "
    "with Spatial Transcriptomics (ST, 100 µm spots, 200 µm apart). This dataset holds sections B06_E1 (wild type, "
    "12 months) and N06_D2 (App NL-G-F, 12 months), the two used by MIST (Wang et al. 2022). Raw counts of "
    "GSE152506_raw_counts.txt.gz; coordinates are array positions times 200 µm. GEO GSE152506."),
  "dataset_organism": "Mus musculus",
}
os.makedirs(args.out, exist_ok=True)
out = f"{args.out}/st_mouse_brain_alzheimer.anndata.zarr"
shutil.rmtree(out, ignore_errors=True)
adata.write_zarr(out)
tot = np.asarray(adata.layers["counts"].sum(1)).ravel()
for s in SECTIONS:
  m = adata.obs["section_id"].to_numpy() == s
  print(f"{s}: {m.sum()} spots, median counts {np.median(tot[m]):.0f}, {(tot[m] >= 1500).sum()} with >= 1500 counts", flush=True)
print(f"{adata.n_obs} spots x {adata.n_vars} genes -> {out}")
