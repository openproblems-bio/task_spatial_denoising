# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "scipy", "pandas", "numpy"]
# ///
"""Convert the Spatial Transcriptomics (ST) melanoma sections of Thrane et al. 2018 into a common dataset.

Source: Thrane et al. 2018, Cancer Research 78(20):5970-5979, "Spatially Resolved Transcriptomics
Enables Dissection of Genetic Heterogeneity in Stage III Cutaneous Malignant Melanoma"
(doi:10.1158/0008-5472.CAN-18-0747). The original site (spatialtranscriptomicsresearch.org) is offline;
the authors' files are on Zenodo, 10.5281/zenodo.8215682 (CC BY 4.0), one zip with
`Count_data/ST_mel<patient>_rep<replicate>_counts.tsv` (genes x spots, gene names
`<symbol> <Ensembl id>`, spot names `<x>x<y>`, the spot's position on the ST array) and H&E images.
Used by MIST (Wang et al. 2022) as its melanoma data.

    curl -L -o <raw>/Thrane_et_al_2018_CAN_RES.zip \\
      https://zenodo.org/api/records/8215682/files/Thrane_et_al_2018_CAN_RES.zip/content
    uv run scripts/create_resources/st_human_melanoma.py --raw <raw> --out <dir>

Processing: all 8 sections (4 patients, 2 replicate sections each), section ids `mel<p>_rep<r>`;
genes are matched by Ensembl id across sections (missing = 0) and named by symbol; spots and genes
without counts are removed. Coordinates are the array positions times the ST spot spacing of
200 µm (spot diameter 100 µm). No labels.
"""
import argparse
import os
import re
import shutil
import zipfile

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

parser = argparse.ArgumentParser()
parser.add_argument("--raw", required=True)
parser.add_argument("--out", required=True)
args = parser.parse_args()

frames, sections = [], []
with zipfile.ZipFile(f"{args.raw}/Thrane_et_al_2018_CAN_RES.zip") as z:
  for name in sorted(z.namelist()):
    m = re.fullmatch(r"Thrane_et_al_2018_CAN_RES/Count_data/ST_(mel\d)_(rep\d)_counts\.tsv", name)
    if not m:
      continue
    df = pd.read_csv(z.open(name), sep="\t", index_col=0)
    sec = f"{m.group(1)}_{m.group(2)}"
    df = df.T  # spots x genes
    df.index = sec + "_" + df.index.astype(str)
    frames.append(df)
    sections.append(sec)
    print(f"{sec}: {df.shape[0]} spots x {df.shape[1]} genes, {int(df.values.sum())} counts", flush=True)

df = pd.concat(frames).fillna(0)
x = df.to_numpy(np.float64)
assert np.allclose(x, np.round(x)) and x.min() >= 0, "counts are not non-negative integers"
counts = sp.csr_matrix(np.round(x).astype(np.int32))
section = np.array([i.rsplit("_", 1)[0] for i in df.index])
xy = np.array([[float(v) for v in i.rsplit("_", 1)[1].split("x")] for i in df.index])
genes = df.columns.astype(str)
symbol = genes.str.split(" ").str[0]
ensembl = genes.str.split(" ").str[1]
obs = pd.DataFrame({"section_id": section, "patient_id": [s.split("_")[0] for s in section],
                    "array_x": xy[:, 0], "array_y": xy[:, 1]}, index=df.index.astype(str))
ro = np.asarray(counts.sum(1)).ravel() > 0
co = np.asarray(counts.sum(0)).ravel() > 0
var = pd.DataFrame({"feature_id": ensembl[co], "feature_name": symbol[co]}, index=symbol[co])
adata = ad.AnnData(layers={"counts": counts[ro][:, co]}, obs=obs[ro].copy(), var=var, obsm={"spatial": xy[ro] * 200.0})
adata.var_names_make_unique()
adata.uns = {
  "dataset_id": "st_human_melanoma",
  "dataset_name": "Spatial Transcriptomics - Human melanoma lymph node metastases (8 sections)",
  "dataset_url": "https://doi.org/10.5281/zenodo.8215682",
  "dataset_reference": "10.1158/0008-5472.CAN-18-0747",
  "dataset_summary": "Stage III cutaneous malignant melanoma lymph node biopsies of 4 patients, 2 sections each, profiled with Spatial Transcriptomics (100 µm spots).",
  "dataset_description": (
    "Thrane et al. 2018 (Cancer Research) profiled lymph node biopsies of 4 stage III melanoma patients with "
    "Spatial Transcriptomics (ST, 100 µm spots, 200 µm apart), two replicate sections per patient. Raw counts "
    "of the authors' count matrices (Zenodo 10.5281/zenodo.8215682, CC BY 4.0); genes matched by Ensembl id "
    "and named by symbol; coordinates are array positions times 200 µm; section ids mel<patient>_rep<replicate>. "
    "The melanoma data of MIST (Wang et al. 2022)."),
  "dataset_organism": "homo_sapiens",
}
os.makedirs(args.out, exist_ok=True)
out = f"{args.out}/st_human_melanoma.anndata.zarr"
shutil.rmtree(out, ignore_errors=True)
adata.write_zarr(out)
tot = np.asarray(adata.layers["counts"].sum(1)).ravel()
for s in sections:
  m = adata.obs["section_id"].to_numpy() == s
  print(f"{s}: {m.sum()} spots, median counts {np.median(tot[m]):.0f}", flush=True)
print(f"{adata.n_obs} spots x {adata.n_vars} genes -> {out}")
