# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "scipy", "pandas", "numpy", "pyarrow"]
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

stereoseq_mouse_olfactory_bulb: the Stereo-seq mouse olfactory bulb section used by STAGATE (Chen et
  al. 2022, Cell; "Dataset1_LiuLongQi_MouseOlfactoryBulb"), as re-hosted by the SEDR authors in
  https://github.com/JinmiaoChenLab/SEDR_analyses (data/Stero-seq.tar.gz, data/used_barcodes.txt).
  Input dir holds the extracted Dataset1_LiuLongQi_MouseOlfactoryBulb/ and used_barcodes.txt. The
  archive's RNA_counts.tsv.gz (the matrix STAGATE read) is not integer (values such as 1.5 and
  ratios below the molecule counts), so the counts are rebuilt from Cell_GetExp_gene.txt: one row per
  DNB, gene and cell (segmented cell bins) with its UMI count. Cells are the 19,109 of
  used_barcodes.txt (`Spot_<label>`, the in-tissue cells STAGATE used); cell positions are the
  centres in position.tsv. DNB units are converted to µm (500 nm DNB pitch). The output is a
  SpatialData store with the table and points/transcripts (one point per UMI at its DNB, with the
  cell id; the file only holds DNBs inside segmented cells, so there are no molecules outside cells).
  No labels.

starmap_mouse_visual_cortex: STARmap mouse visual cortex, 1,020 genes (Wang et al. 2018, Science,
  experiment 20180505_BY3_1kgenes), used by STAGATE. The authors' Dropbox link in the STAGATE paper is
  deleted; this uses the re-host in Zenodo 10.5281/zenodo.10698912 (CC BY 4.0, X. M. Zhou):
  STARmap_mouse_visual_cortex.zip, extracted in the input dir (STARmap_mouse_visual_cortex/). Its
  STARmap_20180505_BY3_1k.h5ad (1,207 cells, integer counts, the file STAGATE's tutorial reads) and
  gt/Annotation_STARmap_20180505_BY3_1k.txt (cell types `Annotation`, the same cells, counts and
  positions). Cell types as obs['cell_type'], the annotated layers (L1-L6, CC, HPC; `label`) as
  obs['layer']. Coordinates as in the file (pixels; unit not stated).
"""
import json, os, shutil, sys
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


DNB_UM = 0.5  # µm per DNB (Stereo-seq: 500 nm centre-to-centre)


def stereoseq_mouse_olfactory_bulb():
  d = os.path.join(RAW, "Dataset1_LiuLongQi_MouseOlfactoryBulb")
  used = pd.read_csv(os.path.join(RAW, "used_barcodes.txt"), header=None)[0].astype(str)
  used = used.str.replace("Spot_", "", regex=False).astype(int).values
  m = pd.read_csv(os.path.join(d, "Cell_GetExp_gene.txt"), sep="\t", dtype={"geneID": str})
  m = m[m["label"].isin(used)]
  cells = np.sort(used); genes = np.sort(m["geneID"].unique())
  ci = np.searchsorted(cells, m["label"].values); gi = np.searchsorted(genes, m["geneID"].values)
  counts = sp.coo_matrix((m["UMICount"].values.astype(np.int64), (ci, gi)), shape=(len(cells), len(genes))).tocsr()
  pos = pd.read_csv(os.path.join(d, "position.tsv"), sep="\t").set_index("label").loc[cells]
  obs = pd.DataFrame({"cell_id": cells.astype(str)}, index=cells.astype(str))
  var = pd.DataFrame({"feature_name": genes}, index=genes)
  rep = np.repeat(np.arange(len(m)), m["UMICount"].values)
  tx = pd.DataFrame({"x": (m["x"].values[rep] * DNB_UM).astype(np.float32), "y": (m["y"].values[rep] * DNB_UM).astype(np.float32),
                     "feature_name": pd.Categorical(m["geneID"].values[rep], categories=genes),
                     "cell_id": m["label"].values[rep].astype(str)})
  meta = {
    "dataset_name": "Stereo-seq - Mouse Olfactory Bulb",
    "dataset_url": "https://github.com/JinmiaoChenLab/SEDR_analyses",
    "dataset_reference": "chen2022spatiotemporal",
    "dataset_summary": "Spatiotemporal transcriptomic atlas of mouse organogenesis using DNA nanoball-patterned arrays.",
    "dataset_description": "Coronal section of an adult mouse olfactory bulb profiled by Stereo-seq (Chen et al. 2022, "
      "Cell, doi:10.1016/j.cell.2022.04.003), segmented into cell bins; the section used by STAGATE, as re-hosted "
      "by the SEDR authors (github.com/JinmiaoChenLab/SEDR_analyses; no licence stated). Counts rebuilt from the "
      "per-DNB molecule table of the 19,109 in-tissue cells; molecule positions (one point per UMI) in "
      "points/transcripts; coordinates in µm.",
    "dataset_organism": "Mus musculus",
  }
  return counts, obs, var, pos[["x", "y"]].to_numpy(float) * DNB_UM, "Stereo-seq", meta, tx


def starmap_mouse_visual_cortex():
  d = os.path.join(RAW, "STARmap_mouse_visual_cortex")
  a = ad.read_h5ad(os.path.join(d, "STARmap_20180505_BY3_1k.h5ad"))
  g = pd.read_csv(os.path.join(d, "gt", "Annotation_STARmap_20180505_BY3_1k.txt"), sep="\t", index_col=0).loc[a.obs_names]
  assert (g["Total_counts"].values == np.asarray(a.X.sum(1)).ravel()).all()
  assert np.allclose(g[["X", "Y"]].to_numpy(), np.asarray(a.obsm["spatial"]))
  counts = sp.csr_matrix(a.X)
  obs = pd.DataFrame({"cell_type": g["Annotation"].astype(str).values, "layer": a.obs["label"].astype(str).values},
                     index=a.obs_names.astype(str))
  var = pd.DataFrame({"feature_name": a.var_names.astype(str)}, index=a.var_names.astype(str))
  meta = {
    "dataset_name": "STARmap - Mouse Visual Cortex (1,020 genes)",
    "dataset_url": "https://doi.org/10.5281/zenodo.10698912",
    "dataset_reference": "wang2018three",
    "dataset_summary": "Three-dimensional intact-tissue sequencing of single-cell transcriptional states.",
    "dataset_description": "Mouse primary visual cortex profiled by STARmap with 1,020 genes (Wang et al. 2018, Science, "
      "doi:10.1126/science.aat5691; experiment 20180505_BY3_1kgenes), 1,207 cells; used by STAGATE. Authors' cell "
      "types as cell_type and the annotated layers (L1-L6, corpus callosum, hippocampus) as layer. From the re-host "
      "in Zenodo 10.5281/zenodo.10698912 (CC BY 4.0).",
    "dataset_organism": "Mus musculus",
  }
  return counts, obs, var, np.asarray(a.obsm["spatial"], float)[:, :2], "STARmap", meta


fn = {"slideseqv2_mouse_hippocampus": slideseqv2_mouse_hippocampus,
      "starmap_mouse_visual_cortex": starmap_mouse_visual_cortex,
      "stereoseq_mouse_olfactory_bulb": stereoseq_mouse_olfactory_bulb}[DID]
counts, obs, var, coords, assay, meta, *points = fn()
counts.data = np.rint(counts.data).astype(np.int64); counts.eliminate_zeros()
ro = np.asarray(counts.sum(1)).ravel() > 0; co = np.asarray(counts.sum(0)).ravel() > 0
adata = ad.AnnData(layers={"counts": counts[ro][:, co]}, obs=obs[ro].copy(), var=var[co].copy(), obsm={"spatial": coords[ro]})
adata.obs["assay"] = assay
if "cell_type" in adata.obs: adata.obs["cell_type"] = adata.obs["cell_type"].astype("category")
adata.var_names_make_unique(); adata.obs_names_make_unique()
adata.var["feature_name"] = adata.var_names.astype(str)
adata.uns = {"dataset_id": DID, **meta}
shutil.rmtree(OUT, ignore_errors=True); os.makedirs(os.path.dirname(OUT), exist_ok=True)
if not points:
  adata.write_zarr(OUT)
else:  # SpatialData store: tables/table and points/transcripts (as cosmx_colorectal_transcripts.py)
  tx = points[0]
  tx = tx[tx["cell_id"].isin(set(adata.obs["cell_id"]))].reset_index(drop=True)
  tx["feature_name"] = tx["feature_name"].cat.remove_unused_categories()
  per_cell = tx["cell_id"].value_counts().reindex(adata.obs["cell_id"]).fillna(0).to_numpy()
  assert (per_cell == np.asarray(adata.layers["counts"].sum(1)).ravel()).all(), "molecules do not match the counts"
  os.makedirs(os.path.join(OUT, "tables"))
  adata.write_zarr(os.path.join(OUT, "tables", "table"))
  pdir = os.path.join(OUT, "points", "transcripts"); os.makedirs(os.path.join(pdir, "points.parquet"))
  tx.to_parquet(os.path.join(pdir, "points.parquet", "part.0.parquet"))
  axes = [{"name": a, "type": "space", "unit": "unit"} for a in ["x", "y"]]
  json.dump({"attributes": {
    "encoding-type": "ngff:points", "axes": ["x", "y"],
    "coordinateTransformations": [{"type": "identity", "input": {"name": "xy", "axes": axes}, "output": {"name": "global", "axes": axes}}],
    "spatialdata_attrs": {"instance_key": "cell_id", "feature_key": "feature_name", "version": "0.2"},
  }, "zarr_format": 3, "node_type": "group"}, open(os.path.join(pdir, "zarr.json"), "w"))
  json.dump({"zarr_format": 3, "node_type": "group", "attributes": dict(adata.uns)}, open(os.path.join(OUT, "zarr.json"), "w"), default=str)
  print(f"{len(tx)} molecules")
lib = np.asarray(adata.layers["counts"].sum(1)).ravel()
print(f"{DID}: {adata.n_obs} x {adata.n_vars}, median counts {np.median(lib):.0f}, max value {adata.layers['counts'].max()}")
if "cell_type" in adata.obs: print(adata.obs["cell_type"].value_counts().to_string())
