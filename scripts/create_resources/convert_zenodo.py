# /// script
# requires-python = ">=3.10"
# dependencies = ["anndata", "scipy", "pandas", "numpy"]
# ///
"""Convert Zenodo 12785822 files into common spatial datasets (full sections, all genes), with the
metadata of the matching loaders in openproblems-bio/datasets (scripts/create_resources/zenodo*.sh).

This is the script that made the eight `hackathon/spatial_denoising/zenodo_*.anndata.zarr` uploads
in LaminDB (see docs/dataset_provenance.md); scripts/create_resources/upload_zenodo.sh uploaded them.
It reads from ~/uploads/raw and writes to ~/uploads/out. The inputs are files of
https://zenodo.org/records/12785822 (download with `curl -L -o <name> <url>`, url
https://zenodo.org/records/12785822/files/<name>?download=1):

  Slide-seqV2_stickels2020highly_stickels2021highly_SlideSeqV2_Mouse_Olfactory_bulb_Puck_200127_15_data_whole.h5ad
  Stereo-seq_wang2022high_E14-16h_a_count_normal_stereoseq_data_whole_time_point_7.h5ad
  DBiT-seq_liu2020high_E10_whole_gene_best_data.h5ad
  seqfish.h5ad
  MERFISH_Fang2022Conservation_H18.06.006.MTG.250.expand.rep1_data.h5ad
  slidetag_human_tonsil.tar.gz, slidetag_human_skin_melanoma.tar.gz, slidetag_mouse_embryo.tar.gz
    (extracted in ~/uploads/raw; they unpack to slidetag_human_tonsil/, slidetag_human_skin_melanoma/
    and mouse_embryo/)

    uv run scripts/create_resources/convert_zenodo.py
"""
import os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, scipy.io as sio
RAW = os.path.expanduser("~/uploads/raw"); OUT = os.path.expanduser("~/uploads/out"); os.makedirs(OUT, exist_ok=True)
ZEN = "Zenodo record 10.5281/zenodo.12785822 (CC BY 4.0)"
SLIDETAGS = dict(dataset_url="https://www.nature.com/articles/s41586-023-06837-4",
                 dataset_summary="Slide-tags enables single-nucleus barcoding for multimodal spatial genomics.",
                 dataset_reference="russell2023slide")
D = {
  "zenodo/slideseqv2/mouse_olfactory_bulb_puck": dict(file="Slide-seqV2_stickels2020highly_stickels2021highly_SlideSeqV2_Mouse_Olfactory_bulb_Puck_200127_15_data_whole.h5ad",
    assay="Slide-seqV2", dataset_name="Slide-seqV2 - Mouse Olfactory Bulb Puck", dataset_organism="Mus musculus", dataset_reference="stickels2020highly",
    dataset_url="https://singlecell.broadinstitute.org/single_cell/study/SCP815/sensitive-spatial-genome-wide-expression-profiling-at-cellular-resolution#study-summary",
    dataset_summary="Highly sensitive spatial transcriptomics at near-cellular resolution with Slide-seqV2.",
    dataset_description="Gene expression library of mouse olfactory bulk puck profiled using Slide-seq V2."),
  "zenodo/stereoseq/drosophila_embryo_e7": dict(file="Stereo-seq_wang2022high_E14-16h_a_count_normal_stereoseq_data_whole_time_point_7.h5ad", layer="raw_counts", label="annotation",
    assay="Stereo-seq", dataset_name="Stereo-seq - Drosophila embryo E7", dataset_organism="Drosophila", dataset_reference="wang2022high",
    dataset_url="https://www.sciencedirect.com/science/article/pii/S1534580722002465",
    dataset_summary="Stereo-seq faithfully captures Drosophila spatial transcriptomes with high resolution.",
    dataset_description="Drosophila has long been a successful model organism in multiple biomedical fields. Spatial gene expression patterns are critical for the understanding of complex pathways and interactions, whereas temporal gene expression changes are vital for studying highly dynamic physiological activities. Systematic studies in Drosophila are still impeded by the lack of spatiotemporal transcriptomic information. Here, utilizing spatial enhanced resolution omics-sequencing (Stereo-seq), we dissected the spatiotemporal transcriptomic changes of developing Drosophila with high resolution and sensitivity. (Data from an embryo collected 14-16 h after egg laying)"),
  "zenodo/dbitseq/mouse_e10_whole_body": dict(file="DBiT-seq_liu2020high_E10_whole_gene_best_data.h5ad",
    assay="DBiT-seq", dataset_name="DBiT-seq - Mouse Whole Body (E10)", dataset_organism="Mus musculus", dataset_reference="liu2020high",
    dataset_url="https://www.cell.com/cell/fulltext/S0092-8674(20)31390-8",
    dataset_summary="High-Spatial-Resolution Multi-Omics Sequencing via Deterministic Barcoding in Tissue.",
    dataset_description="Gene expression library of an E10 whole mouse embryo tissue profiled using DBiT-seq."),
  "zenodo/seqfish/mouse_organogenesis": dict(file="seqfish.h5ad", label="celltype_mapped_refined",
    assay="seqFISH", dataset_name="Seqfish - Mouse Organogenesis", dataset_organism="Mus musculus", dataset_reference="lohoff2021integration",
    dataset_url="https://www.nature.com/articles/s41587-021-01006-2",
    dataset_summary="Single-cell spatial expression of mouse organogenesis.",
    dataset_description="Sagittal sections from mouse embryo at the 8-12 ss was profiled by seqFISH."),
  "zenodo/merfish/human_cortex_1": dict(file="MERFISH_Fang2022Conservation_H18.06.006.MTG.250.expand.rep1_data.h5ad", label="cluster_L1",
    assay="MERFISH", dataset_name="MERFISH - Human Cortex 1", dataset_organism="Homo sapiens", dataset_reference="fang2022conservation",
    dataset_url="https://www.science.org/doi/10.1126/science.abm1741",
    dataset_summary="Spatially resolved profiling of human cerebral cortex using multiplexed error-robust fluorescence in situ hybridization (MERFISH).",
    dataset_description="Spatially resolved profiling of human cerebral cortex (middle temopral gyrus) replicate 1 using multiplexed error-robust fluorescence in situ hybridization (MERFISH) (250 gene panel)."),
  "zenodo_slidetags/slidetags/human_tonsil": dict(dir="slidetag_human_tonsil", assay="Slide-tags", dataset_name="Slide-tags - Human Tonsil", dataset_organism="Homo sapiens",
    dataset_description="A human tonsil was profiled by Slide-tags.", **SLIDETAGS),
  "zenodo_slidetags/slidetags/human_skin_melanoma": dict(dir="slidetag_human_skin_melanoma", assay="Slide-tags", dataset_name="Slide-tags - Human Skin Melanoma", dataset_organism="Homo sapiens",
    dataset_description="A metastatic melanoma sample was profiled by Slide-tags.", **SLIDETAGS),
  "zenodo_slidetags/slidetags/mouse_embryo": dict(dir="mouse_embryo", assay="Slide-tags", dataset_name="Slide-tags - Mouse Embryo", dataset_organism="Mus musculus",
    dataset_description="A mouse embryo was profiled by Slide-tags.", **SLIDETAGS),
}
META = ["dataset_name", "dataset_url", "dataset_reference", "dataset_summary", "dataset_description", "dataset_organism"]
for did, s in D.items():
  if "dir" in s:
    d = os.path.join(RAW, s["dir"])
    m = sp.csr_matrix(sio.mmread(f"{d}/matrix.mtx.gz")).T.tocsr()  # cells x genes
    bc = pd.read_csv(f"{d}/barcodes.tsv.gz", header=None)[0].astype(str).values
    feat = pd.read_csv(f"{d}/features.tsv.gz", header=None, sep="\t")
    pos = pd.read_csv(f"{d}/spatial.csv", skiprows=[1]).set_index("NAME")
    keep = np.isin(bc, pos.index)
    counts, bc = m[keep], bc[keep]; pos = pos.loc[bc]
    obs = pd.DataFrame({"cell_type": pos["cell_type"].astype(str).values}, index=bc)
    coords = pos[["Y", "X"]].to_numpy(float)  # as the openproblems zenodo_slidetags loader
    var = pd.DataFrame({"feature_id": feat[0].astype(str).values, "feature_name": feat[1].astype(str).values}, index=feat[1].astype(str).values)
  else:
    a = ad.read_h5ad(os.path.join(RAW, s["file"]))
    x = a.layers[s["layer"]] if s.get("layer") else a.X
    counts = sp.csr_matrix(x); coords = np.asarray(a.obsm["spatial"], float)[:, :2]
    obs = pd.DataFrame(index=a.obs_names.astype(str))
    if s.get("label"): obs["cell_type"] = a.obs[s["label"]].astype(str).values
    var = pd.DataFrame({"feature_name": a.var_names.astype(str)}, index=a.var_names.astype(str))
  counts.data = np.rint(counts.data).astype(np.int64); counts.eliminate_zeros()
  # drop observations and genes without counts
  ro = np.asarray(counts.sum(1)).ravel() > 0; co = np.asarray(counts.sum(0)).ravel() > 0
  adata = ad.AnnData(layers={"counts": counts[ro][:, co]}, obs=obs[ro].copy(), var=var[co].copy(), obsm={"spatial": coords[ro]})
  adata.obs["assay"] = s["assay"]
  adata.var_names_make_unique(); adata.obs_names_make_unique()
  adata.uns = {"dataset_id": did, **{k: s[k] for k in META}}
  adata.uns["dataset_description"] += f" Full section, all genes; from {ZEN}."
  flat = did.replace("/", "_")
  out = f"{OUT}/{flat}.anndata.zarr"
  import shutil; shutil.rmtree(out, ignore_errors=True)
  adata.write_zarr(out)
  print(f"{flat}: {adata.n_obs} x {adata.n_vars}, median counts {np.median(np.asarray(adata.layers['counts'].sum(1)).ravel()):.0f}, labels {'cell_type' in adata.obs}", flush=True)
