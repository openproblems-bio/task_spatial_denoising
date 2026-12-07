"""Test resources: one small, spatially contiguous dataset per spatial transcriptomics assay.

For every assay, this script
  1. downloads a small source dataset (OpenProblems test resources or the Zenodo collection
     used by the `zenodo` spatial loader in openproblems-bio/datasets),
  2. converts it into a common dataset (`layers['counts']`, `obsm['spatial']`, dataset metadata)
     at `resources_test/common/<id>/dataset.anndata.zarr`, cropped to a contiguous patch,
  3. runs `process_dataset`, one control method and one metric, writing
     `resources_test/task_spatial_denoising/<id>/{train,solution,prediction}.anndata.zarr`
     and `score.json`.

Run from the root of the repository with Viash and a Python with anndata, scanpy and
scikit-learn (the components run with the native engine, i.e. without Docker):

    python scripts/create_test_resources/spatial_test_datasets.py [--only merfish_human_cortex ...]

Downloads are cached in `--raw_dir` (default `temp/raw_sources`).
"""

import argparse
import shutil
import subprocess
import urllib.request
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[2]
TASK = "task_spatial_denoising"
ZENODO = "https://zenodo.org/records/12785822/files"
OP_TEST = "https://openproblems-data.s3.amazonaws.com/resources_test/common"

# id -> source and subsampling parameters. n_obs: size of the contiguous crop (None: keep all).
# n_vars: keep the genes with the most counts (None: keep all, e.g. for targeted panels).
DATASETS = {
  "visium_mouse_brain_coronal": dict(
    assay="Visium", organism="Mus musculus", file="mouse_brain_coronal/dataset.h5ad", source="op_test",
    layer="counts", n_obs=None, n_vars=None,
    name="10X Visium - Mouse Brain Coronal (test subset)",
    url="https://www.10xgenomics.com/datasets/mouse-brain-coronal-section-1-ffpe-2-standard",
    reference="10x2022brain",
  ),
  "xenium_mouse_brain": dict(
    assay="Xenium", organism="Mus musculus", file="2023_10x_mouse_brain_xenium_rep1/dataset.zarr",
    source="op_test_spatialdata", layer="X", n_obs=None, n_vars=None,
    name="Xenium - Mouse Brain rep1 (test subset)",
    url="https://www.10xgenomics.com/datasets/fresh-frozen-mouse-brain-replicates-1-standard",
    reference="10x2023xenium",
  ),
  "merfish_human_cortex": dict(
    assay="MERFISH", organism="Homo sapiens",
    file="MERFISH_Fang2022Conservation_H18.06.006.MTG.250.expand.rep1_data.h5ad", source="zenodo",
    layer="X", n_obs=1500, n_vars=None,
    name="MERFISH - Human Cortex 1 (test subset)",
    url="https://www.science.org/doi/10.1126/science.abm1741", reference="fang2022conservation",
  ),
  "seqfish_mouse_embryo": dict(
    assay="seqFISH", organism="Mus musculus", file="seqfish.h5ad", source="zenodo",
    layer="X", n_obs=1500, n_vars=None,
    name="seqFISH - Mouse Embryo (test subset)",
    url="https://www.nature.com/articles/s41587-021-01006-2", reference="lohoff2022integration",
  ),
  "starmap_mouse_cortex": dict(
    assay="STARmap", organism="Mus musculus", file="STARmap_Wang2018three_data_2D_zstep10_0_data.h5ad",
    source="zenodo", layer="X", n_obs=1500, n_vars=None,
    name="STARmap - Mouse Visual Cortex (test subset)",
    url="https://www.science.org/doi/10.1126/science.aat5691", reference="wang2018three",
  ),
  "slideseqv2_mouse_olfactory_bulb": dict(
    assay="Slide-seqV2", organism="Mus musculus",
    file="Slide-seqV2_stickels2020highly_stickels2021highly_SlideSeqV2_Mouse_Olfactory_bulb_Puck_200127_15_data_whole.h5ad",
    source="zenodo", layer="X", n_obs=1500, n_vars=1000,
    name="Slide-seqV2 - Mouse Olfactory Bulb (test subset)",
    url="https://www.nature.com/articles/s41587-020-0739-1", reference="stickels2020highly",
  ),
  "stereoseq_drosophila_embryo": dict(
    assay="Stereo-seq", organism="Drosophila melanogaster",
    file="Stereo-seq_wang2022high_E14-16h_a_count_normal_stereoseq_data_whole_time_point_7.h5ad",
    source="zenodo", layer="raw_counts", n_obs=None, n_vars=1000,
    name="Stereo-seq - Drosophila Embryo E14-16h (test subset)",
    url="https://doi.org/10.1016/j.devcel.2022.04.006", reference="wang2022high",
  ),
  "dbitseq_mouse_embryo": dict(
    assay="DBiT-seq", organism="Mus musculus", file="DBiT-seq_liu2020high_E10_whole_gene_best_data.h5ad",
    source="zenodo", layer="X", n_obs=None, n_vars=1000,
    name="DBiT-seq - Mouse Whole Body E10 (test subset)",
    url="https://www.cell.com/cell/fulltext/S0092-8674(20)31390-8", reference="liu2020high",
  ),
}


def download(url, dest):
  dest.parent.mkdir(parents=True, exist_ok=True)
  if not dest.exists():
    print(f"   downloading {url}", flush=True)
    urllib.request.urlretrieve(url, dest)


def fetch_spatialdata_table(file, dest):
  """Download only the `tables/table` group of a public SpatialData zarr in the OP test bucket."""
  import re

  prefix = f"resources_test/common/{file}/tables/"
  listing = urllib.request.urlopen(
    f"https://openproblems-data.s3.amazonaws.com/?list-type=2&prefix={prefix}"
  ).read().decode()
  for key in re.findall(r"<Key>([^<]+)</Key>", listing):
    download(f"https://openproblems-data.s3.amazonaws.com/{key}", dest / key[len(f"resources_test/common/{file}/"):])


def load_source(spec, raw_dir):
  if spec["source"] == "zenodo":
    path = raw_dir / spec["file"]
    download(f"{ZENODO}/{spec['file']}?download=1", path)
    return ad.read_h5ad(path)
  if spec["source"] == "op_test":
    path = raw_dir / spec["file"]
    download(f"{OP_TEST}/{spec['file']}", path)
    return ad.read_h5ad(path)
  if spec["source"] == "op_test_spatialdata":
    path = raw_dir / spec["file"]
    fetch_spatialdata_table(spec["file"], path)
    return ad.read_zarr(path / "tables" / "table")
  raise ValueError(spec["source"])


def spatial_crop(coords, n_obs, seed=0):
  if n_obs is None or n_obs >= coords.shape[0]:
    return np.arange(coords.shape[0])
  rng = np.random.RandomState(seed)
  centroid = np.median(coords, axis=0)
  d = np.linalg.norm(coords - centroid, axis=1)
  centre = coords[rng.choice(np.where(d <= np.quantile(d, 0.5))[0])]
  dist = np.linalg.norm(coords - centre, axis=1)
  return np.sort(np.argpartition(dist, n_obs - 1)[:n_obs])


def make_common_dataset(dataset_id, spec, raw_dir):
  adata = load_source(spec, raw_dir)
  counts = adata.X if spec["layer"] == "X" else adata.layers[spec["layer"]]
  counts = sp.csr_matrix(counts)
  if not np.allclose(counts.data, np.round(counts.data)):
    raise ValueError(f"{dataset_id}: '{spec['layer']}' does not contain integer counts")
  counts.data = np.rint(counts.data).astype(np.int64)
  coords = np.asarray(adata.obsm["spatial"], dtype=float)[:, :2]

  idx = spatial_crop(coords, spec["n_obs"])
  counts, coords = counts[idx], coords[idx]
  obs_names = adata.obs_names[idx].astype(str)
  var_names = adata.var_names.astype(str)

  if spec["n_vars"] is not None and counts.shape[1] > spec["n_vars"]:
    top = np.sort(np.argsort(-np.asarray(counts.sum(axis=0)).ravel())[: spec["n_vars"]])
    counts, var_names = counts[:, top], var_names[top]

  out = ad.AnnData(
    layers={"counts": counts},
    obs={"assay": np.repeat(spec["assay"], counts.shape[0])},
    obsm={"spatial": coords},
    uns={
      "dataset_id": dataset_id,
      "dataset_name": spec["name"],
      "dataset_url": spec["url"],
      "dataset_reference": spec["reference"],
      "dataset_summary": f"Small, spatially contiguous {spec['assay']} test subset.",
      "dataset_description": (
        f"A spatially contiguous crop of {counts.shape[0]} observations and {counts.shape[1]} genes of a "
        f"{spec['assay']} dataset, for testing the spatial denoising task."
      ),
      "dataset_organism": spec["organism"],
    },
  )
  out.obs_names = obs_names
  out.var_names = var_names
  out.var_names_make_unique()
  out.var["feature_name"] = out.var_names
  return out


def viash_run(component, **args):
  # add a native engine on the fly, so the components run in the current Python environment
  cmd = [
    "viash", "run", f"src/{component}/config.vsh.yaml",
    "-c", '.engines += {type: "native"}', "--engine", "native", "--",
  ]
  for name, value in args.items():
    cmd += [f"--{name}", str(value)]
  subprocess.run(cmd, cwd=REPO_ROOT, check=True)


def main():
  parser = argparse.ArgumentParser()
  parser.add_argument("--only", nargs="*", default=None, help="Dataset ids to (re)create.")
  parser.add_argument("--raw_dir", default=str(REPO_ROOT / "temp" / "raw_sources"))
  args = parser.parse_args()
  raw_dir = Path(args.raw_dir)

  for dataset_id, spec in DATASETS.items():
    if args.only and dataset_id not in args.only:
      continue
    print(f"\n>> {dataset_id} ({spec['assay']})", flush=True)
    common_dir = REPO_ROOT / "resources_test" / "common" / dataset_id
    task_dir = REPO_ROOT / "resources_test" / TASK / dataset_id
    common_dir.mkdir(parents=True, exist_ok=True)
    task_dir.mkdir(parents=True, exist_ok=True)

    adata = make_common_dataset(dataset_id, spec, raw_dir)
    lib = np.asarray(adata.layers["counts"].sum(axis=1)).ravel()
    print(f"   {adata.n_obs} obs x {adata.n_vars} genes, median counts/obs {np.median(lib):.0f}", flush=True)
    # clear previous outputs of this script, so the zarr stores are rewritten from scratch
    for path in [common_dir / "dataset.anndata.zarr"] + [
      task_dir / f for f in ["train.anndata.zarr", "solution.anndata.zarr", "prediction.anndata.zarr"]
    ]:
      if path.exists():
        shutil.rmtree(path)
    adata.write_zarr(common_dir / "dataset.anndata.zarr")

    viash_run(
      "data_processors/process_dataset",
      input=common_dir / "dataset.anndata.zarr",
      seed=123,
      output_train=task_dir / "train.anndata.zarr",
      output_solution=task_dir / "solution.anndata.zarr",
    )
    viash_run(
      "control_methods/no_denoising",
      input_train=task_dir / "train.anndata.zarr",
      input_solution=task_dir / "solution.anndata.zarr",
      output=task_dir / "prediction.anndata.zarr",
    )
    viash_run(
      "metrics/mcv",
      input_solution=task_dir / "solution.anndata.zarr",
      input_prediction=task_dir / "prediction.anndata.zarr",
      output=task_dir / "score.json",
    )


if __name__ == "__main__":
  main()
