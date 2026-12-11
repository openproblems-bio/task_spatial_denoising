#!/bin/bash
# Upload the datasets of the MIST and DenoIST papers made by scripts/create_resources/tenx_visium_mist.py
# and st_mouse_alzheimer.py
# (and the other converters named in docs/dataset_provenance.md) to LaminDB, under
# hackathon/spatial_denoising/, with scripts/upload_dataset.py (checks, then stores). Needs write
# access to openproblems-bio/openproblems-staging (`lamin login`). Inputs are in $OUT
# (default ~/a2data/mist_denoist/out). Pass dataset ids to upload only those.
cd "$(git rev-parse --show-toplevel)"
OUT=${OUT:-$HOME/a2data/mist_denoist/out}
uvx -q --from lamindb==2.12.2 lamin connect openproblems-bio/openproblems-staging >/dev/null 2>&1
T="10x Genomics example dataset (CC BY 4.0), used by MIST (Wang et al. 2022)"
up() {
  if [ -n "$ONLY" ] && ! [[ " $ONLY " == *" $1 "* ]]; then return; fi
  uv run -q scripts/upload_dataset.py --input $OUT/$1.$3 --key hackathon/spatial_denoising/$1.$3 --max_obs ${4:-8000} --description "$2" 2>&1 \
    | grep "Stored as\|Not stored\|Error" | sed "s/^/$1: /"
}
ONLY="$*"
up visium_human_breast_cancer_block_a "10X Visium - Human Breast Cancer Block A, sections 1 and 2 (7,785 spots, section_id); $T" anndata.zarr
up visium_human_prostate_acinar_carcinoma "10X Visium - Human Prostate Cancer, Acinar Cell Carcinoma, FFPE (3,043 spots); $T" anndata.zarr
up visium_human_prostate_adenocarcinoma "10X Visium - Human Prostate Cancer, Adenocarcinoma with Invasive Carcinoma, FFPE (4,371 spots); $T" anndata.zarr
up visium_human_breast_idc_cd3 "10X Visium - Human Invasive Ductal Carcinoma, CD3 IF (4,727 spots); $T" anndata.zarr
up visium_human_ovarian_cancer "10X Visium - Human Ovarian Cancer, whole transcriptome (3,493 spots); $T" anndata.zarr
up visium_human_glioblastoma "10X Visium - Human Glioblastoma, whole transcriptome (3,468 spots); $T" anndata.zarr
up visium_human_colorectal_cancer_wta "10X Visium - Human Colorectal Cancer, whole transcriptome (3,138 spots); $T" anndata.zarr
up st_mouse_brain_alzheimer "Spatial Transcriptomics - Mouse Brain, wild type B06_E1 and App NL-G-F N06_D2 at 12 months (1,916 spots, section_id); Chen et al. 2020, GEO GSE152506; used by MIST (Wang et al. 2022)" anndata.zarr
