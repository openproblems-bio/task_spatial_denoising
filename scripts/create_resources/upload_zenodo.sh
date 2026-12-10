#!/bin/bash
# Upload the eight datasets made by scripts/create_resources/convert_zenodo.py to LaminDB, under
# hackathon/spatial_denoising/, with scripts/upload_dataset.py (checks, then stores). Needs write
# access to openproblems-bio/openproblems-staging (`lamin login`).
#
# This is the script used on 2026-12-09 (it ran from a checkout of this repository). The DBiT-seq
# line was run by hand before it; it is written here with the description stored in LaminDB.
set -e
cd "$(git rev-parse --show-toplevel)"
uvx -q --from lamindb==2.12.2 lamin connect openproblems-bio/openproblems-staging >/dev/null 2>&1
Z="from Zenodo 10.5281/zenodo.12785822 (CC BY 4.0)"
up() { uv run -q scripts/upload_dataset.py --input ~/uploads/out/$1.anndata.zarr --key hackathon/spatial_denoising/$1.anndata.zarr --max_obs 50000 --description "$2" 2>&1 | grep "Stored as\|Not stored\|Error" | sed "s/^/$1: /"; }
up zenodo_dbitseq_mouse_e10_whole_body "DBiT-seq - Mouse Whole Body (E10), full section (936 spots, 22,502 genes); Liu et al. 2020, $Z"
up zenodo_slideseqv2_mouse_olfactory_bulb_puck "Slide-seqV2 - Mouse Olfactory Bulb Puck, full puck (21,724 beads, 21,220 genes); Stickels et al. 2021, $Z"
up zenodo_stereoseq_drosophila_embryo_e7 "Stereo-seq - Drosophila embryo E14-16h, time point 7, full section (1,039 bins, 10,709 genes, raw counts); Wang et al. 2022, $Z"
up zenodo_seqfish_mouse_organogenesis "seqFISH - Mouse Organogenesis, full dataset (19,416 cells, 351 genes); Lohoff et al. 2021, $Z"
up zenodo_merfish_human_cortex_1 "MERFISH - Human Cortex 1, MTG replicate 1, 250-gene panel, full section (9,648 cells); Fang et al. 2022, $Z"
up zenodo_slidetags_slidetags_human_tonsil "Slide-tags - Human Tonsil, all nuclei with a position (5,778 nuclei, 31,020 genes); Russell et al. 2024, $Z"
up zenodo_slidetags_slidetags_human_skin_melanoma "Slide-tags - Human Skin Melanoma, all nuclei with a position (4,804 nuclei, 29,625 genes); Russell et al. 2024, $Z"
up zenodo_slidetags_slidetags_mouse_embryo "Slide-tags - Mouse Embryo, all nuclei with a position (4,623 nuclei, 25,351 genes); Russell et al. 2024, $Z"
