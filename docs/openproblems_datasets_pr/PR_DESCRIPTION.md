# Draft pull request for openproblems-bio/datasets

## Title

spatial: datasets used by task_spatial_denoising (launch entries, audits, loader proposals)

## Body

### Purpose

[task_spatial_denoising](https://github.com/openproblems-bio/task_spatial_denoising) benchmarks
denoising of spatial transcriptomics counts on about 70 datasets (about 110 sections). Its full runs currently read most
of them from hackathon copies in `openproblems-bio/openproblems-staging` (`hackathon/spatial_denoising/`,
`hackathon/spatial_perturbation/`, `hackathon/multimodal_niche_detection/`). These copies were made by
scripts outside this repository, without audit files. Some were made by processing that is not
public. This PR starts moving those datasets into the common datasets, so that the task can read
`spatial/<id>/dataset.spatialdata.zarr` instead, with the provenance and licence records of this
repository.

The provenance of every dataset of the task (sources, licences, scripts, LaminDB uids) is in
`docs/dataset_provenance.md` of task_spatial_denoising.

### Already covered here (no change)

- Loaded: `tenx_xenium/xenium/mouse_brain_rep{1,2,3}`, `tenx_visium/visium/human_breast_cancer_2`,
  `zenodo/dbitseq/mouse_e10_whole_body`, `zenodo_slidetags/slidetags/human_cortex`,
  `tenx_visium/visium/mouse_brain_coronal`. The task already reads the first four by uid, and the
  hosted test datasets `mouse_brain_coronal`, `mouse_brain_xenium`, `vannan2025_lung_xenium` and
  `slidetags_human_cortex` come from `scripts/create_test_resources/` here.
- Defined, not yet loaded. These only need a launch: `zenodo/slideseqv2/mouse_olfactory_bulb_puck`,
  `zenodo/slideseqv2/mouse_hippocampus_puck`, `zenodo/stereoseq/drosophila_embryo_e7`,
  `zenodo/seqfish/mouse_organogenesis_z2`, `_z5`, `zenodo/merfish/human_cortex_1`,
  `zenodo_slidetags/slidetags/{human_tonsil,human_skin_melanoma,mouse_embryo}`, and the
  `allen_brain_cell_atlas/merfish/*` sections (first run of that loader).

### Added in this PR (proposed)

New launch entries for existing loaders:

- `tenx_visium.py`: the 10x Visium datasets of MIST (Wang et al. 2022) not yet here:
  `V1_Breast_Cancer_Block_A_Section_{1,2}`, `Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma`,
  `Visium_FFPE_Human_Prostate_Cancer`, `V1_Human_Invasive_Ductal_Carcinoma` (IF),
  `Parent_Visium_Human_OvarianCancer` (IF), `Parent_Visium_Human_Glioblastoma`,
  `Parent_Visium_Human_ColorectalCancer`. Also the two STAGATE mouse brain sections
  `V1_Adult_Mouse_Brain_Coronal_Section_1` and `V1_Mouse_Brain_Sagittal_Posterior`. All 10x example
  data, CC BY 4.0.
- `tenx_xenium.py`: `Xenium_FFPE_Human_Breast_Cancer_Rep1` (Janesick et al. 2023, with the paper's
  cell types), `Xenium_V1_humanLung_Cancer_FFPE` (XOA 2.0, multimodal segmentation),
  `Xenium_V1_FF_Mouse_Brain_Coronal` (resolVI's section), `Xenium_V1_Human_Kidney_FFPE_Protein` (XOA 4.0),
  `Xenium_Prime_Ovarian_Cancer_FFPE` (Prime 5K). All 10x example data, CC BY 4.0.
- A launch script for `load_vannan2025_xenium` with four more samples of GSE250346: VUHD069, VUHD095,
  VUILD91MA, VUILD102MA. Their audits are based on `human_lung_vuhd116a.yaml`.

One audit file per new entry, following `.claude/agents/dataset-auditor.md`.

### Not in this PR, for discussion

Sources that no loader here reads. Notes on what a loader needs are in the task's
`docs/openproblems_datasets_pr/loaders/`:

- CosMx SMI: Crowell et al. 2025 colorectal cancer (Zenodo 15574384 and related, CC BY 4.0), Bruker
  CosMx human liver (no licence stated).
- Spatial Transcriptomics (100 µm ST arrays): Chen et al. 2020 mouse brain (GEO GSE152506, no licence
  stated), Thrane et al. 2018 melanoma (Zenodo 8215682, CC BY 4.0).
- spatialLIBD DLPFC (12 sections, with the manual layers): loose Space Ranger files plus HumanPilot
  positions. A `tenx_visium` option or a new loader.
- Stereo-seq cell bins (mouse olfactory bulb, Chen et al. 2022) and STARmap (Wang et al. 2018, re-hosted
  in Zenodo 10698912 with integer counts).
- Xenium renal cell carcinoma of the Proseg paper (figshare 29886158): only matrix, cells and
  transcripts CSVs, no `experiment.xenium`, no licence.
- SPAC-seq Visium HD, the Stereo-seq mouse embryo of the trajectory task (provenance unknown), and the
  SpaMosaic / Greenwald stores of the multimodal niche detection task (their builders are not public;
  those loaders should come from that team).

Not intended for this repository: the STpuppeteer simulations the task uses for a simulated-truth
board, and the task's own crops (the task crops the common datasets itself).

### Licence caveats

- CC BY 4.0 from the source page: every 10x Genomics example dataset above, Crowell et al. (Zenodo),
  Thrane et al. (Zenodo), SpaMosaic (Zenodo), Greenwald et al. (Zenodo), and the Zhuang lab MERFISH
  atlas.
- CC0: MERFISH human cortex (Fang et al., Dryad).
- No licence stated: GEO GSE250346 (Vannan et al.; the existing audit has `NOASSERTION`), GEO GSE152506,
  figshare 29886158 (renal cancer), Bruker CosMx liver, SPAC-seq portal, the SEDR_analyses copy of the
  Stereo-seq olfactory bulb, spatialLIBD count matrices (not checked), STARmap originals (CC BY 4.0
  only on a third-party re-host), and the original data of the Zenodo 12785822 Stereo-seq, DBiT-seq and
  seqFISH files.
- Single Cell Portal terms of service: the Slide-seqV2 and Slide-tags originals. Zenodo 12785822
  re-hosts them under CC BY 4.0, which is the re-host's licence.

The task includes publicly downloadable datasets without a stated licence (no login or form). It is
up to the maintainers whether such datasets belong in the common datasets with
`dataset_license: NOASSERTION`, as `vannan2025/xenium/human_lung_vuhd116a` already does.

### Testing

To do before review (nothing has been run in this repository yet):

- `uv run scripts/create_resources/tenx_visium.py --ids <new ids> --dry-run`, the same for
  `tenx_xenium.py` and the Vannan launch script.
- `pytest scripts/create_resources` (audit files, launch entries, spatial dataset tables).
- A local run of `tenx_visium` and `tenx_xenium` on one new entry each (the XOA 2.0, 3.0 Prime and 4.0
  protein outputs are the new cases for `tenx_xenium`).
- On the task side: crop the new stores with `scripts/create_test_resources/crop_datasets.py` and run
  `scripts/run_benchmark/run_test_local.sh` on them.

All input URLs of the new `tenx_visium` and `tenx_xenium` entries answered HTTP 200 on 2026-12-11.

### Open questions

1. `tenx_visium` refuses labels. The task used Space Ranger graph-based clusters for the MIST datasets.
   Should the loader keep them as an algorithmic annotation column (they are in `analysis.tar.gz`)?
2. `tenx_xenium` with XOA 4.0 protein (kidney): does the loader keep or drop the protein channels? And
   which ovarian output is primary: `Xenium_Prime_Ovarian_Cancer_FFPE` or the Xenium Ranger re-run
   `..._XRrun`?
3. The paper's cell types of the Xenium breast cancer section are in an xlsx. Host a CSV, or let
   `--input_annotations` read xlsx?
4. Which ABC MERFISH coverslip holds the sections C57BL6J-2.036, 2.039 and 2.041 that the
   hackathon copy used? Is a coronal entry for them wanted?
5. Ids for the new entries: descriptive (`human_glioblastoma`) or numbered as the existing ones
   (`human_breast_cancer_3`)?
6. Datasets without a stated licence: in or out?
7. CosMx: which EFO term (`EFO:0022994` "CosMx" or `EFO:0920059` "CosMx SMI")?
