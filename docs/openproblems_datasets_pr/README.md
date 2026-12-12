# Material for a pull request on openproblems-bio/datasets

This folder is preparation for a pull request on
[openproblems-bio/datasets](https://github.com/openproblems-bio/datasets), the repository with the
OpenProblems dataset loaders (`src/loaders/spatial/*`), their launch scripts
(`scripts/create_resources/*.py`) and the audit files of every dataset
(`scripts/create_resources/audits/<source>/<assay>/<name>.yaml`). Its purpose: let the full runs of
task_spatial_denoising read their datasets from the common OpenProblems datasets
(`spatial/<id>/dataset.spatialdata.zarr` in LaminDB) instead of the hackathon copies under
`hackathon/...` that `scripts/create_test_resources/crop_datasets.yaml` points to now.

Nothing here has been run in openproblems-bio/datasets. These are drafts.

## How to use it

1. Open the pull request by hand on openproblems-bio/datasets, from a branch of your own. Nothing
   here was pushed or posted.
2. Use [`PR_DESCRIPTION.md`](PR_DESCRIPTION.md) as the title and body.
3. For each source group, [`loaders/`](loaders/) has draft `DATASETS` entries for the launch script,
   a draft audit file, or (where no loader can read the source) what a new loader would need. Before
   committing an audit file, the `evidence` quotes must be copied word for word from the pages (the
   repository's rule: "a claim without a quote and a URL is not a claim"). The drafts mark every quote
   that was not copied from a page with `TODO`. That repository's dataset-auditor brief is
   `.claude/agents/dataset-auditor.md`.
4. Check each entry with `uv run scripts/create_resources/<script>.py --ids <id> --dry-run` and
   `pytest scripts/create_resources` (audit and launch-entry tests) there.
5. Once a dataset is in LaminDB as `spatial/<id>/dataset.spatialdata.zarr`, change its `uid` in
   `scripts/create_test_resources/crop_datasets.yaml` here. The crops will not be identical to the
   current ones: the OpenProblems loaders filter genes and spots differently (for example
   `gene_filter_min_spots`), and they keep whole sections.

Order of work, easiest first: (a) datasets whose launch entry already exists but has not been loaded
yet (the `zenodo` and `zenodo_slidetags` entries, the Allen Brain Cell Atlas MERFISH sections):
only a launch is needed; (b) new entries for existing loaders (`tenx_visium`, `tenx_xenium`,
`load_vannan2025_xenium`); (c) new loaders; (d) not for this repository.

## Groups

| File | Datasets | Proposal |
|---|---|---|
| [`loaders/zenodo_slidetags_already_defined.md`](loaders/zenodo_slidetags_already_defined.md) | Zenodo 12785822 datasets, Slide-tags, `slideseqv2_mouse_hippocampus` | existing entries; launch them |
| [`loaders/tenx_visium_mist.md`](loaders/tenx_visium_mist.md) | 7 MIST Visium datasets (8 capture areas) | new entries for `tenx_visium` |
| [`loaders/stagate.md`](loaders/stagate.md) | DLPFC, Visium mouse brain x2, Slide-seqV2 hippocampus, Stereo-seq olfactory bulb, STARmap | `tenx_visium` entries; DLPFC, Stereo-seq cell bins and STARmap need new loaders or loader options |
| [`loaders/xenium_sections.md`](loaders/xenium_sections.md) | Xenium breast, lung cancer, mouse brain coronal, kidney (protein), lung fibrosis (4), renal cancer (4), mouse brain rep1-3 | `tenx_xenium` and `load_vannan2025_xenium` entries; renal cancer (figshare) needs a check of its files |
| [`loaders/xenium_ovarian.md`](loaders/xenium_ovarian.md) | Xenium Prime 5K ovarian cancer | `tenx_xenium` entry |
| [`loaders/cosmx.md`](loaders/cosmx.md) | CosMx colorectal cancer (Crowell et al.), CosMx human liver (Bruker) | new loader |
| [`loaders/st_mist.md`](loaders/st_mist.md) | ST mouse Alzheimer (GSE152506), ST human melanoma (Thrane et al.) | new loader |
| [`loaders/merfish_whole_brain.md`](loaders/merfish_whole_brain.md) | `merfish_mouse_brain`, `whole_brain_atlas_test` | existing `allen_brain_cell_atlas_merfish` (not run yet) |
| [`loaders/visiumhd_spac_seq.md`](loaders/visiumhd_spac_seq.md) | SPAC-seq Visium HD mouse lung | new loader; licence unclear |
| [`loaders/stereoseq_mouse_embryo.md`](loaders/stereoseq_mouse_embryo.md) | Stereo-seq mouse embryo | provenance unknown; a MOSTA loader instead |
| [`loaders/spamosaic_greenwald.md`](loaders/spamosaic_greenwald.md) | SpaMosaic tonsil and lymph node (6), Greenwald glioblastoma (5) | new loaders, for the multimodal niche detection team |
| [`loaders/stpuppeteer.md`](loaders/stpuppeteer.md) | 15 STpuppeteer simulations | task-specific; not for this repository |

## Datasets

Every dataset of `scripts/create_test_resources/crop_datasets.yaml` and the six hosted test datasets
(`_viash.yaml` `info.test_resources`, `scripts/run_benchmark/run_test_local.sh`). Sources and
licences are from [`../dataset_provenance.md`](../dataset_provenance.md). The column "In
openproblems-bio/datasets" was checked on 2026-12-11: "loaded" means that
`spatial/<id>/dataset.spatialdata.zarr` exists in `openproblems-bio/openproblems-staging`; "defined"
means that a launch entry exists but the dataset has not been loaded. Licence: "CC BY 4.0" or "CC0"
only where the source page states it; otherwise "unclear, check", with what is known.

Key prefixes: `hd/sd/` = `hackathon/spatial_denoising/`, `hd/sp/` = `hackathon/spatial_perturbation/`,
`hd/mnd/` = `hackathon/multimodal_niche_detection/`. Scripts are in `scripts/create_resources/` of
this repository unless marked otherwise.

### Hosted test datasets

| Dataset id | Assay | Source | Licence | In openproblems-bio/datasets? | Processing script | LaminDB | Proposed loader |
|---|---|---|---|---|---|---|---|
| `mouse_brain_coronal` | Visium CytAssist 6.5 mm (FFPE) | 10x Genomics, Mouse Brain Coronal Section 1 (FFPE) | CC BY 4.0 | yes: test resource made by its `scripts/create_test_resources/mouse_brain_coronal.py`; full dataset loaded (`tenx_visium/visium/mouse_brain_coronal`, `ZTmZRY3InKlNWlak0000`) | theirs | collection `CawWOnTX7XllxCDD0002` | nothing to do |
| `mouse_brain_xenium` | Xenium (248 genes) | 10x Genomics, Fresh Frozen Mouse Brain Replicate 1 | CC BY 4.0 | yes: test resource (`mouse_brain_xenium.py`); full dataset loaded (`tenx_xenium/xenium/mouse_brain_rep1`) | theirs | collection `jdP9ZI04jewyArwg0001` | nothing to do |
| `vannan2025_lung_xenium` | Xenium (343 genes) | Vannan et al. 2025, 10.1038/s41588-025-02080-x; GEO GSE250346 (VUHD116A) | unclear, check (audit says NOASSERTION) | yes: test resource (`vannan2025_lung_xenium.py`); audit `vannan2025/xenium/human_lung_vuhd116a`; full dataset not loaded | theirs | collection `b29q5M9pLoKdACrV0001` | nothing to do |
| `slidetags_human_cortex` | Slide-tags | Russell et al. 2024, 10.1038/s41586-023-06837-4; Zenodo 12785822 (SCP2167) | unclear, check (Single Cell Portal terms; Zenodo re-host CC BY 4.0) | yes: test resource; full dataset loaded (`zenodo_slidetags/slidetags/human_cortex`, `R0hJ3MobvAqvmD3T0000`) | theirs | collection `HSBpwpjgOudom6lY0000` | nothing to do |
| `whole_brain_atlas_test` | MERFISH (128 of 1,120 genes) | Zhang et al. 2023, 10.1038/s41586-023-06808-9; section C57BL6J-2.039 | CC BY 4.0 (Brain Image Library record) | no (the `allen_brain_cell_atlas_merfish` loader is defined, not run) | spatial perturbation team, `docs/provenance/lamin_transforms/qvD5Wd8ZGhf00000_prepare_and_upload_lamin.py` (reads a non-public SCOPE h5ad) | `JXXl6AKBD6hBfyaS0000`, `hd/sp/whole_brain_atlas_test.anndata.zarr` | a test resource cropped from an ABC MERFISH load ([merfish_whole_brain.md](loaders/merfish_whole_brain.md)) |
| `spatialsimbench_mobnew` | Visium as labelled (278 spots, 182 genes) | SpatialSimBench, Liang et al. 2025, 10.1186/s13059-025-03505-w; figshare 10.6084/m9.figshare.26054188 (`MOBNEW.rds`) | unclear, check (none stated; original study not recorded) | no | task_spatial_simulators `scripts/create_datasets/test_resources.sh` | none (S3 `s3://openproblems-data/resources_test/task_spatial_simulators/spatialsimbench_mobnew/`) | not for this PR (a test resource of task_spatial_simulators) |

### Cropped datasets

| Dataset id | Assay | Source | Licence | In openproblems-bio/datasets? | Processing script | LaminDB uid, key | Proposed loader |
|---|---|---|---|---|---|---|---|
| `slideseqv2_mouse_olfactory_bulb` | Slide-seqV2 | Stickels et al. 2021, 10.1038/s41587-020-0739-1; SCP815; Zenodo 12785822 | unclear, check (Single Cell Portal terms; Zenodo re-host CC BY 4.0) | defined (`zenodo/slideseqv2/mouse_olfactory_bulb_puck`), not loaded | `convert_zenodo.py` | `W7gJNq8YeWkc8hAE0000`, `hd/sd/zenodo_slideseqv2_mouse_olfactory_bulb_puck.anndata.zarr` | existing `zenodo`: launch |
| `stereoseq_drosophila_embryo` | Stereo-seq (bin20) | Wang et al. 2022, 10.1016/j.devcel.2022.04.006; Zenodo 12785822 | unclear, check (original not stated) | defined (`zenodo/stereoseq/drosophila_embryo_e7`), not loaded | `convert_zenodo.py` | `cD8Oagunfi3HUOfG0000`, `hd/sd/zenodo_stereoseq_drosophila_embryo_e7.anndata.zarr` | existing `zenodo`: launch |
| `dbitseq_mouse_embryo` | DBiT-seq | Liu et al. 2020, 10.1016/j.cell.2020.10.026; GSM4096262; Zenodo 12785822 | unclear, check (original not stated) | loaded (`zenodo/dbitseq/mouse_e10_whole_body`, `rsLuBXboIovK1ujY0000`) | `convert_zenodo.py` | `MsLyKSOTuWJ9vMGl0000`, `hd/sd/zenodo_dbitseq_mouse_e10_whole_body.anndata.zarr` | existing: switch the uid now |
| `seqfish_mouse_organogenesis` | seqFISH | Lohoff et al. 2022, 10.1038/s41587-021-01006-2; figshare 10.6084/m9.figshare.13604189; Zenodo 12785822 | unclear, check (original not stated) | defined (`zenodo/seqfish/mouse_organogenesis_z2`, `_z5`), not loaded | `convert_zenodo.py` (both planes in one dataset; see provenance section 5) | `omwzVlPP1bNn6ko00000`, `hd/sd/zenodo_seqfish_mouse_organogenesis.anndata.zarr` | existing `zenodo`: launch; the task then uses one plane per dataset |
| `merfish_human_cortex` | MERFISH (250 genes) | Fang et al. 2022, 10.1126/science.abm1741; Dryad 10.5061/dryad.x3ffbg7mw; Zenodo 12785822 | CC0 (Dryad) | defined (`zenodo/merfish/human_cortex_1`), not loaded | `convert_zenodo.py` | `c5VLdPK7geTkuIRl0000`, `hd/sd/zenodo_merfish_human_cortex_1.anndata.zarr` | existing `zenodo`: launch |
| `slidetags_human_tonsil` | Slide-tags | Russell et al. 2024; SCP2169; Zenodo 12785822 | unclear, check (Single Cell Portal terms) | defined (`zenodo_slidetags/slidetags/human_tonsil`), not loaded | `convert_zenodo.py` | `WPQ1hb1AQrLYSoh30000`, `hd/sd/zenodo_slidetags_slidetags_human_tonsil.anndata.zarr` | existing `zenodo_slidetags`: launch |
| `slidetags_human_melanoma` | Slide-tags | Russell et al. 2024; SCP2171 | unclear, check (Single Cell Portal terms) | defined (`zenodo_slidetags/slidetags/human_skin_melanoma`), not loaded | `convert_zenodo.py` | `UCveqDwjyoToa9hV0000`, `hd/sd/zenodo_slidetags_slidetags_human_skin_melanoma.anndata.zarr` | existing `zenodo_slidetags`: launch |
| `slidetags_mouse_embryo` | Slide-tags | Russell et al. 2024; SCP2170 | unclear, check (Single Cell Portal terms) | defined (`zenodo_slidetags/slidetags/mouse_embryo`), not loaded | `convert_zenodo.py` | `sxupA6uECMjUf41N0000`, `hd/sd/zenodo_slidetags_slidetags_mouse_embryo.anndata.zarr` | existing `zenodo_slidetags`: launch |
| `slideseqv2_mouse_hippocampus` | Slide-seqV2 | Stickels et al. 2021; puck 200115_08 of SCP815; Zenodo 12785822 (labels from the squidpy file) | unclear, check (Single Cell Portal terms) | defined (`zenodo/slideseqv2/mouse_hippocampus_puck`, same labels), not loaded | `convert_stagate.py slideseqv2_mouse_hippocampus` | `dGGvJRO1URfV0EEY0000`, `hd/sd/slideseqv2_mouse_hippocampus.anndata.zarr` | existing `zenodo`: launch |
| `cosmx_colorectal_cancer` | CosMx SMI (whole transcriptome; 2,000 genes kept) | Crowell et al. 2025, bioRxiv 10.1101/2025.06.23.660674; Zenodo 15574384 (+ 15552301, 17927477, 15555405, 15556207, 15550908 for molecules) | CC BY 4.0 | no | SCOPE (not public) for the table; `cosmx_colorectal_transcripts.py` for the molecules | `vuDSjWB02UK0RMsX0001`, `hd/sd/cosmx_colorectal_cancer_molecules.spatialdata.zarr` (table from `4KawUGShluIXdEDl0000`) | new loader `cosmx` ([cosmx.md](loaders/cosmx.md)) |
| `xenium_ovarian_cancer` | Xenium Prime 5K (+100 custom) | 10x Genomics, Xenium Prime FFPE Human Ovarian Cancer; labels DisCell (DOI does not resolve) | CC BY 4.0 (10x data); labels: unclear, check | no | SCOPE (not public), `qvD5Wd8ZGhf00000_prepare_and_upload_lamin.py` | `KRRiK6AmEOORuJVW0000`, `hd/sp/ovarian_cancer_xenium.anndata.zarr` | existing `tenx_xenium`: new entry ([xenium_ovarian.md](loaders/xenium_ovarian.md)) |
| `merfish_mouse_brain` | MERFISH (1,120 genes) | Zhang et al. 2023, 10.1038/s41586-023-06808-9; sections C57BL6J-2.036, 2.039, 2.041 | CC BY 4.0 (Brain Image Library record) | defined (`allen_brain_cell_atlas/merfish/mouse{1,2}_coronal`, ...), not run | SCOPE (not public) | `wbmorNzHvsq3yUDQ0000`, `hd/sp/whole_brain_atlas.anndata.zarr` | existing `allen_brain_cell_atlas_merfish`: run ([merfish_whole_brain.md](loaders/merfish_whole_brain.md)) |
| `stereoseq_mouse_embryo` | Stereo-seq | unknown (looks like MOSTA, Chen et al. 2022, 10.1016/j.cell.2022.04.003, CNGB STDS0000058; not confirmed) | unclear, check (provenance unknown) | no | unknown (artifact has no transform) | `RCzdRraGSJoykk200000`, `spatial_trajectory/stereoseq_mouseembryo_anndata.zarr` | new MOSTA loader ([stereoseq_mouse_embryo.md](loaders/stereoseq_mouse_embryo.md)) |
| `spamosaic_human_tonsil_s1`, `_s2`, `_s3` | Visium CytAssist (RNA + protein) | SpaMosaic, Yan et al. 2026, 10.1038/s41588-026-02573-3; Zenodo 12654113 | CC BY 4.0 | no | `convert_spamosaic_to_spatialdata.py` (M. Pasen, not public) | `WdPqMdoaiPtqO0gX0002`, `NPi0s29SBVMLA4ui0002`, `NB8NH1URciXsen4Q0002`, `hd/mnd/spamosaic_human_tonsil_s{1,2,3}.spatialdata.zarr` | new loader, by the multimodal niche detection team ([spamosaic_greenwald.md](loaders/spamosaic_greenwald.md)) |
| `spamosaic_human_lymph_node_s1`, `_s2`, `_s3` | Visium CytAssist (RNA + protein) | as above | CC BY 4.0 | no (`tenx_visium/visium/human_lymph_node` is another sample) | as above | `lgLnmBZwQyOY0pRs0002`, `0PdA74YFlJRIgVuF0002`, `AiObeuwKHmRNC7Zv0002`, `hd/mnd/spamosaic_human_lymph_node_s{1,2,3}.spatialdata.zarr` | as above |
| `greenwald2024_glioblastoma_zh916t1`, `_zh8811bbulk`, `_zh1007nec`, `_zh1007inf`, `_zh881t1` | Visium (+ CODEX) | Greenwald et al. 2024, 10.1016/j.cell.2024.03.029; Zenodo 8105466 | CC BY 4.0 | no | builder not public (M. Georges); `syj3kjCXBNOz0002_verify_upload.py` | `PnMW7NAyjEUSVrtR0001`, `1lyGqrGnCyfpPgey0001`, `V2jdJjT5qjg7nYSF0002`, `T6l6N9XFcxj3qRa40002`, `0kD8cl0ZYc4Yjiac0001`, `hd/mnd/greenwald2024_<sample>.spatialdata.zarr` | as above |
| `xenium_human_kidney` | Xenium (405 genes + 27 proteins) | 10x Genomics, Xenium Protein FFPE Human Renal Carcinoma | CC BY 4.0 | no | `build_rcc_spatialdata.py` (M. Pasen, not public); a crop of 3,855 cells | `Bt2CAJ8H4ZpqR6tE0003`, `hd/mnd/Xenium_V1_Human_Kidney_FFPE.crop.spatialdata.zarr` | existing `tenx_xenium` (full section; check protein support) |
| `visium_human_breast_cancer_block_a` | Visium V1 (2 serial sections) | 10x Genomics, Human Breast Cancer Block A Sections 1 and 2 | CC BY 4.0 | no (`human_breast_cancer_1` is another sample) | `tenx_visium_mist.py` | `m50wJgV9a2SMcY9L0000`, `hd/sd/visium_human_breast_cancer_block_a.anndata.zarr` | existing `tenx_visium`: 2 new entries |
| `visium_human_prostate_acinar_carcinoma` | Visium for FFPE | 10x Genomics, Prostate Cancer, Acinar Cell Carcinoma (FFPE) | CC BY 4.0 | no | `tenx_visium_mist.py` | `flRwyggpwR9qbxmF0000`, `hd/sd/visium_human_prostate_acinar_carcinoma.anndata.zarr` | existing `tenx_visium`: new entry |
| `visium_human_prostate_adenocarcinoma` | Visium for FFPE | 10x Genomics, Prostate Cancer, Adenocarcinoma with Invasive Carcinoma (FFPE) | CC BY 4.0 | no (`human_prostate_cancer` is `Visium_FFPE_Human_Prostate_IF`, another sample) | `tenx_visium_mist.py` | `D55Ea7YP0qDKUWbp0000`, `hd/sd/visium_human_prostate_adenocarcinoma.anndata.zarr` | existing `tenx_visium`: new entry |
| `visium_human_breast_idc_cd3` | Visium V1 (IF) | 10x Genomics, Invasive Ductal Carcinoma Stained With Fluorescent CD3 Antibody | CC BY 4.0 | no | `tenx_visium_mist.py` | `sE3Niwv91OJyLjZa0000`, `hd/sd/visium_human_breast_idc_cd3.anndata.zarr` | existing `tenx_visium`: new entry (`stain: if`) |
| `visium_human_ovarian_cancer` | Visium V1 (IF) | 10x Genomics, Ovarian Cancer: Whole Transcriptome Analysis | CC BY 4.0 | no | `tenx_visium_mist.py` | `3yh0N5vNfg5QYrkZ0000`, `hd/sd/visium_human_ovarian_cancer.anndata.zarr` | existing `tenx_visium`: new entry (`stain: if`) |
| `visium_human_glioblastoma` | Visium V1 | 10x Genomics, Glioblastoma: Whole Transcriptome Analysis | CC BY 4.0 | no (`human_brain_cancer` is a CytAssist 11 mm glioblastoma, another sample) | `tenx_visium_mist.py` | `lS2zSrr4i74NpFNm0000`, `hd/sd/visium_human_glioblastoma.anndata.zarr` | existing `tenx_visium`: new entry |
| `visium_human_colorectal_cancer_wta` | Visium V1 | 10x Genomics, Colorectal Cancer: Whole Transcriptome Analysis | CC BY 4.0 | no (`human_colorectal_cancer` is CytAssist 11 mm, another sample) | `tenx_visium_mist.py` | `eULALB1U8tVXYt9M0000`, `hd/sd/visium_human_colorectal_cancer_wta.anndata.zarr` | existing `tenx_visium`: new entry |
| `visium_human_breast_dcis_ffpe` | Visium for FFPE | 10x Genomics, Breast Cancer: DCIS, Invasive Carcinoma (FFPE) | CC BY 4.0 | loaded (`tenx_visium/visium/human_breast_cancer_2`) | theirs | `BoLj50EyZ7nTpmz30000`, `spatial/tenx_visium/visium/human_breast_cancer_2/dataset.spatialdata.zarr` | already used; nothing to do |
| `xenium_mouse_brain_rep1`, `_rep2`, `_rep3` | Xenium (248 genes) | 10x Genomics, Fresh Frozen Mouse Brain Replicates 1-3 | CC BY 4.0 | loaded (`tenx_xenium/xenium/mouse_brain_rep{1,2,3}`) | theirs | `8GgB2WDltDsOEvJ90000`, `QpmnOKmJhMKKrAoT0000`, `Tep8GBCt3VloV3u70000`, `spatial/tenx_xenium/xenium/mouse_brain_rep{1,2,3}/dataset.spatialdata.zarr` | already used; the task needs `obs['control_probe_counts']`, `obs['control_codeword_counts']` (present) and `points/transcripts` (present) |
| `st_mouse_brain_alzheimer` | Spatial Transcriptomics (ST, 2 sections) | Chen et al. 2020, 10.1016/j.cell.2020.06.038; GEO GSE152506 | unclear, check (GEO, none stated) | no | `st_mouse_alzheimer.py` | `GztNAnCEoiAi9ga80000`, `hd/sd/st_mouse_brain_alzheimer.anndata.zarr` | new loader ([st_mist.md](loaders/st_mist.md)) |
| `st_human_melanoma` | Spatial Transcriptomics (ST, 8 sections) | Thrane et al. 2018, 10.1158/0008-5472.CAN-18-0747; Zenodo 8215682 | CC BY 4.0 (Zenodo record) | no (`tenx_visium/visium/human_skin_melanoma` is another dataset) | `st_human_melanoma.py` | `KVEiVTKb4npBCrj90000`, `hd/sd/st_human_melanoma.anndata.zarr` | new loader ([st_mist.md](loaders/st_mist.md)) |
| `cosmx_human_liver` | CosMx SMI (1,000 genes, 2 sections) | Bruker Spatial Biology, CosMx SMI Human Liver FFPE Dataset (resolVI data) | unclear, check (none stated on the page) | no | `cosmx_liver_transcripts.py` (central block of 42 + 44 FOVs) | `Gud5JKM4CwlKLabA0000`, `hd/sd/cosmx_human_liver.spatialdata.zarr` | new loader `cosmx` ([cosmx.md](loaders/cosmx.md)) |
| `xenium_human_breast_cancer` | Xenium (313 genes) | Janesick et al. 2023, 10.1038/s41467-023-43458-x; 10x preview data FFPE Human Breast, Rep1 | CC BY 4.0 (10x data); cell types from the paper's supplementary xlsx | no | `xenium_transcripts.py --dataset breast` (50,000-cell square) | `NVjWMDVS5tktgT4U0000`, `hd/sd/xenium_human_breast_cancer.spatialdata.zarr` | existing `tenx_xenium`: new entry, whole section |
| `xenium_human_lung_cancer` | Xenium (377 genes, multimodal segmentation) | 10x Genomics preview, FFPE Human Lung Cancer with Xenium Multimodal Cell Segmentation | CC BY 4.0 | no | `xenium_transcripts.py --dataset lung` | `rN3S4cbqWNNCBmWz0000`, `hd/sd/xenium_human_lung_cancer.spatialdata.zarr` | existing `tenx_xenium`: new entry |
| `xenium_mouse_brain_coronal` | Xenium (248 genes) | 10x Genomics, Fresh Frozen Mouse Brain for Xenium Explorer Demo | CC BY 4.0 | no | `xenium_transcripts.py --dataset mouse_brain` | `8HPjGWS0pxD8Y9JS0000`, `hd/sd/xenium_mouse_brain_coronal.spatialdata.zarr` | existing `tenx_xenium`: new entry |
| `xenium_human_lung_fibrosis` | Xenium (343 genes, 4 samples) | Vannan et al. 2025; GEO GSE250346 (GSM7990537, GSM7990538, GSM7990556, GSM7990542) | unclear, check (NOASSERTION, as the existing VUHD116A audit) | no (VUHD116A test resource and audit only) | `xenium_sections.py --dataset lung_fibrosis` (14,000-cell squares) | `G6qDYtNjhQmBn4M40000`, `hd/sd/xenium_human_lung_fibrosis.spatialdata.zarr` | existing `load_vannan2025_xenium`: 4 new entries |
| `xenium_human_renal_cancer` | Xenium (380 genes, 4 regions) | Proseg, Jones et al. 2025, 10.1038/s41592-025-02697-0; figshare 10.6084/m9.figshare.29886158 | unclear, check (figshare licence empty) | no | `xenium_sections.py --dataset renal_cancer` | `EqiyBBIPi2B1pMyd0000`, `hd/sd/xenium_human_renal_cancer.spatialdata.zarr` | `tenx_xenium` only if the figshare folders are complete Xenium outputs; otherwise a new loader |
| `stpuppeteer_kidney_leak{00,05,10,20,40}_seed{1,2,3}` (15) | STpuppeteer simulation on the Xenium kidney crop | STpuppeteer (github.com/pkharchenko/STpuppeteer; commit `a591653` not public), simulations by A. Lederer | unclear, check (simulation, none stated; base data CC BY 4.0) | no | `stpuppeteer_leakage_truth.py` | seed 1: `Y3IGGGphryhQwMC10000`, `Gz0xuX5iwK4Tqe6J0000`, `uCLNnsZZg8iPLCsX0000`, `uh3w8UCQa8z2JIyK0000`, `Olcacdbun2px0sTj0000`; seeds 2, 3: see `crop_datasets.yaml`; `hd/sd/stpuppeteer_kidney_leak<NN>_seed<s>.spatialdata.zarr` | task-specific: not for this repository ([stpuppeteer.md](loaders/stpuppeteer.md)) |
| `visiumhd_mouse_lung_metastasis` | Visium HD (segmented cells, 2,000 genes, 3 mice) | SPAC-seq, Zhang et al. 2026, 10.1016/j.cell.2026.04.049; spac.pku-genomics.org | unclear, check (none stated) | no | SCOPE (not public), transform `M376gulq9Edl0002` | `OMolcBz70V1z2Yly0002`, `hd/sp/spac_seq.anndata.zarr` | new loader; hold until the licence and raw files are clear ([visiumhd_spac_seq.md](loaders/visiumhd_spac_seq.md)) |
| `visium_human_dlpfc` | Visium V1 (12 sections) | Maynard et al. 2021, 10.1038/s41593-020-00787-0; spatialLIBD S3 + LieberInstitute/HumanPilot | unclear, check (HumanPilot code Artistic-2.0; counts: none stated) | no | `convert_dlpfc.py` | `ThYtD0vscGR9FMpP0001`, `hd/sd/visium_human_dlpfc.anndata.zarr` | new loader or `tenx_visium` options ([stagate.md](loaders/stagate.md)) |
| `stereoseq_mouse_olfactory_bulb` | Stereo-seq (cell bins) | Chen et al. 2022, 10.1016/j.cell.2022.04.003; copy in JinmiaoChenLab/SEDR_analyses | unclear, check (repository has no licence; CNGB original not checked) | no | `convert_stagate.py stereoseq_mouse_olfactory_bulb` | `Xi6jjho01HA75hRs0000`, `hd/sd/stereoseq_mouse_olfactory_bulb.spatialdata.zarr` | new loader (Stereo-seq cell-bin GEM) |
| `visium_mouse_brain_coronal_ff` | Visium V1 | 10x Genomics, Adult Mouse Brain Coronal Section 1 (fresh frozen) | CC BY 4.0 | no (`mouse_brain_coronal` is the FFPE CytAssist sample) | `convert_tenx_visium.py` | `uprlRR2ZFbvRdogV0000`, `hd/sd/visium_mouse_brain_coronal_ff.anndata.zarr` | existing `tenx_visium`: new entry |
| `visium_mouse_brain_sagittal_posterior` | Visium V1 | 10x Genomics, Mouse Brain Serial Section 1 (Sagittal-Posterior) | CC BY 4.0 | no | `convert_tenx_visium.py` | `iGW8pQfnTMq2pAdG0000`, `hd/sd/visium_mouse_brain_sagittal_posterior.anndata.zarr` | existing `tenx_visium`: new entry |
| `starmap_mouse_visual_cortex` | STARmap (1,020 genes) | Wang et al. 2018, 10.1126/science.aat5691; re-host Zenodo 10698912 | unclear, check (original none stated; CC BY 4.0 only on the third-party re-host) | no (`zenodo.py` leaves out the Zenodo 12785822 STARmap files: "their values are not counts") | `convert_stagate.py starmap_mouse_visual_cortex` | `GPsP6FMhe1wJcaAI0000`, `hd/sd/starmap_mouse_visual_cortex.anndata.zarr` | `zenodo` loader if it can read an h5ad inside a zip; otherwise a small new option |

## Task-specific data (probably not for the common repository)

- The 15 STpuppeteer simulations: made for this task's simulated-truth board (with `layers['true_mu']`), from
  an unpublished commit of STpuppeteer. See [loaders/stpuppeteer.md](loaders/stpuppeteer.md).
- The crops of this repository's own scripts. `xenium_transcripts.py` (50,000-cell squares),
  `xenium_sections.py` (14,000-cell squares per section), `cosmx_liver_transcripts.py` (a central
  block of FOVs) and the Xenium kidney crop of the multimodal team (3,855 cells) cut sections down to
  keep the uploads small. The common datasets should be the whole sections. The task then crops them
  itself (`crop_datasets.py`).
- The hosted test dataset `spatialsimbench_mobnew` belongs to task_spatial_simulators.
