# Dataset provenance

Where every dataset of the benchmark comes from, which code made the file it reads, and how its
test crop is made. Checked on 2026-12-10 against the LaminDB instance
`openproblems-bio/openproblems-staging` (public read), the Zenodo API and the audit files of
[openproblems-bio/datasets](https://github.com/openproblems-bio/datasets) (`scripts/create_resources/audits/`,
commit `a01e745`).

Look up any uid without logging in:

```bash
uv run --with lamindb==2.12.2 python -c "import lamindb as ln; db = ln.DB('openproblems-bio/openproblems-staging'); \
a = db.Artifact.get('<uid>'); print(a.key, a.description, a.run.transform.key, a.run.transform.source_code)"
```

Sections:

1. [The six hosted test datasets](#1-the-six-hosted-test-datasets)
2. [Cropped datasets](#2-cropped-datasets)
3. [How the crops are made](#3-how-the-crops-are-made)
4. [Crops that could be made from datasets OpenProblems already loads](#4-crops-that-could-be-made-from-datasets-openproblems-already-loads)
5. [Open problems](#5-open-problems)

See also [Datasets without a stated open licence](#datasets-without-a-stated-open-licence).

## 1. The hosted test datasets

Listed in `info.test_resources` of `_viash.yaml`, downloaded by `scripts/sync_resources.sh` and run
by `scripts/run_benchmark/run_test_local.sh` and by every component test. They are used as they are,
without a further crop (unless `N_OBS_LIMIT` is set).

Since the move to version 2 of the task template, the four spatial test datasets of
openproblems-bio/datasets are taken from the production instance (`openproblems-bio/openproblems`,
artifacts `VF154QHpOK9uCaBh0000`, `THNEftVuglR8eREn0000`, `Uxg2J16ReoxAfLLy0000`,
`kDvb4gDce9gjMzWW0000`, the same files as the latest staging versions), and
`spatialsimbench_mobnew` (on S3) is no longer a test dataset; its row is kept below for the boards
in `results/`, which include it. The uids in the table are those of the staging instance the runs
on the boards used.

| Id | Assay | Source (paper, data, licence) | LaminDB | Code that made the file | Crop |
|---|---|---|---|---|---|
| `mouse_brain_coronal` | Visium CytAssist (FFPE, whole transcriptome) | 10x Genomics example dataset [Mouse Brain Coronal Section 1 (FFPE)](https://www.10xgenomics.com/datasets/mouse-brain-coronal-section-1-ffpe-2-standard), no paper; CC BY 4.0 | collection `CawWOnTX7XllxCDD0002` (`resources_test/datasets/mouse_brain_coronal`), file `dataset.spatialdata.zarr` = `L1JJFWXEzymGQQu30000` | transform `tsSl1e8PA23J0003`, [`scripts/create_test_resources/mouse_brain_coronal.py`](https://github.com/openproblems-bio/datasets/blob/main/scripts/create_test_resources/mouse_brain_coronal.py) in openproblems-bio/datasets (R. Cannoodt) | box of 9,000 x 8,500 px over the dorsal half of the hemisphere, 597 spots; spots with < 200 genes, genes in < 50 spots and mitochondrial genes removed |
| `mouse_brain_xenium` | Xenium (248-gene mouse brain panel) | 10x Genomics example dataset [Fresh Frozen Mouse Brain Replicate 1](https://www.10xgenomics.com/datasets/fresh-frozen-mouse-brain-replicates-1-standard), no paper; CC BY 4.0 | collection `jdP9ZI04jewyArwg0001`, file `dataset.spatialdata.zarr` = `ID9L1jveGmLezwAH0001` | transform `SKHBuRMS5SAC0001`, [`scripts/create_test_resources/mouse_brain_xenium.py`](https://github.com/openproblems-bio/datasets/blob/main/scripts/create_test_resources/mouse_brain_xenium.py) in openproblems-bio/datasets | 425 x 425 µm of dorsal cortex, 664 cells, with the molecule positions |
| `vannan2025_lung_xenium` | Xenium (343 genes) | Vannan et al. 2025, *Nat Genet*, [10.1038/s41588-025-02080-x](https://doi.org/10.1038/s41588-025-02080-x); GEO [GSE250346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346) (sample GSM7990540, VUHD116A); licence not stated (NOASSERTION in the audit) | collection `b29q5M9pLoKdACrV0001`, file `dataset.spatialdata.zarr` = `jgA0cQXmQc7NcTxh0001` | transform `zhZqSfptoKZR0001`, [`scripts/create_test_resources/vannan2025_lung_xenium.py`](https://github.com/openproblems-bio/datasets/blob/main/scripts/create_test_resources/vannan2025_lung_xenium.py) in openproblems-bio/datasets | box, 671 cells, with the molecule positions |
| `slidetags_human_cortex` | Slide-tags | Russell et al. 2024, *Nature*, [10.1038/s41586-023-06837-4](https://doi.org/10.1038/s41586-023-06837-4); file `slidetag_human_cortex.tar.gz` of Zenodo [10.5281/zenodo.12785822](https://doi.org/10.5281/zenodo.12785822) (record CC BY 4.0; original data under the [Single Cell Portal terms](https://singlecell.broadinstitute.org/single_cell/terms_of_service), SCP2167) | collection `HSBpwpjgOudom6lY0000`, file `dataset.spatialdata.zarr` = `SHheGynEw23u2a4a0000` | transform `cZ2q9ZoF9q4A0000`, [`scripts/create_test_resources/slidetags_human_cortex.py`](https://github.com/openproblems-bio/datasets/blob/main/scripts/create_test_resources/slidetags_human_cortex.py) in openproblems-bio/datasets | box of 2.5 x 1.2 mm across the white/grey matter boundary, 608 nuclei |
| `whole_brain_atlas_test` | MERFISH (128 of 1,120 genes) | Zhang et al. 2023, *Nature*, [10.1038/s41586-023-06808-9](https://doi.org/10.1038/s41586-023-06808-9) (Zhuang lab whole mouse brain atlas, [CELLxGENE collection](https://cellxgene.cziscience.com/collections/0cca8620-8dee-45d0-aef5-23f032a5cf09)); section C57BL6J-2.039; CC BY 4.0 (Brain Image Library record act-bag) | artifact `JXXl6AKBD6hBfyaS0000` (`hackathon/spatial_perturbation/whole_brain_atlas_test.anndata.zarr`) | transform `qvD5Wd8ZGhf00000`, `prepare_and_upload_lamin.py` of the spatial perturbation team (P. Schäfer), function `build_brain_test_zarr`; copy in [`provenance/lamin_transforms/`](provenance/lamin_transforms/qvD5Wd8ZGhf00000_prepare_and_upload_lamin.py). It reads the SCOPE benchmark h5ad, which is not public | about 1,600 cells around the median astrocyte position in the thalamus and 1,800 in the isocortex, the 128 most detected genes, cells with at least 5 counts; 3,400 cells |
| `spatialsimbench_mobnew` | Visium (as labelled; 278 spots, 182 genes) | SpatialSimBench: Liang et al. 2025, *Genome Biol*, [10.1186/s13059-025-03505-w](https://doi.org/10.1186/s13059-025-03505-w); preprocessed file `MOBNEW.rds` of figshare [10.6084/m9.figshare.26054188](https://doi.org/10.6084/m9.figshare.26054188) (no licence stated); original mouse olfactory bulb study not recorded | none: S3 `s3://openproblems-data/resources_test/task_spatial_simulators/spatialsimbench_mobnew/` (`dataset_sp.h5ad`, 2024-09-04) | [`scripts/create_datasets/test_resources.sh`](https://github.com/openproblems-bio/task_spatial_simulators/blob/main/scripts/create_datasets/test_resources.sh) of openproblems-bio/task_spatial_simulators (its `process_datasets` workflow) | none; the dataset metadata (`dataset_reference`, `dataset_url`, ...) is "..." |

## 2. Cropped datasets

Every entry of `scripts/create_test_resources/crop_datasets.yaml`. The Code column names the code
that made the LaminDB artifact; section 3 describes the crop.

### 2.1 Uploads of this task (Zenodo 12785822)

Made with [`scripts/create_resources/convert_zenodo.py`](../scripts/create_resources/convert_zenodo.py)
from files of Zenodo record [10.5281/zenodo.12785822](https://doi.org/10.5281/zenodo.12785822)
(re-hosted by the SpatialSimBench/SVG benchmark authors; the record is CC BY 4.0), and uploaded on
2026-12-09 with [`scripts/create_resources/upload_zenodo.sh`](../scripts/create_resources/upload_zenodo.sh)
through `scripts/upload_dataset.py` (transform `Q143wsJoS4eS0000`). The conversion keeps all
observations with counts, all genes with counts and the authors' labels, rounds the counts to
integers, and copies the metadata of the matching loader of openproblems-bio/datasets. Keys are
`hackathon/spatial_denoising/zenodo_<...>.anndata.zarr`.

The Zenodo record re-hosts files of other studies. Its CC BY 4.0 licence is not the licence of the
original data: the `Licence` column gives the original one, from the audit files of
openproblems-bio/datasets.

| Id | Assay | Zenodo file | Original source | Licence of the original | LaminDB uid | Size |
|---|---|---|---|---|---|---|
| `slideseqv2_mouse_olfactory_bulb` | Slide-seqV2 | `Slide-seqV2_stickels2020highly_stickels2021highly_SlideSeqV2_Mouse_Olfactory_bulb_Puck_200127_15_data_whole.h5ad` | Stickels et al. 2021, *Nat Biotechnol*, [10.1038/s41587-020-0739-1](https://doi.org/10.1038/s41587-020-0739-1); [SCP815](https://singlecell.broadinstitute.org/single_cell/study/SCP815) | Single Cell Portal terms | `W7gJNq8YeWkc8hAE0000` | 21,724 beads x 21,220 genes |
| `stereoseq_drosophila_embryo` | Stereo-seq | `Stereo-seq_wang2022high_E14-16h_a_count_normal_stereoseq_data_whole_time_point_7.h5ad` (layer `raw_counts`) | Wang et al. 2022, *Dev Cell*, [10.1016/j.devcel.2022.04.006](https://doi.org/10.1016/j.devcel.2022.04.006); [STDS0000060](https://db.cngb.org/stomics/datasets/STDS0000060) | not stated | `cD8Oagunfi3HUOfG0000` | 1,039 bins x 10,709 genes |
| `dbitseq_mouse_embryo` | DBiT-seq | `DBiT-seq_liu2020high_E10_whole_gene_best_data.h5ad` | Liu et al. 2020, *Cell*, [10.1016/j.cell.2020.10.026](https://doi.org/10.1016/j.cell.2020.10.026); GEO [GSM4096262](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4096262) | not stated | `MsLyKSOTuWJ9vMGl0000` | 936 spots x 22,502 genes |
| `seqfish_mouse_organogenesis` | seqFISH | `seqfish.h5ad` | Lohoff et al. 2022, *Nat Biotechnol*, [10.1038/s41587-021-01006-2](https://doi.org/10.1038/s41587-021-01006-2); figshare [10.6084/m9.figshare.13604189](https://doi.org/10.6084/m9.figshare.13604189) | not stated | `omwzVlPP1bNn6ko00000` | 19,416 cells x 351 genes (two optical planes, see section 5) |
| `merfish_human_cortex` | MERFISH | `MERFISH_Fang2022Conservation_H18.06.006.MTG.250.expand.rep1_data.h5ad` | Fang et al. 2022, *Science*, [10.1126/science.abm1741](https://doi.org/10.1126/science.abm1741); Dryad [10.5061/dryad.x3ffbg7mw](https://doi.org/10.5061/dryad.x3ffbg7mw) | CC0 1.0 | `c5VLdPK7geTkuIRl0000` | 9,648 cells x 250 genes |
| `slidetags_human_tonsil` | Slide-tags | `slidetag_human_tonsil.tar.gz` | Russell et al. 2024, *Nature*, [10.1038/s41586-023-06837-4](https://doi.org/10.1038/s41586-023-06837-4); [SCP2169](https://singlecell.broadinstitute.org/single_cell/study/SCP2169) | Single Cell Portal terms | `WPQ1hb1AQrLYSoh30000` | 5,778 nuclei x 31,020 genes |
| `slidetags_human_melanoma` | Slide-tags | `slidetag_human_skin_melanoma.tar.gz` | Russell et al. 2024; [SCP2171](https://singlecell.broadinstitute.org/single_cell/study/SCP2171) | Single Cell Portal terms | `UCveqDwjyoToa9hV0000` | 4,804 nuclei x 29,625 genes |
| `slidetags_mouse_embryo` | Slide-tags | `slidetag_mouse_embryo.tar.gz` | Russell et al. 2024; [SCP2170](https://singlecell.broadinstitute.org/single_cell/study/SCP2170), GEO GSM7814156 | Single Cell Portal terms | `sxupA6uECMjUf41N0000` | 4,623 nuclei x 25,351 genes |

For Slide-tags, only nuclei with a position in `spatial.csv` are kept, with coordinates `(Y, X)` as
in the openproblems-bio/datasets `zenodo_slidetags` loader.

### 2.2 Uploads of other hackathon teams

Their builder scripts are not on GitHub. LaminDB stores the upload scripts (transforms); copies are
in [`provenance/lamin_transforms/`](provenance/lamin_transforms/).

| Id (sections) | Assay | Source (paper, data, licence) | LaminDB uid and key | Code that made the file |
|---|---|---|---|---|
| `cosmx_colorectal_cancer` (6 sections, 5 patients) | CosMx SMI (whole transcriptome, 2,000 genes kept) | Crowell et al. 2025, bioRxiv, [10.1101/2025.06.23.660674](https://doi.org/10.1101/2025.06.23.660674); Zenodo [10.5281/zenodo.15574384](https://doi.org/10.5281/zenodo.15574384), CC BY 4.0 | `4KawUGShluIXdEDl0000`, `hackathon/spatial_perturbation/colorectal_cancer_atlas.anndata.zarr` | transform `qvD5Wd8ZGhf00000` (`prepare_and_upload_lamin.py`, spatial perturbation team). It reads the SCOPE benchmark h5ad (not public), whose QC and the "cell-type-aware detection rate" choice of 2,000 genes are not recorded |
| `xenium_ovarian_cancer` (1) | Xenium Prime 5K (+100 custom genes) | 10x Genomics example dataset [Xenium Prime FFPE Human Ovarian Cancer](https://www.10xgenomics.com/datasets/xenium-prime-ffpe-human-ovarian-cancer), CC BY 4.0; labels from DisCell (bioRxiv 10.1101/2025.05.09.653206, as cited by the upload; the DOI does not resolve) | `KRRiK6AmEOORuJVW0000`, `hackathon/spatial_perturbation/ovarian_cancer_xenium.anndata.zarr` | transform `qvD5Wd8ZGhf00000`, as above |
| `merfish_mouse_brain` (3) | MERFISH (1,120 genes) | Zhang et al. 2023, *Nature*, [10.1038/s41586-023-06808-9](https://doi.org/10.1038/s41586-023-06808-9); sections C57BL6J-2.036, 2.039, 2.041; CC BY 4.0 | `wbmorNzHvsq3yUDQ0000`, `hackathon/spatial_perturbation/whole_brain_atlas.anndata.zarr` | transform `qvD5Wd8ZGhf00000`, as above |
| `stereoseq_mouse_embryo` (8 time points, E9.5 to E16.5) | Stereo-seq | **Unknown.** See section 5 | `RCzdRraGSJoykk200000`, `spatial_trajectory/stereoseq_mouseembryo_anndata.zarr` (description "Stereoseq mouse embryo from all stages", uploaded 2026-12-08 by the spatial trajectory team) | **Unknown**: the artifact has no transform and no run |
| `spamosaic_human_tonsil_s1`, `_s2`, `_s3` | Visium CytAssist (whole transcriptome + protein) | SpaMosaic: Yan et al. 2026, *Nat Genet*, [10.1038/s41588-026-02573-3](https://doi.org/10.1038/s41588-026-02573-3); Zenodo [10.5281/zenodo.12654113](https://doi.org/10.5281/zenodo.12654113), CC BY 4.0; first released with SpatialGlue (GEO GSE263617) | `WdPqMdoaiPtqO0gX0002`, `NPi0s29SBVMLA4ui0002`, `NB8NH1URciXsen4Q0002` (`hackathon/multimodal_niche_detection/spamosaic_human_tonsil_s{1,2,3}.spatialdata.zarr`) | built by `scripts/convert_spamosaic_to_spatialdata.py` (M. Pasen, not public); uploaded by transform `wvEFM1a8ogly0002` (`upload_spamosaic_to_lamin.py`, copy in `provenance/lamin_transforms/`). The store attributes (`counts_source_description`, `known_issues`) describe the processing; the RNA counts are the authors' raw UMI counts |
| `spamosaic_human_lymph_node_s1`, `_s2`, `_s3` | Visium CytAssist | as above | `lgLnmBZwQyOY0pRs0002`, `0PdA74YFlJRIgVuF0002`, `AiObeuwKHmRNC7Zv0002` | as above |
| `greenwald2024_glioblastoma_zh916t1`, `_zh8811bbulk`, `_zh1007nec`, `_zh1007inf`, `_zh881t1` | Visium (+ CODEX on a near-adjacent section) | Greenwald et al. 2024, *Cell*, [10.1016/j.cell.2024.03.029](https://doi.org/10.1016/j.cell.2024.03.029); Zenodo [10.5281/zenodo.8105466](https://doi.org/10.5281/zenodo.8105466), CC BY 4.0 | `PnMW7NAyjEUSVrtR0001`, `1lyGqrGnCyfpPgey0001`, `V2jdJjT5qjg7nYSF0002`, `T6l6N9XFcxj3qRa40002`, `0kD8cl0ZYc4Yjiac0001` (ZH881T1, transform `syj3kjCXBNOz0004`) (`hackathon/multimodal_niche_detection/greenwald2024_*.spatialdata.zarr`) | builder not public (M. Georges); uploaded and checked by transform `syj3kjCXBNOz0002` (`verify_upload.py`, copy in `provenance/lamin_transforms/`) |
| `visiumhd_mouse_lung_metastasis` (3 mice, one section each) | Visium HD (image-segmented cells, 2,000 genes kept) | SPAC-seq: Zhang et al. 2026, *Cell*, [10.1016/j.cell.2026.04.049](https://doi.org/10.1016/j.cell.2026.04.049); data from [spac.pku-genomics.org](https://spac.pku-genomics.org/#/download); licence not stated | `OMolcBz70V1z2Yly0002`, `hackathon/spatial_perturbation/spac_seq.anndata.zarr` (530,001 cells; `counts` layer of raw integers, `section_id` M001-M003, `cell_type`) | transform `M376gulq9Edl0002` (`scripts/create_resources/prepare_and_upload_lamin.py` of the spatial perturbation team; SCOPE preprocessing, not public) |
| `xenium_human_kidney` | Xenium (405 genes + 27 proteins), with molecule positions | 10x Genomics example dataset [Xenium Protein FFPE Human Renal Carcinoma](https://www.10xgenomics.com/datasets/xenium-protein-ffpe-human-renal-carcinoma), CC BY 4.0 | `Bt2CAJ8H4ZpqR6tE0003`, `hackathon/multimodal_niche_detection/Xenium_V1_Human_Kidney_FFPE.crop.spatialdata.zarr` (a crop of x 5,850-6,650, y 0-800 µm, 3,855 cells, with the transcripts) | built by `scripts/build_rcc_spatialdata.py` (M. Pasen, not public); uploaded by transform `NtmgkxOUCxex0001` (`upload_rcc_to_lamin.py`, copy in `provenance/lamin_transforms/`) |
| `cosmx_colorectal_cancer` with molecule positions (the crops use it) | CosMx SMI | as above; molecule positions from the authors' Napari bundles, Zenodo [15552301](https://doi.org/10.5281/zenodo.15552301) (slide 23: sections 231, 232), [17927477](https://doi.org/10.5281/zenodo.17927477) (slide 24: 242), [15555405](https://doi.org/10.5281/zenodo.15555405) (slide 22: 221), [15556207](https://doi.org/10.5281/zenodo.15556207) (slide 21: 210), and FOV positions from [15550908](https://doi.org/10.5281/zenodo.15550908); CC BY 4.0. Section 120 has no positions: its file (15585754, `12-targets.hdf5.gz`) is truncated on Zenodo | `vuDSjWB02UK0RMsX0001`, `hackathon/spatial_denoising/cosmx_colorectal_cancer_molecules.spatialdata.zarr` | [`scripts/create_resources/cosmx_colorectal_transcripts.py`](../scripts/create_resources/cosmx_colorectal_transcripts.py): table of `4KawUGShluIXdEDl0000` plus `points/transcripts` (the 2,000 genes, molecules outside cells kept, positions in µm). All table cells of the 5 sections matched (91-95% with identical counts); negative probes and false codes dropped (slide 23: 0.49 M and 0.84 M of 350 M molecules) |
| `stpuppeteer_kidney_leak00_seed1`, `_leak05_`, `_leak10_`, `_leak20_`, `_leak40_seed1` (simulations, with the true expression) | STpuppeteer simulation of Xenium (405 genes), with molecule positions | RNA simulated by A. Lederer with STpuppeteer (J. Sun, P. Kharchenko lab; [github.com/pkharchenko/STpuppeteer](https://github.com/pkharchenko/STpuppeteer); the commit used, `a591653`, is not public) on the real cells of the `xenium_human_kidney` crop (10x data, CC BY 4.0); simulations `rcccrop_leakage_<L>_seed1` (`tkirP8lcb7ke1p550000`, `PFHMusCrpIamuJoi0000`, `E7cGGxP44XKHiH2W0000`, `35sqLjLcjVmpHT1W0001`, `x1hwxJ3EVTLwWCjM0000`, README `1GI0GntiEAEaoO5N0000`); no licence stated for the simulation | `Y3IGGGphryhQwMC10000`, `Gz0xuX5iwK4Tqe6J0000`, `uCLNnsZZg8iPLCsX0000`, `uh3w8UCQa8z2JIyK0000`, `Olcacdbun2px0sTj0000` (`hackathon/spatial_denoising/stpuppeteer_kidney_leak<NN>_seed1.spatialdata.zarr`); seeds 2 and 3 (simulations `CBsmgx2Wqir7XIHP0000`, `7LICIb9p8jqXYewx0000`, ... in the script's `SIMULATIONS`), leakage 0, 5, 10, 20, 40%: seed 2 `ZuSf1oOAMB1nCRSu0000`, `adYmr2vbq8unM89x0000`, `yTWIgbwH3jxnqbf00000`, `4jKUsr3haU5I4qdZ0000`, `G26OqraJV15GMqBk0000`; seed 3 `7Gy9DhZy5wV4Hp010000`, `TIY5QPINlqyX2p870000`, `siSDYKbMnGABfvym0000`, `f2KqckC0Su5Omwaw0000`, `HKBonjK63f9yhUP90000` (`..._seed2`, `..._seed3`; made with `--seeds 2 3`, same checks) | [`scripts/create_resources/stpuppeteer_leakage_truth.py`](../scripts/create_resources/stpuppeteer_leakage_truth.py): `counts` as simulated (L = 0 to 40% of each cell's molecules counted in the cell they land in), plus `layers['true_mu']` = s_c * max(baseline_g + W_g . z_c, floor) from the stored simulation parameters (the expected count before Gamma-Poisson noise and leakage; checked against the counts), and `counts_without_leakage`. The molecule columns that give the answer away (`true_cell_id`, `is_leaked`, ...) are dropped. The simulation artifacts have no transform or run on LaminDB. `extra_layers: [true_mu]` keeps the truth in the crop for `scripts/run_benchmark/score_simulated_truth.py` |

### 2.3 Datasets of the STAGATE paper

The spatial datasets used by STAGATE (Dong & Zhang 2022, *Nat Commun*,
[10.1038/s41467-022-29439-6](https://doi.org/10.1038/s41467-022-29439-6)). Uploaded with
`scripts/upload_dataset.py` under `hackathon/spatial_denoising/`.

| Id (sections) | Assay | Source (paper, data, licence) | LaminDB uid | Code that made the file | Size |
|---|---|---|---|---|---|
| `visium_human_dlpfc` (12 sections, 3 donors; `section_id`) | Visium | Maynard et al. 2021, *Nat Neurosci*, [10.1038/s41593-020-00787-0](https://doi.org/10.1038/s41593-020-00787-0) (spatialLIBD). Filtered count matrices from the spatialLIBD S3 bucket (`https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/<sample>_filtered_feature_bc_matrix.h5`); spot positions, scale factors and the manual layer annotation (`10X/barcode_level_layer_map.tsv`) from [LieberInstitute/HumanPilot](https://github.com/LieberInstitute/HumanPilot), Artistic-2.0 | `ThYtD0vscGR9FMpP0001` | [`scripts/create_resources/convert_dlpfc.py`](../scripts/create_resources/convert_dlpfc.py): raw UMI counts, all genes with counts, spots with a layer label (L1-L6, WM) in `obs['cell_type']` (352 unlabelled spots dropped, as in STAGATE), duplicated gene symbols made unique, coordinates in µm (full-resolution pixels x 55 µm / spot diameter) | 47,329 spots x 25,595 genes |
| `slideseqv2_mouse_hippocampus` (1) | Slide-seqV2 | Stickels et al. 2021, *Nat Biotechnol*, [10.1038/s41587-020-0739-1](https://doi.org/10.1038/s41587-020-0739-1); puck 200115_08 of [SCP815](https://singlecell.broadinstitute.org/single_cell/study/SCP815). Files `Slide-seqV2_stickels2020highly_stickels2021highly_Slide-seqV2_Mouse_Hippocampus_Puck_200115_08_data_whole.h5ad` (counts) and `Slide-seqV2_stickels2020highly_palla2021squidpy_Slide-seqV2_Mouse_Cortex_data_whole.h5ad` (the squidpy version of the same puck, for the labels) of Zenodo [10.5281/zenodo.12785822](https://doi.org/10.5281/zenodo.12785822). Single Cell Portal terms ("unrestricted public view, redistribution and reuse"), as the other SCP data of section 2.1 | `dGGvJRO1URfV0EEY0000` | [`scripts/create_resources/convert_stagate.py`](../scripts/create_resources/convert_stagate.py) `slideseqv2_mouse_hippocampus`: the 41,786 beads of the squidpy version (at least 100 counts, cropped to the tissue; same bead positions), its bead labels `cluster` (A. Goeva and E. Macosko, third-party, method not documented) as `cell_type`, all genes with counts; coordinates in the authors' bead units (about 0.65 µm, not stated), as the openproblems-bio/datasets loader `zenodo/slideseqv2/mouse_hippocampus_puck` | 41,786 beads x 23,217 genes |
| `stereoseq_mouse_olfactory_bulb` (1), with molecule positions | Stereo-seq (cell bins) | Chen et al. 2022, *Cell*, [10.1016/j.cell.2022.04.003](https://doi.org/10.1016/j.cell.2022.04.003) (the adult mouse olfactory bulb section, "Dataset1_LiuLongQi_MouseOlfactoryBulb"); the copy STAGATE used, re-hosted by the SEDR authors in [JinmiaoChenLab/SEDR_analyses](https://github.com/JinmiaoChenLab/SEDR_analyses) (`data/Stero-seq.tar.gz`, `data/used_barcodes.txt`). **Licence not stated** (the repository has no licence; original data at CNGB, not checked) | `Xi6jjho01HA75hRs0000` | [`scripts/create_resources/convert_stagate.py`](../scripts/create_resources/convert_stagate.py) `stereoseq_mouse_olfactory_bulb`: the archive's `RNA_counts.tsv.gz` (the matrix STAGATE read) is not integer (values such as 1.5, totals below the molecule counts), so the counts are rebuilt from `Cell_GetExp_gene.txt` (UMI count per DNB, gene and segmented cell). The 19,109 cells of `used_barcodes.txt` (the in-tissue cells STAGATE used), cell centres from `position.tsv`, all genes with counts, coordinates in µm (500 nm DNB pitch). SpatialData store with `points/transcripts`: one point per UMI at its DNB, with `cell_id` (9.14 M; the counts per cell equal the table's). The file holds only DNBs inside segmented cells, so there are no molecules outside cells. No labels | 19,109 cells x 27,092 genes |
| `visium_mouse_brain_coronal_ff` (1) | Visium (fresh frozen) | 10x Genomics example dataset [Adult Mouse Brain Coronal Section 1 (fresh frozen)](https://www.10xgenomics.com/datasets/adult-mouse-brain-coronal-section-1-fresh-frozen-1-standard-1-1-0) (`V1_Adult_Mouse_Brain_Coronal_Section_1`, Space Ranger 1.1.0), no paper; CC BY 4.0. Not the sample of the hosted `mouse_brain_coronal` (an FFPE section) | `uprlRR2ZFbvRdogV0000` | [`scripts/create_resources/convert_tenx_visium.py`](../scripts/create_resources/convert_tenx_visium.py): raw UMI counts of the filtered matrix (all in-tissue spots), all genes with counts, duplicated gene symbols made unique, coordinates in µm (full-resolution pixels x 55 µm / spot diameter). No labels | 2,903 spots x 21,474 genes |
| `visium_mouse_brain_sagittal_posterior` (1) | Visium (fresh frozen) | 10x Genomics example dataset [Mouse Brain Serial Section 1 (Sagittal-Posterior)](https://www.10xgenomics.com/datasets/mouse-brain-serial-section-1-sagittal-posterior-1-standard-1-1-0) (`V1_Mouse_Brain_Sagittal_Posterior`, Space Ranger 1.1.0), no paper; CC BY 4.0 | `iGW8pQfnTMq2pAdG0000` | as above | 3,355 spots x 21,363 genes |
| `starmap_mouse_visual_cortex` (1) | STARmap (1,020 genes) | Wang et al. 2018, *Science*, [10.1126/science.aat5691](https://doi.org/10.1126/science.aat5691), experiment 20180505_BY3_1kgenes. The authors' Dropbox folder cited by STAGATE is deleted; the files STAGATE's tutorial reads (`STARmap_20180505_BY3_1k.h5ad` and `gt/Annotation_STARmap_20180505_BY3_1k.txt`) are re-hosted in Zenodo [10.5281/zenodo.10698912](https://doi.org/10.5281/zenodo.10698912) (X. M. Zhou), CC BY 4.0. That is the re-host's licence; the original data state none | `GPsP6FMhe1wJcaAI0000` | [`scripts/create_resources/convert_stagate.py`](../scripts/create_resources/convert_stagate.py) `starmap_mouse_visual_cortex`: integer counts as in the file (they match `Total_counts` of the annotation), the authors' cell types (`Annotation`, 16 types) as `cell_type`, the annotated layers (L1-L6, CC, HPC) as `layer`, coordinates as in the file (pixels, unit not stated). Smaller than a crop, so used whole | 1,207 cells x 1,020 genes |

Not added: Slide-seq (v1) mouse hippocampus (Rodriques et al. 2019, [SCP354](https://singlecell.broadinstitute.org/single_cell/study/SCP354),
pucks 180528_20/22/23). Its files can only be downloaded with a Single Cell Portal login (the API
returns 401 without one), no re-host was found on Zenodo, and its counts per bead are much lower than
Slide-seqV2 (the STAGATE paper notes the low sensitivity), so it would add little beside
`slideseqv2_mouse_hippocampus`.

The 12 DLPFC sections form a replicate group (`REPLICATE_GROUPS` in
`scripts/run_benchmark/run_test_local.sh`): per donor, two pairs of directly adjacent sections, the
pairs 300 µm apart.

### 2.4 Imaging datasets with molecule positions (resolVI and Proseg papers)

Datasets added for the methods that use molecule positions (Proseg, DenoIST) and those built for
imaging data (resolVI). Each is a SpatialData store with `tables/table` (raw counts in
`layers['counts']`, cell centres in µm in `obsm['spatial']`, `obs['cell_id']`) and
`points/transcripts` (`x`, `y` in µm, `feature_name`, `cell_id`, empty for molecules in no cell).
Uploaded through `scripts/upload_dataset.py` (transform `Q143wsJoS4eS0000`). The match rate is the
share of table counts that the molecules assigned to the same cell and gene reproduce.

Datasets used by the papers: resolVI (Ergen and Yosef 2026,
[10.1038/s41592-026-03212-9](https://doi.org/10.1038/s41592-026-03212-9)) used (data availability statement of the published paper) the 10x Xenium mouse
brain demo, the Vizgen MERSCOPE FFPE liver cancer showcase, the NanoString CosMx human liver dataset
and a MERFISH mouse colitis time course (Dryad 10.5061/dryad.rjdfn2zh3). The Proseg preprint
(Jones et al., bioRxiv 2024; *Nat Methods* 2025, [10.1038/s41592-025-02697-0](https://doi.org/10.1038/s41592-025-02697-0))
used the Vizgen MERSCOPE FFPE immuno-oncology lung cancer release, the NanoString CosMx NSCLC
dataset (He et al. 2022), the 10x Xenium FFPE human lung cancer preview and the authors' Xenium
clear cell renal carcinoma data (figshare 10.6084/m9.figshare.25685961, transcripts only; the
complete Xenium output is in 10.6084/m9.figshare.29886158, added as `xenium_human_renal_cancer`); the
published version could not be read here. The Xenium breast cancer section is in neither list; it is added as a
widely used public Xenium dataset with cell types.

| Id | Assay | Source (paper, data, licence) | LaminDB uid and key | Processing |
|---|---|---|---|---|
| `xenium_human_breast_cancer` | Xenium (313 genes) | Janesick et al. 2023, *Nat Commun*, [10.1038/s41467-023-43458-x](https://doi.org/10.1038/s41467-023-43458-x); 10x Genomics preview data [FFPE Human Breast using the Entire Sample Area](https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast), replicate 1 (`Xenium_FFPE_Human_Breast_Cancer_Rep1`: `cell_feature_matrix.h5`, `cells.parquet`, `transcripts.parquet`), CC BY 4.0; cell types from the paper's `Cell_Barcode_Type_Matrices.xlsx`, sheet "Xenium R1 Fig1-5 (supervised)" | `NVjWMDVS5tktgT4U0000`, `hackathon/spatial_denoising/xenium_human_breast_cancer.spatialdata.zarr` | [`scripts/create_resources/xenium_transcripts.py`](../scripts/create_resources/xenium_transcripts.py) `--dataset breast`: a square of 50,000 of the 167,780 cells around the centre (x 1,088-4,542, y 862-4,317 µm). The 313 genes; molecules with quality value >= 20, of the kept cells and those in no cell inside the square (10.7 M, 0.62 M outside cells). Dropped from the molecules: 27,215 negative control probes, 29,842 negative control codewords, 107,260 blank codewords, 40,231 antisense control probes, and 8.0 M molecules of the genes with quality value < 20. Match: the molecules reproduce the table exactly (all 167,780 cells, every cell and gene equal, 32.1 M counts) |
| `xenium_human_lung_cancer` | Xenium (377 genes), multimodal cell segmentation | 10x Genomics preview data [FFPE Human Lung Cancer with Xenium Multimodal Cell Segmentation](https://www.10xgenomics.com/datasets/preview-data-ffpe-human-lung-cancer-with-xenium-multimodal-cell-segmentation-1-standard) (`Xenium_V1_humanLung_Cancer_FFPE`, Xenium Onboard Analysis 2.0: `cell_feature_matrix.h5`, `cells.parquet`, `transcripts.parquet`, `analysis.tar.gz`), CC BY 4.0; used in the Proseg paper. No paper of its own and no cell types: the 10x graph-based clusters are kept as `obs['cluster_10x']` (`label_column`) | `rN3S4cbqWNNCBmWz0000`, `hackathon/spatial_denoising/xenium_human_lung_cancer.spatialdata.zarr` | [`scripts/create_resources/xenium_transcripts.py`](../scripts/create_resources/xenium_transcripts.py) `--dataset lung`: a square of 50,000 of the 162,254 cells around the centre (x 4,154-7,219, y 617-3,683 µm). The 377 genes; molecules with quality value >= 20, of the kept cells and those in no cell inside the square (3.5 M, 0.46 M outside cells). Dropped from the molecules: 3,555 negative control probes, 5,877 negative control codewords, 14,878 unassigned codewords, and 1.5 M molecules of the genes with quality value < 20. Match: the molecules reproduce the table exactly (all 162,254 cells, 9.2 M counts) |
| `xenium_mouse_brain_coronal` | Xenium (248-gene mouse brain panel) | 10x Genomics demo data [Fresh Frozen Mouse Brain for Xenium Explorer Demo](https://www.10xgenomics.com/datasets/fresh-frozen-mouse-brain-for-xenium-explorer-demo-1-standard) (`Xenium_V1_FF_Mouse_Brain_Coronal`, Xenium Onboard Analysis 1.0.2: `cell_feature_matrix.h5`, `cells.parquet`, `transcripts.parquet`, `analysis.tar.gz`), CC BY 4.0; the Xenium section of the resolVI paper (130,870 cells). A different section from the hosted `mouse_brain_xenium` (replicate 1 of the multi-section data). The resolVI cell types (Dryad [10.5061/dryad.z08kprrqd](https://doi.org/10.5061/dryad.z08kprrqd), CC0) could not be downloaded without a Dryad login, so the 10x graph-based clusters are kept as `obs['cluster_10x']` | `8HPjGWS0pxD8Y9JS0000`, `hackathon/spatial_denoising/xenium_mouse_brain_coronal.spatialdata.zarr` | [`scripts/create_resources/xenium_transcripts.py`](../scripts/create_resources/xenium_transcripts.py) `--dataset mouse_brain`: a square of 50,000 cells around the centre (x 2,773-7,101, y 1,437-5,766 µm). The 248 genes; molecules with quality value >= 20, of the kept cells and those in no cell inside the square (13.2 M, 0.61 M outside cells). Dropped from the molecules: 29,785 negative control probes, 25,010 negative control codewords, 140,027 blank codewords, and 7.8 M molecules of the genes with quality value < 20. Match: the molecules reproduce the table exactly (all 130,870 cells, 32.8 M counts) |
| `xenium_human_lung_fibrosis` (4: `VUHD069`, `VUHD095`, `VUILD91MA`, `VUILD102MA`) | Xenium (343 genes) | Vannan et al. 2025, *Nat Genet*, [10.1038/s41588-025-02080-x](https://doi.org/10.1038/s41588-025-02080-x); GEO [GSE250346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346), samples GSM7990537 (VUHD069) and GSM7990538 (VUHD095), unaffected donors, and GSM7990556 (VUILD91MA) and GSM7990542 (VUILD102MA), more affected tissue of two IPF patients: from each `GSM..._output-XETG...tar.gz`, `outs/cell_feature_matrix.h5`, `cells.parquet`, `transcripts.parquet` and the 10x graph-based clusters (Xenium Onboard Analysis 1.1.0.2, relabelled with the corrected gene panel by Xenium Ranger 1.7.0.2). No licence stated (public, no login). Other samples of the study than the hosted `vannan2025_lung_xenium` (VUHD116A). The authors' cell types are only in a large Seurat object and are not used; the 10x clusters are kept as `obs['cluster_10x']` (`label_column`) | `G6qDYtNjhQmBn4M40000`, `hackathon/spatial_denoising/xenium_human_lung_fibrosis.spatialdata.zarr` (139 MB) | [`scripts/create_resources/xenium_sections.py`](../scripts/create_resources/xenium_sections.py) `--dataset lung_fibrosis`: per sample a square of up to 14,000 cells around the centre (of 23,758, 12,578 (all kept), 26,396 and 34,750 cells; 54,578 in all), cell ids prefixed with the sample. The 343 genes; molecules with quality value >= 20, of the kept cells and those in no cell inside the squares (11.4 M, 0.28 M outside cells), with `section_id`. Per cell, the negative control probe, negative control codeword and unassigned codeword counts (`obs['n_neg_control_probe']`, `n_neg_control_codeword`, `n_unassigned_codeword`), `cell_area` and `nucleus_area`. Dropped from the molecules (4 samples): 15,620 negative control probes, 30,260 negative control codewords, 96,061 unassigned codewords, and 5.8 M molecules of the genes with quality value < 20. Match: the molecules reproduce the table exactly in every sample (all cells, every cell and gene equal, 22.1 M counts). The 4 crops form the replicate group `xenium_human_lung_fibrosis` |
| `xenium_human_renal_cancer` (4: `tumor1_region4`, `tumor2_region4`, `tumor3_region1`, `tumor4_region1`) | Xenium (380 genes: 10x breast panel and 100 custom genes) | The authors' clear-cell renal cell carcinoma data of the Proseg paper (Jones et al. 2025, *Nat Methods*, [10.1038/s41592-025-02697-0](https://doi.org/10.1038/s41592-025-02697-0)): figshare [10.6084/m9.figshare.29886158](https://doi.org/10.6084/m9.figshare.29886158) "Xenium Renal Cell Carcinoma Unprocessed" (folder `xenium-rcc-unprocessed/<region>/`: `cell_feature_matrix.h5`, `cells.csv.gz`, `transcripts.csv.gz`, the original Xenium segmentation; md5 checked). Four patients, tumour and adjacent tissue, 15 regions; one region per patient is used. No licence stated (figshare `license` empty; public, no login). No labels | `EqiyBBIPi2B1pMyd0000`, `hackathon/spatial_denoising/xenium_human_renal_cancer.spatialdata.zarr` (128 MB) | [`scripts/create_resources/xenium_sections.py`](../scripts/create_resources/xenium_sections.py) `--dataset renal_cancer`: per region a square of 14,000 cells around the centre (of 19,351, 24,809, 95,241 and 119,569 cells; 56,000 in all), cell ids prefixed with the region. The 380 genes; molecules with quality value >= 20, of the kept cells and those in no cell inside the squares (10.5 M, 0.18 M outside cells), with `section_id`. Per cell, the negative control probe, negative control codeword and unassigned codeword counts (`obs['n_neg_control_probe']`, `n_neg_control_codeword`, `n_unassigned_codeword`), `cell_area` and `nucleus_area`. Dropped from the molecules (4 regions): 29,477 negative control probes, 43,994 negative control codewords, 91,421 blank codewords, and 10.5 M molecules of the genes with quality value < 20. Match: the molecules reproduce the table exactly in every region (all cells, every cell and gene equal, 50.8 M counts). The 4 crops form the replicate group `xenium_human_renal_cancer` |
| `cosmx_human_liver` (2: `normal`, `cancer`) | CosMx SMI (1,000 genes, Human Universal Cell Characterization panel), with molecule positions | Bruker Spatial Biology (NanoString) [CosMx SMI Human Liver FFPE Dataset](https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/human-liver-rna-ffpe-dataset/), the CosMx data of resolVI: one normal liver and one hepatocellular carcinoma section. The page's "All Data Files" button opens, without a form, `https://smi-public.objects.liquidweb.services/NormalLiverFiles.zip` (375 GB) and `LiverCancerFiles.zip` (502 GB); only the needed members are read by HTTP range requests (FOV positions, per-FOV cell stats and molecule tables of the selected FOVs, 14 GB). No licence stated (the form-gated Seurat and TileDB files, which have the cell types, are not used) | `Gud5JKM4CwlKLabA0000`, `hackathon/spatial_denoising/cosmx_human_liver.spatialdata.zarr` (1.1 GB) | [`cosmx_liver_transcripts.py`](../scripts/create_resources/cosmx_liver_transcripts.py): a central block of whole FOVs per section (42 of 304 FOVs, 50,235 cells, normal; 44 of 383 FOVs, 50,753 cells, cancer); counts are the cells' molecules per gene (100,988 cells x 1,000 genes, 78.2 M counts), so the match rate is 1 by construction; checks: per-FOV molecule totals equal `total_unambiguous_complete_calls.csv` for every FOV, molecule centroids within 1.2 µm (median) of the cell centres. FOV placement: x = local x * 0.12028 µm - stage X, y = local y * 0.12028 µm + stage Y (the only axis orientation with molecule density continuous across FOV borders). 88.0 M gene molecules kept (9.7 M outside cells). Negative probes (10 targets; 57,368 molecules) and false codes (187 targets; 136,516) dropped, counted per cell in `obs['n_neg_probe']`, `obs['n_false_code']` and in total in `molecule_stats`. No cell types |
| `atera_human_cervical_cancer` | Atera WTA (18,028 genes, whole transcriptome), with molecule positions | 10x Genomics preview data [Atera WTA FFPE Human Cervical Cancer](https://www.10xgenomics.com/datasets/atera-wta-ffpe-human-cervical-cancer), no paper; CC BY 4.0. Preview data: 10x may replace the files with the final workflow's output | `gAt4s58zvNBy2tpU0000`, `hackathon/spatial_denoising/atera_human_cervical_cancer.spatialdata.zarr`; the 89 GB 10x bundle is registered by URL as `XWleDFR0pEufJMPy0000` and recorded as the upload's input | [`scripts/create_test_resources/atera_cervical_cancer.py`](../scripts/create_test_resources/atera_cervical_cancer.py) (S. Drobysheva, #54): a crop of 3,000 cells read from the bundle with HTTP range requests; molecules (qv >= 20) assigned to cells with 10x's cell mask, match rate 100% (0 differences in 4.76M counts); labels `cluster_10x` (10x graph-based clusters) |

Not added (no download without a login or a registration form):

- NanoString (now Bruker) CosMx NSCLC (He et al. 2022, Proseg): each file's page (e.g.
  brukerspatialbiology.com/resources/smi-ffpe-dataset-lung6-data/) shows the download link only after
  a registration form ("Please complete this form to access the requested resource"), checked
  2026-12-11. The CosMx human liver (resolVI) has an ungated download and was added as
  `cosmx_human_liver`.
- Vizgen MERSCOPE FFPE showcase (immuno-oncology lung cancer for Proseg, liver cancer for resolVI;
  bucket `vz-ffpe-showcase`): the Vizgen page links only to the Google Cloud console (sign-in);
  anonymous listing and reading of the bucket fail (HTTP 401/403, "Anonymous caller does not have
  storage.objects.get access"), checked 2026-12-11. The same holds for the Vizgen Mouse Brain
  Receptor Map (bucket `public-datasets-vizgen-merfish`, DenoIST).
- resolVI's MERFISH mouse colitis data (Dryad 10.5061/dryad.rjdfn2zh3, CC0, and the processed
  files in 10.5061/dryad.z08kprrqd): no molecule positions in the files the paper used, and Dryad
  downloads need a login (file downloads through the API return HTTP 401 "must have current bearer
  token", checked 2026-12-11).

Labels used (`label_column` in `crop_datasets.yaml`): the uploads' `cell_type` where present (for the
Xenium breast cancer, the paper's supervised cell types), `cluster_10x` (10x graph-based clusters) for the Xenium lung cancer, lung fibrosis and mouse brain coronal section,
`annotation` for the Stereo-seq mouse embryo, `spatial_domain` (expert or pathology regions, not cell
types) for SpaMosaic and Greenwald, and the 10x clustering `cluster_10x_rna` for the kidney. The DLPFC `cell_type` holds the manual cortical layers (regions, not cell types).

### 2.5 Datasets of the MIST and DenoIST papers

The datasets that MIST (Wang et al. 2022, *Nat Commun*, [10.1038/s41467-022-34567-0](https://doi.org/10.1038/s41467-022-34567-0),
Supplementary Table 1) and DenoIST (Kwok et al. 2025, bioRxiv, [10.1101/2025.11.13.688387](https://doi.org/10.1101/2025.11.13.688387),
Table 1) used. The 10x Genomics Visium datasets were converted with
[`scripts/create_resources/tenx_visium_mist.py`](../scripts/create_resources/tenx_visium_mist.py) from the
Space Ranger files of `https://cf.10xgenomics.com/samples/spatial-exp/<version>/<sample>/`, and uploaded
on 2026-12-11 with [`scripts/create_resources/upload_mist_denoist.sh`](../scripts/create_resources/upload_mist_denoist.sh)
through `scripts/upload_dataset.py`. The conversion keeps the filtered matrix (spots under tissue),
"Gene Expression" features, raw UMI counts, spots and genes with counts, and the spot centres in
full-resolution image pixels. `cell_type` is the Space Ranger graph-based clustering
(`analysis/clustering/graphclust`), not a cell type annotation. Keys are
`hackathon/spatial_denoising/<id>.anndata.zarr`.

| Id (sections) | Assay | Source (10x Genomics dataset page) | Paper | Licence | LaminDB uid | Size |
|---|---|---|---|---|---|---|
| `visium_human_breast_cancer_block_a` (2: `section_1`, `section_2`) | Visium v1, fresh frozen | [Block A Section 1](https://www.10xgenomics.com/datasets/human-breast-cancer-block-a-section-1-1-standard-1-1-0), [Section 2](https://www.10xgenomics.com/datasets/human-breast-cancer-block-a-section-2-1-standard-1-1-0) (`1.1.0/V1_Breast_Cancer_Block_A_Section_{1,2}`) | MIST (HBCB1, HBCB2) | CC BY 4.0 | `m50wJgV9a2SMcY9L0000` | 3,798 + 3,987 spots x 26,274 genes |
| `visium_human_prostate_acinar_carcinoma` | Visium for FFPE (probes) | [Prostate Cancer, Acinar Cell Carcinoma (FFPE)](https://www.10xgenomics.com/datasets/human-prostate-cancer-acinar-cell-carcinoma-ffpe-1-standard) (`1.3.0/Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma`) | MIST (HPCACCF) | CC BY 4.0 | `flRwyggpwR9qbxmF0000` | 3,043 x 17,350 |
| `visium_human_prostate_adenocarcinoma` | Visium for FFPE (probes) | [Prostate Cancer, Adenocarcinoma with Invasive Carcinoma (FFPE)](https://www.10xgenomics.com/datasets/human-prostate-cancer-adenocarcinoma-with-invasive-carcinoma-ffpe-1-standard-1-3-0) (`1.3.0/Visium_FFPE_Human_Prostate_Cancer`) | MIST (HPCA) | CC BY 4.0 | `D55Ea7YP0qDKUWbp0000` | 4,371 x 16,907 |
| `visium_human_breast_idc_cd3` | Visium v1, fresh frozen | [Invasive Ductal Carcinoma Stained With Fluorescent CD3 Antibody](https://www.10xgenomics.com/datasets/invasive-ductal-carcinoma-stained-with-fluorescent-cd-3-antibody-1-standard-1-2-0) (`1.2.0/V1_Human_Invasive_Ductal_Carcinoma`) | MIST (HIDC) | CC BY 4.0 | `sE3Niwv91OJyLjZa0000` | 4,727 x 23,678 |
| `visium_human_ovarian_cancer` | Visium v1, fresh frozen | [Ovarian Cancer: Whole Transcriptome Analysis](https://www.10xgenomics.com/datasets/human-ovarian-cancer-whole-transcriptome-analysis-stains-dapi-anti-pan-ck-anti-cd-45-1-standard-1-2-0) (`1.2.0/Parent_Visium_Human_OvarianCancer`) | MIST (HOC) | CC BY 4.0 | `3yh0N5vNfg5QYrkZ0000` | 3,493 x 24,019 |
| `visium_human_glioblastoma` | Visium v1, fresh frozen | [Glioblastoma: Whole Transcriptome Analysis](https://www.10xgenomics.com/datasets/human-glioblastoma-whole-transcriptome-analysis-1-standard-1-2-0) (`1.2.0/Parent_Visium_Human_Glioblastoma`) | MIST (HG) | CC BY 4.0 | `lS2zSrr4i74NpFNm0000` | 3,468 x 25,281 |
| `visium_human_colorectal_cancer_wta` | Visium v1, fresh frozen | [Colorectal Cancer: Whole Transcriptome Analysis](https://www.10xgenomics.com/datasets/human-colorectal-cancer-whole-transcriptome-analysis-1-standard-1-2-0) (`1.2.0/Parent_Visium_Human_ColorectalCancer`) | MIST (HCC) | CC BY 4.0 | `eULALB1U8tVXYt9M0000` | 3,138 x 23,233 |
| `visium_human_breast_dcis_ffpe` | Visium for FFPE (probes) | [Breast Cancer: Ductal Carcinoma In Situ, Invasive Carcinoma (FFPE)](https://www.10xgenomics.com/datasets/human-breast-cancer-ductal-carcinoma-in-situ-invasive-carcinoma-ffpe-1-standard-1-3-0) | MIST (HBCDC) | CC BY 4.0 | `BoLj50EyZ7nTpmz30000` (`spatial/tenx_visium/visium/human_breast_cancer_2/dataset.spatialdata.zarr`, openproblems-bio/datasets `tenx_visium.py`; spots with < 200 genes, genes in < 50 spots and mitochondrial genes removed) | at most 2,518 spots x 13,311 genes; no labels |
| `xenium_mouse_brain_rep1` | Xenium (248-gene mouse brain panel), with molecule positions | [Fresh Frozen Mouse Brain Replicate 1](https://www.10xgenomics.com/datasets/fresh-frozen-mouse-brain-replicates-1-standard) | DenoIST (Table 1) | CC BY 4.0 | `8GgB2WDltDsOEvJ90000` (`spatial/tenx_xenium/xenium/mouse_brain_rep1/dataset.spatialdata.zarr`, openproblems-bio/datasets `tenx_xenium.py`; whole section, `points/transcripts` in µm with a scale of 4.7059 to the table's pixel coordinates) | 162,033 cells x 248 genes; no labels. The hosted test dataset `mouse_brain_xenium` is a smaller crop of the same section |
| `xenium_mouse_brain_rep2` | Xenium (248-gene mouse brain panel), with molecule positions | [Fresh Frozen Mouse Brain Replicate 2](https://www.10xgenomics.com/datasets/fresh-frozen-mouse-brain-replicates-1-standard) (same 10x example dataset as replicate 1) | not used by the papers; added as a replicate of `xenium_mouse_brain_rep1` | CC BY 4.0 | `QpmnOKmJhMKKrAoT0000` (`spatial/tenx_xenium/xenium/mouse_brain_rep2/dataset.spatialdata.zarr`, openproblems-bio/datasets `tenx_xenium.py`; as replicate 1) | 154,654 cells x 248 genes; no labels; the crop has 2,500 cells and 903,414 molecules |
| `xenium_mouse_brain_rep3` | Xenium (248-gene mouse brain panel), with molecule positions | [Fresh Frozen Mouse Brain Replicate 3](https://www.10xgenomics.com/datasets/fresh-frozen-mouse-brain-replicates-1-standard) | as replicate 2 | CC BY 4.0 | `Tep8GBCt3VloV3u70000` (`spatial/tenx_xenium/xenium/mouse_brain_rep3/dataset.spatialdata.zarr`, as replicate 1) | 158,047 cells x 248 genes; no labels; the crop has 2,500 cells and 855,709 molecules |
| `st_mouse_brain_alzheimer` (2: `B06_E1`, `N06_D2`) | Spatial Transcriptomics (ST, 100 µm spots) | Chen et al. 2020, *Cell*, [10.1016/j.cell.2020.06.038](https://doi.org/10.1016/j.cell.2020.06.038); GEO [GSE152506](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152506), `GSE152506_raw_counts.txt.gz`; converted with [`st_mouse_alzheimer.py`](../scripts/create_resources/st_mouse_alzheimer.py): empty values set to 0, coordinates are the array positions times 200 µm | MIST (MouseWT = B06_E1, C57Bl/6J; MouseAD = N06_D2, App NL-G-F; both 12 months) | not stated (GEO) | `GztNAnCEoiAi9ga80000` | 958 + 958 spots x 41,128 genes; no labels |
| `st_human_melanoma` (8: `mel1_rep1` to `mel4_rep2`) | Spatial Transcriptomics (ST, 100 µm spots) | Thrane et al. 2018, *Cancer Res*, [10.1158/0008-5472.CAN-18-0747](https://doi.org/10.1158/0008-5472.CAN-18-0747); the authors' files on Zenodo, [10.5281/zenodo.8215682](https://doi.org/10.5281/zenodo.8215682), `Thrane_et_al_2018_CAN_RES.zip` (plain download), `Count_data/ST_mel*_counts.tsv`; converted with [`st_human_melanoma.py`](../scripts/create_resources/st_human_melanoma.py): genes matched by Ensembl id (missing = 0), coordinates are the array positions times 200 µm; uploaded 2026-12-11 | MIST (melanoma; 4 patients, 2 replicate sections each) | CC BY 4.0 (Zenodo record) | `KVEiVTKb4npBCrj90000` | 2,345 spots (212 to 383 per section) x 20,648 genes; no labels. Replicate groups `st_human_melanoma_mel1` to `_mel4` (one per patient) |

The three replicates and `xenium_mouse_brain_coronal` (section 2.4; another 10x fresh frozen
coronal section with the same 248-gene panel) form the replicate group `xenium_mouse_brain`
(`REPLICATE_GROUPS` in `scripts/run_benchmark/run_test_local.sh`). Each table of the
openproblems-bio/datasets stores also has the negative control counts per cell
(`obs['control_probe_counts']`, `obs['control_codeword_counts']`), which the crops do not keep.

Other datasets of the two papers:

- MIST's melanoma (Thrane et al. 2018) and prostate (Berglund et al. 2018) ST datasets: the paper
  downloaded them from spatialtranscriptomicsresearch.org, which is offline (the Wayback Machine
  has only a parked page). The melanoma data are on Zenodo (10.5281/zenodo.8215682, CC BY 4.0) and
  were added as `st_human_melanoma`. For the prostate data no copy was found (Zenodo, figshare and
  GitHub searches, 2026-12-11).
- MIST's DLPFC (spatialLIBD): added with the STAGATE datasets (`hackathon/spatial_denoising/visium_human_dlpfc.anndata.zarr`).
- DenoIST's Xenium human breast cancer (Janesick et al. 2023) is `xenium_human_breast_cancer`
  (section 2.4). Its MERSCOPE mouse brain (Vizgen Mouse Brain Receptor Map,
  info.vizgen.com/mouse-brain-data): the files are in a Google Cloud bucket that needs a sign-in
  (anonymous reads fail, checked 2026-12-11), so it is not added. The Xenium human lung fibrosis data (Vannan et al. 2025, GEO GSE250346, licence not stated) is the hosted test
  dataset `vannan2025_lung_xenium` (one sample); four other samples are `xenium_human_lung_fibrosis` (section 2.4).
- DenoIST's CosMx mouse brain (Bruker/NanoString FFPE hemisphere): every file page is behind a
  registration form (rechecked 2026-12-11), so it is not added.
- The DenoIST reproducibility record (Zenodo 10.5281/zenodo.17595028, CC BY 4.0) holds container
  images and DenoIST outputs of the lung data, no new input data.

### 2.6 Simulations with a known true expression (STpuppeteer and scDesign3)

Simulated datasets for the simulated-truth boards (`results/latest/simulated_truth/`, `score_boards.py --truth true_mu`),
not the main boards. Each simulation is made on the cells or spots of a crop of a real dataset (the 2,500-cell crop
that `crop_datasets.py` makes, so positions and cell types are real) and keeps the true expression in
`layers['true_mu']` (`extra_layers: [true_mu]` keeps it in the benchmark's crop). The crop's `assay` is the base
dataset's; `uns['dataset_simulator']` and `uns['dataset_base']` name the simulator and the base. Ids:
`stpuppeteer_<base>_leak<L>_seed<s>` and `scdesign3_<base>_seed<s>`. The licence status is the base dataset's.

- **STpuppeteer** ([github.com/pkharchenko/STpuppeteer](https://github.com/pkharchenko/STpuppeteer), public commit
  `d2110ff59bf1`, MIT licence), on six imaging datasets with molecule positions:
  [`scripts/create_resources/stpuppeteer_tissues.py`](../scripts/create_resources/stpuppeteer_tissues.py). One
  nucleus per real cell (a disc at its position), cells grown by STpuppeteer (Voronoi-clipped); 10 expression
  programs fitted by NMF to the real counts, with each cell type's mean and spread of program activity; the
  dispersion of the kidney simulations. Leakage 0, 10 and 20%: that share of each cell's molecules is moved
  outside it (within one cell radius) and counted in the cell it lands in, or in none. `true_mu` = s_c *
  max(b + W_g . z_c, floor), the expected count of the cell's own molecules before Gamma-Poisson noise and
  leakage. Checked per simulation: STpuppeteer's counts reproduce exactly from `true_mu` and the seed; counts /
  `true_mu` 0.997-1.003; the log-count correlation with `true_mu` within 0.002 of a fresh Gamma-Poisson draw;
  at leakage 0 the observed counts equal the draw; the moved share equals the level (within 0.001), and every
  molecule is accounted for (stayed, counted in another cell, in no cell). `counts_without_leakage` (the own
  molecules that stayed) is kept in the upload, not in the crop. Molecule columns that give the answer away
  (source cell, its type, whether it moved, nucleus overlap) are dropped; `cell_id` of a molecule is the cell
  it lies in or `UNASSIGNED`.
- **scDesign3** (Song et al. 2024, *Nat Biotechnol*, [10.1038/s41587-023-01772-1](https://doi.org/10.1038/s41587-023-01772-1);
  [github.com/SONGDONGYUAN1994/scDesign3](https://github.com/SONGDONGYUAN1994/scDesign3) version 1.7.6, MIT licence),
  on five spot or sequencing-based datasets: [`scripts/create_resources/scdesign3_spatial.py`](../scripts/create_resources/scdesign3_spatial.py)
  with [`scdesign3_fit.R`](../scripts/create_resources/scdesign3_fit.R). The 500 genes with the most counts; per
  gene a negative binomial GAM, mu ~ cell_type + s(x, y, bs = "gp", k = 50), and a Gaussian copula; counts drawn
  by `simu_new()` on the same spots (one draw per seed; the fit does not depend on the seed). `true_mu` is the
  fitted mean (`extract_para()$mean_mat`). Checked: counts / `true_mu` within 1% overall and per gene (median),
  and the log-count correlation with `true_mu` within 0.02 of a fresh negative binomial draw (0.0004-0.018). Spillover comes from
  the benchmark's own `_spillover20` versions.

| Simulator | Base dataset (crop, LaminDB uid of the base) | Simulations (`hackathon/spatial_denoising/<id>.{spatialdata,anndata}.zarr`, uid) |
|---|---|---|
| STpuppeteer | `xenium_mouse_brain_coronal` (`8HPjGWS0pxD8Y9JS0000`): Xenium, mouse brain (248 genes) | `stpuppeteer_xenium_mouse_brain_leak00_seed1` `zlyrORwnbB6yf6Ph0000`, `stpuppeteer_xenium_mouse_brain_leak00_seed2` `oQevYCGPGcNKlvzy0000`, `stpuppeteer_xenium_mouse_brain_leak10_seed1` `qQh7qgaVTRNsRFOU0000`, `stpuppeteer_xenium_mouse_brain_leak10_seed2` `ZQLtlVmPmjHLJ2cL0000`, `stpuppeteer_xenium_mouse_brain_leak20_seed1` `Ubeic09B2UAgoqvJ0000`, `stpuppeteer_xenium_mouse_brain_leak20_seed2` `MhoAPbRBRpQeYxwk0000` |
| STpuppeteer | `xenium_human_lung_fibrosis_vuild91ma` (`G6qDYtNjhQmBn4M40000`): Xenium, human lung, IPF sample VUILD91MA (343 genes) | `stpuppeteer_xenium_lung_fibrosis_leak00_seed1` `RPhrlhEJCi3GoKCx0000`, `stpuppeteer_xenium_lung_fibrosis_leak00_seed2` `ObYXy59K2boUt52K0000`, `stpuppeteer_xenium_lung_fibrosis_leak10_seed1` `3a2KFCRW2KvOu9OC0000`, `stpuppeteer_xenium_lung_fibrosis_leak10_seed2` `VOpoJ0A889NOM43r0000`, `stpuppeteer_xenium_lung_fibrosis_leak20_seed1` `hutgxrTCfhkJkoeb0000`, `stpuppeteer_xenium_lung_fibrosis_leak20_seed2` `ItvB7i5DvyjpPoaD0000` |
| STpuppeteer | `xenium_human_breast_cancer` (`NVjWMDVS5tktgT4U0000`): Xenium, human breast cancer (313 genes) | `stpuppeteer_xenium_breast_cancer_leak00_seed1` `4IwqyZLGHTryd4nD0000`, `stpuppeteer_xenium_breast_cancer_leak00_seed2` `GNP2taY0AtKZprUp0000`, `stpuppeteer_xenium_breast_cancer_leak10_seed1` `VnZDkopP8aqtNkmb0000`, `stpuppeteer_xenium_breast_cancer_leak10_seed2` `KX3pj5s6VbYcXNej0000`, `stpuppeteer_xenium_breast_cancer_leak20_seed1` `s28uXsROvlYVi3oA0000`, `stpuppeteer_xenium_breast_cancer_leak20_seed2` `LL4JN20WZ5KPHEZU0000` |
| STpuppeteer | `cosmx_human_liver_normal` (`Gud5JKM4CwlKLabA0000`): CosMx, normal human liver (1,000 genes; 12 k-means types) | `stpuppeteer_cosmx_liver_leak00_seed1` `4WxUtZeJAswpxt1Q0000`, `stpuppeteer_cosmx_liver_leak00_seed2` `0JnPyoWRztSLE1qS0000`, `stpuppeteer_cosmx_liver_leak10_seed1` `Rz5qpzYq8GSyQCe00000`, `stpuppeteer_cosmx_liver_leak10_seed2` `rGFoOokjMAQ92NfN0000`, `stpuppeteer_cosmx_liver_leak20_seed1` `GwX92WfRW42pnpyg0000`, `stpuppeteer_cosmx_liver_leak20_seed2` `dPEC9fK4jDGa3qCX0000` |
| STpuppeteer | `cosmx_colorectal_cancer_210` (`vuDSjWB02UK0RMsX0001`): CosMx, human colorectal cancer section 210 (2,000 genes) | `stpuppeteer_cosmx_colorectal_leak00_seed1` `GE8d4Fm6rAnED2430000`, `stpuppeteer_cosmx_colorectal_leak00_seed2` `Ov1rnWQkIqamVDOs0000`, `stpuppeteer_cosmx_colorectal_leak10_seed1` `PJHANzOA2JYhiGqO0000`, `stpuppeteer_cosmx_colorectal_leak10_seed2` `mAvrgC7Igz33EHub0000`, `stpuppeteer_cosmx_colorectal_leak20_seed1` `e2J4pAmYmQRzJ9uZ0000`, `stpuppeteer_cosmx_colorectal_leak20_seed2` `HJhPUkSOVpBKZJra0000` |
| STpuppeteer | `merfish_human_cortex` (`c5VLdPK7geTkuIRl0000`): MERFISH, human cortex (250 genes) | `stpuppeteer_merfish_human_cortex_leak00_seed1` `OPN8gr9eRTBftF4T0000`, `stpuppeteer_merfish_human_cortex_leak00_seed2` `Ws7Ti2leGELbnTG10000`, `stpuppeteer_merfish_human_cortex_leak10_seed1` `izlkzWIYSP7jEPS40000`, `stpuppeteer_merfish_human_cortex_leak10_seed2` `5XWg2OdhwCCzhl6V0000`, `stpuppeteer_merfish_human_cortex_leak20_seed1` `BuKYRHMYhYKJZdwH0000`, `stpuppeteer_merfish_human_cortex_leak20_seed2` `6vJxMqKKTQUvPAWS0000` |
| scDesign3 | `visium_human_dlpfc_151673` (`ThYtD0vscGR9FMpP0001`): Visium, human DLPFC section 151673 | `scdesign3_visium_dlpfc_seed1` `zTnxSU2IcJLDDM1n0000`, `scdesign3_visium_dlpfc_seed2` `xPhf4cB6SuwixxYz0000` |
| scDesign3 | `visium_human_colorectal_cancer_wta` (`eULALB1U8tVXYt9M0000`): Visium, human colorectal cancer | `scdesign3_visium_colorectal_cancer_seed1` `9hmcacRHq7esgMts0000`, `scdesign3_visium_colorectal_cancer_seed2` `X1qXNsG2SOSeYqG10000` |
| scDesign3 | `slideseqv2_mouse_hippocampus` (`dGGvJRO1URfV0EEY0000`): Slide-seqV2, mouse hippocampus | `scdesign3_slideseqv2_hippocampus_seed1` `wfwcdafM4fOPl5Cf0000`, `scdesign3_slideseqv2_hippocampus_seed2` `PzGO63ywjpS8O81s0000` |
| scDesign3 | `stereoseq_mouse_olfactory_bulb` (`Xi6jjho01HA75hRs0000`): Stereo-seq, mouse olfactory bulb (10 k-means types) | `scdesign3_stereoseq_olfactory_bulb_seed1` `U94zp2ZqlxfJ2ga40000`, `scdesign3_stereoseq_olfactory_bulb_seed2` `arfkQjHuxUb5wbd40000` |
| scDesign3 | `visiumhd_mouse_lung_metastasis_spac_seq_m001` (`OMolcBz70V1z2Yly0002`): Visium HD, mouse lung metastasis (mouse m001) | `scdesign3_visiumhd_lung_metastasis_seed1` `l7kq3VSYHtWbjMjM0000`, `scdesign3_visiumhd_lung_metastasis_seed2` `4XL4vFOCBJpv8cUk0000` |

## Datasets without a stated open licence

The benchmark includes publicly available datasets even when their source states no licence (the
user's decision of 11 December). They are included because they can be downloaded without a login,
a registration form or accepting terms; for each one this document records where to download it and
the script that processes it, so that the benchmark can be reproduced from the sources. Data behind
a login, a registration form or click-through terms are not included. The licence status below is
for information.

| Dataset (crops) | Licence status | Added |
|---|---|---|
| `visiumhd_mouse_lung_metastasis` (3) | SPAC-seq data portal (spac.pku-genomics.org): no licence stated | 11 Dec |
| `stereoseq_mouse_olfactory_bulb` (1) | copy in the JinmiaoChenLab/SEDR_analyses GitHub repository: no licence; the CNGB original not checked | 11 Dec |
| `st_mouse_brain_alzheimer` (2) | GEO GSE152506: no licence stated | 11 Dec |
| `starmap_mouse_visual_cortex` (1) | original (authors' Dropbox, deleted): none stated; CC BY 4.0 only on a third-party Zenodo copy (10.5281/zenodo.10698912) | 11 Dec |
| `slideseqv2_mouse_hippocampus` (1) | Single Cell Portal terms (SCP815); file from Zenodo 12785822 (record CC BY 4.0) | 11 Dec |
| `stpuppeteer_kidney_leak*_seed{1,2,3}` (15, simulated-truth boards only) | simulation: no licence stated; the base 10x Xenium data are CC BY 4.0 | 11 Dec |
| `stpuppeteer_xenium_lung_fibrosis_*`, `stpuppeteer_cosmx_liver_*`, `scdesign3_slideseqv2_hippocampus_*`, `scdesign3_stereoseq_olfactory_bulb_*`, `scdesign3_visiumhd_lung_metastasis_*` (simulated-truth boards only) | simulations (STpuppeteer and scDesign3: MIT) of base datasets in this table; the status is the base dataset's | 11 Dec |
| `vannan2025_lung_xenium` (hosted test dataset) | GEO GSE250346: not stated (NOASSERTION in the openproblems-bio/datasets audit) | before |
| `spatialsimbench_mobnew` (hosted test dataset) | figshare 10.6084/m9.figshare.26054188: none stated; original study not recorded | before |
| `stereoseq_mouse_embryo` (8) | unknown provenance (section 5) | before |
| `stereoseq_drosophila_embryo`, `dbitseq_mouse_embryo`, `seqfish_mouse_organogenesis` (1 each) | original not stated; files from Zenodo 12785822 (record CC BY 4.0) | before |
| `slideseqv2_mouse_olfactory_bulb`, `slidetags_human_tonsil`, `slidetags_human_melanoma`, `slidetags_mouse_embryo`, `slidetags_human_cortex` (hosted) | Single Cell Portal terms of service; files from Zenodo 12785822 (record CC BY 4.0) | before |
| `xenium_human_lung_fibrosis` (4) | GEO GSE250346: no licence stated | 11 Dec |
| `xenium_human_renal_cancer` (4) | figshare 10.6084/m9.figshare.29886158: no licence stated | 11 Dec |
| `cosmx_human_liver` (2) | Bruker CosMx human liver FFPE dataset: no licence stated on the page; ungated download of the raw zips | 11 Dec |

## 3. How the crops are made

[`scripts/create_test_resources/crop_datasets.py`](../scripts/create_test_resources/crop_datasets.py),
run by `scripts/run_benchmark/cloud/bench.sh` before every run:

1. Reads each LaminDB artifact by uid (AnnData lazily; for SpatialData, only `tables/table` and, if
   present, `points/transcripts`).
2. Splits it by `section_column` (if any). For each section with more than `n_obs` observations
   (2,500 in the yaml), takes a random point (seed 0) among the half of the observations nearest the
   section's median position, and keeps the `n_obs` observations nearest to it. Smaller sections are
   kept whole.
3. Keeps `layer` (default `counts`) as `layers['counts']`, the coordinates, the section and the
   label column, and the `dataset_*` metadata.
4. For artifacts with molecule positions (`points/transcripts` and a `cell_id` column: the
   Xenium kidney, the CosMx colorectal cancer and the datasets of sections 2.3 to 2.5), also keeps the molecules of the kept cells and the unassigned molecules inside
   their bounding box, and writes `dataset.spatialdata.zarr`; otherwise `dataset.h5ad`. A scale
   transformation of the points (the openproblems-bio/datasets Xenium stores have positions in µm and
   the table in pixels) is applied when selecting the molecules, and kept in the crop.

Then `src/data_processors/process_dataset` (run by `run_test_local.sh`) keeps a spatially contiguous
patch of `--n_obs_limit` observations if the dataset is larger (`N_OBS_LIMIT`, 1,500 in the recent
cloud runs), removes observations with fewer than 10 counts, and makes the 90/10 molecule split.

The crop is deterministic for a fixed artifact version, `n_obs` and seed, so pinning the uids (as the
yaml does) pins the crops.

## 4. Crops that could be made from datasets OpenProblems already loads

The openproblems-bio/datasets pipelines (`load_zenodo`, `load_zenodo_slidetags`, `load_tenx_visium`,
`load_tenx_xenium`, then `process_spatial`) write `spatial/<id>/dataset.spatialdata.zarr` to the same
LaminDB instance. Where they cover a source, the crop could be made at run time from the
OpenProblems dataset instead of a hackathon upload. Their filters differ (e.g. genes detected in too
few spots are removed), so the crops would not be identical.

| Crop or test dataset | OpenProblems dataset | State on 2026-12-10 |
|---|---|---|
| `dbitseq_mouse_embryo` | `spatial/zenodo/dbitseq/mouse_e10_whole_body/dataset.spatialdata.zarr` (`rsLuBXboIovK1ujY0000`) | loaded |
| `mouse_brain_coronal` (hosted) | `spatial/tenx_visium/visium/mouse_brain_coronal/dataset.spatialdata.zarr` (`ZTmZRY3InKlNWlak0000`) | loaded |
| `mouse_brain_xenium` (hosted) | `spatial/tenx_xenium/xenium/mouse_brain_rep1/dataset.spatialdata.zarr` (`8GgB2WDltDsOEvJ90000`; replicates 2 and 3 also loaded) | loaded |
| `slidetags_human_cortex` (hosted) | `spatial/zenodo_slidetags/slidetags/human_cortex/dataset.spatialdata.zarr` (`R0hJ3MobvAqvmD3T0000`) | loaded |
| `slideseqv2_mouse_olfactory_bulb`, `stereoseq_drosophila_embryo`, `merfish_human_cortex` | `zenodo/slideseqv2/mouse_olfactory_bulb_puck`, `zenodo/stereoseq/drosophila_embryo_e7`, `zenodo/merfish/human_cortex_1` in `scripts/create_resources/zenodo.py` | loader defined, not yet in LaminDB |
| `seqfish_mouse_organogenesis` | `zenodo/seqfish/mouse_organogenesis_z2` and `_z5` (one dataset per optical plane) | loader defined, not yet in LaminDB |
| `slidetags_human_tonsil`, `slidetags_human_melanoma`, `slidetags_mouse_embryo` | `zenodo_slidetags/slidetags/{human_tonsil,human_skin_melanoma,mouse_embryo}` in `scripts/create_resources/zenodo_slidetags.py` | loader defined, not yet in LaminDB |
| `merfish_mouse_brain`, `whole_brain_atlas_test` | `allen_brain_cell_atlas/merfish/mouse{1,2}_coronal` (Zhuang lab atlas, with transcripts) | loader defined, not run yet; one coverslip per animal, which may not hold the same sections |

No OpenProblems loader covers the CosMx colorectal cancer, Xenium Prime ovarian cancer, Xenium
kidney, SpaMosaic, Greenwald glioblastoma or Stereo-seq mouse embryo data. (`tenx_visium/visium/human_lymph_node`
is a different sample from the SpaMosaic lymph nodes.)

## 5. Open problems

- **Stereo-seq mouse embryo: provenance unknown.** Artifact `RCzdRraGSJoykk200000` has no
  transform, run, reference or `dataset_*` metadata. Its layout (layer `count`, `obs['annotation']`,
  time points E9.5 to E16.5, 520,815 bins) matches the MOSTA mouse embryo atlas (Chen et al. 2022,
  *Cell*, [10.1016/j.cell.2022.04.003](https://doi.org/10.1016/j.cell.2022.04.003), CNGB STDS0000058),
  but that is not confirmed: which sections, bin size and filters it holds, and its licence, are
  not known. Ask the spatial trajectory team, or replace it with a documented load of MOSTA.
- **seqFISH holds two optical planes.** `seqfish.h5ad` holds the cells of embryo 1 segmented in
  planes z2 (11,005) and z5 (8,411). `convert_zenodo.py` keeps both in one dataset with no section
  column, so a crop mixes two planes of the same tissue at nearly the same positions. The crop
  should use one plane (`section_column` on the `_z2`/`_z5` suffix of the cell names), as the
  openproblems-bio/datasets loader does.
- **Licences.** The task README and the upload descriptions give the Zenodo record's CC BY 4.0
  for all eight Zenodo datasets. The original data of five of them are under the Single Cell Portal
  terms of service, and three state no licence (see section 2.1).
- **Not public:** the SCOPE preprocessing of the spatial perturbation team (CosMx, Xenium Prime,
  MERFISH, and `whole_brain_atlas_test`), and the builders of the SpaMosaic, Greenwald and kidney
  stores. Only their upload scripts are in LaminDB.
- **CosMx DOI.** The CosMx upload cites bioRxiv 10.1101/2025.06.03.657566, which does not resolve.
  The preprint with that title (Crowell, Ruano, ..., Heyn) is 10.1101/2025.06.23.660674, used above.
  The DisCell DOI of the ovarian cancer upload (10.1101/2025.05.09.653206) also does not resolve.
- **SpatialSimBench test dataset.** `spatialsimbench_mobnew` has placeholder metadata ("...") and no
  record of the original olfactory bulb study or its licence. Its assay is labelled Visium; 278
  spots suggests an older spot array.
