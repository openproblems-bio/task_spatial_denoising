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

## 1. The six hosted test datasets

Listed in `info.test_resources` of `_viash.yaml`, downloaded by `scripts/sync_resources.sh` and run
by `scripts/run_benchmark/run_test_local.sh` and by every component test. They are used as they are,
without a further crop (unless `N_OBS_LIMIT` is set).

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
| `greenwald2024_glioblastoma_zh916t1`, `_zh8811bbulk`, `_zh1007nec`, `_zh1007inf` | Visium (+ CODEX on a near-adjacent section) | Greenwald et al. 2024, *Cell*, [10.1016/j.cell.2024.03.029](https://doi.org/10.1016/j.cell.2024.03.029); Zenodo [10.5281/zenodo.8105466](https://doi.org/10.5281/zenodo.8105466), CC BY 4.0 | `PnMW7NAyjEUSVrtR0001`, `1lyGqrGnCyfpPgey0001`, `V2jdJjT5qjg7nYSF0002`, `T6l6N9XFcxj3qRa40002` (`hackathon/multimodal_niche_detection/greenwald2024_*.spatialdata.zarr`) | builder not public (M. Georges); uploaded and checked by transform `syj3kjCXBNOz0002` (`verify_upload.py`, copy in `provenance/lamin_transforms/`) |
| `xenium_human_kidney` | Xenium (405 genes + 27 proteins), with molecule positions | 10x Genomics example dataset [Xenium Protein FFPE Human Renal Carcinoma](https://www.10xgenomics.com/datasets/xenium-protein-ffpe-human-renal-carcinoma), CC BY 4.0 | `Bt2CAJ8H4ZpqR6tE0003`, `hackathon/multimodal_niche_detection/Xenium_V1_Human_Kidney_FFPE.crop.spatialdata.zarr` (a crop of x 5,850-6,650, y 0-800 µm, 3,855 cells, with the transcripts) | built by `scripts/build_rcc_spatialdata.py` (M. Pasen, not public); uploaded by transform `NtmgkxOUCxex0001` (`upload_rcc_to_lamin.py`, copy in `provenance/lamin_transforms/`) |
| `cosmx_colorectal_cancer` with molecule positions (the crops use it) | CosMx SMI | as above; molecule positions from the authors' Napari bundles, Zenodo [15552301](https://doi.org/10.5281/zenodo.15552301) (slide 23: sections 231, 232), [17927477](https://doi.org/10.5281/zenodo.17927477) (slide 24: 242), [15555405](https://doi.org/10.5281/zenodo.15555405) (slide 22: 221), [15556207](https://doi.org/10.5281/zenodo.15556207) (slide 21: 210), and FOV positions from [15550908](https://doi.org/10.5281/zenodo.15550908); CC BY 4.0. Section 120 has no positions: its file (15585754, `12-targets.hdf5.gz`) is truncated on Zenodo | `vuDSjWB02UK0RMsX0001`, `hackathon/spatial_denoising/cosmx_colorectal_cancer_molecules.spatialdata.zarr` | [`scripts/create_resources/cosmx_colorectal_transcripts.py`](../scripts/create_resources/cosmx_colorectal_transcripts.py): table of `4KawUGShluIXdEDl0000` plus `points/transcripts` (the 2,000 genes, molecules outside cells kept, positions in µm). All table cells of the 5 sections matched (91-95% with identical counts); negative probes and false codes dropped (slide 23: 0.49 M and 0.84 M of 350 M molecules) |

Labels used (`label_column` in `crop_datasets.yaml`): the uploads' `cell_type` where present,
`annotation` for the Stereo-seq mouse embryo, `spatial_domain` (expert or pathology regions, not cell
types) for SpaMosaic and Greenwald, and the 10x clustering `cluster_10x_rna` for the kidney.

### 2.3 Datasets of the MIST and DenoIST papers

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
| `st_mouse_brain_alzheimer` (2: `B06_E1`, `N06_D2`) | Spatial Transcriptomics (ST, 100 µm spots) | Chen et al. 2020, *Cell*, [10.1016/j.cell.2020.06.038](https://doi.org/10.1016/j.cell.2020.06.038); GEO [GSE152506](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152506), `GSE152506_raw_counts.txt.gz`; converted with [`st_mouse_alzheimer.py`](../scripts/create_resources/st_mouse_alzheimer.py): empty values set to 0, coordinates are the array positions times 200 µm | MIST (MouseWT = B06_E1, C57Bl/6J; MouseAD = N06_D2, App NL-G-F; both 12 months) | not stated (GEO) | `GztNAnCEoiAi9ga80000` | 958 + 958 spots x 41,128 genes; no labels |

Not added:

- MIST's melanoma (Thrane et al. 2018) and prostate (Berglund et al. 2018) ST datasets: the paper
  downloaded them from spatialtranscriptomicsresearch.org, which is offline (the Wayback Machine
  has only a parked page), and no licence is stated.
- MIST's DLPFC (spatialLIBD): added with the STAGATE datasets (`hackathon/spatial_denoising/visium_human_dlpfc.anndata.zarr`).
- DenoIST's Xenium human breast cancer (Janesick et al. 2023) and MERSCOPE mouse brain: added, if
  at all, with the molecule datasets of resolVI and Proseg (Xenium, MERSCOPE, CosMx). The Xenium
  human lung fibrosis data (Vannan et al. 2025, GEO GSE250346, licence not stated) is the hosted test
  dataset `vannan2025_lung_xenium` (one sample); its other samples were not added.
- DenoIST's CosMx mouse brain (Bruker/NanoString FFPE hemisphere): the download is behind a
  registration form and the page states no licence.
- The DenoIST reproducibility record (Zenodo 10.5281/zenodo.17595028, CC BY 4.0) holds container
  images and DenoIST outputs of the lung data, no new input data.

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
4. For artifacts with molecule positions (`points/transcripts` and a `cell_id` column), also keeps the molecules of the kept cells and the unassigned molecules inside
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
- **Atera WTA cervical cancer** (branch `add-data-atera`) is not covered here; add it when merged.
