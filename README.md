# Spatial Denoising

A benchmark for methods that remove noise from spatial transcriptomics count data. Part of Space
Hack 5.0, see [openproblems#959](https://github.com/openproblems-bio/openproblems/issues/959).

## How it works

There is no ground truth for the "true" expression of a cell, so the task uses **molecular
cross-validation** ([Batson et al., 2019](https://www.biorxiv.org/content/10.1101/786269v1)):

1. The molecules of every cell or spot are randomly split into a training set (90%) and a
   held-out set (10%).
2. A method denoises the training counts. It also gets the spatial coordinates, if it wants to
   use them.
3. Metrics measure how well the denoised data predicts the held-out molecules, both per cell or
   spot and after pooling each one with its spatial neighbours. Other metrics check that a method
   keeps real differences between neighbouring cells, and how much of other cell types' marker
   expression it removes from cells at a boundary (spillover).

A method that removes noise predicts the held-out molecules better than the raw training counts.

## What's in the repository

| Folder | Contents |
|---|---|
| `src/data_processors` | `process_dataset`: makes the training/held-out split |
| `src/methods` | denoising methods and baselines (see [Methods](#methods)) |
| `src/control_methods` | reference points for the metrics: the held-out data itself, all observed data, no denoising, and shuffled data |
| `src/metrics` | metrics comparing the denoised data with the held-out molecules (see [Metrics](#metrics)) |
| `src/workflows` | Nextflow pipelines that process datasets and run the full benchmark |
| `src/api` | the file formats and interfaces every component has to follow |

Every method, metric and control has a README next to its `config.vsh.yaml`.

## Methods

| Method | What it does |
|---|---|
| [MAGIC](src/methods/magic/README.md) | diffuses expression over a cell-cell affinity graph in expression space (`magic`, exact; `magic_approx`, on PCA) |
| [ALRA](src/methods/alra/README.md) | low-rank approximation that keeps likely biological zeros at zero (`alra`, as published; `alra_no_rescale`, without its final rescaling step) |
| [SAVER](src/methods/saver/README.md) | empirical Bayes recovery of expression, using other genes as predictors |
| [scVI](src/methods/scvi/README.md) | posterior mean expression from a variational autoencoder |
| [resolVI](src/methods/resolvi/README.md) | spatial variational model that separates a cell's own molecules from those of its neighbours and the background |
| [DenoIST](src/methods/denoist/README.md) | removes counts that are likely contamination from neighbouring cells, for imaging data. It uses the positions of the molecules where the dataset has them (Xenium, CosMx, Atera); `denoist_centroids` places every molecule at its cell's centre, and `denoist_radius_1nn` only counts the nearest ring of neighbours as sources of contamination (for spot grids such as Visium, where the default radius takes in about 90 spots) |
| [Proseg](src/methods/proseg/README.md) | probabilistic cell segmentation from molecule positions, started from the dataset's cells; its expected counts per cell are the denoised counts. Only on datasets with molecule positions (Xenium kidney, CosMx); on the others it returns the training counts. |
| [biPCA](src/methods/bipca/README.md) | rescales counts so the noise is homoscedastic, then shrinks the singular values |
| [MIST](src/methods/mist/README.md) | region-specific low-rank imputation of zeros |
| [Truncated SVD](src/methods/truncated_svd/README.md) | baseline: a rank-k approximation of the normalised counts. It uses ALRA's functions (`choose_k` and the unthresholded matrix of `alra`), so it is ALRA without its thresholding and rescaling |
| [DCA](src/methods/dca/README.md) | deep count autoencoder: the mean of a negative binomial fitted to the counts by an autoencoder |
| [Sanity](src/methods/sanity/README.md) | Bayesian inference of each gene's expression in each cell, filtering out Poisson sampling noise |
| [STAGATE](src/methods/stagate/README.md) | graph attention autoencoder over the spatial neighbour graph; its reconstruction is the denoised expression |
| [spaVAE](src/methods/spavae/README.md) | variational autoencoder with a negative binomial likelihood, part of whose latent space has a Gaussian process prior over the spatial coordinates; the denoised value is its posterior mean |
| [spARC](src/methods/sparc/README.md) | MAGIC-style diffusion over a spatial graph (spatial neighbours that are also expression neighbours) and then over an expression graph |
| [SEDR](src/methods/sedr/README.md) | masked autoencoder combined with a variational graph autoencoder over the spatial neighbour graph (SEDR's imputation mode); its reconstruction is the denoised expression |
| [SpotClean](src/methods/spotclean/README.md) | removes spot swapping (molecules that bleed between Visium spots) by EM under SpotClean's Poisson model. Only on Visium spot grids, which it recovers from the coordinates; on other data it returns the training counts. The crops have no tissue-free spots, so its contamination parameters are fixed to SpotClean's estimates on its example slide (bleeding rate 0.403, distal rate 0.359, radius 10) instead of estimated |
| [Spatial kNN smoothing](src/methods/spatial_knn_smoothing/README.md) | baseline: averages each cell with its k nearest spatial neighbours |
| [Cell-type-aware spatial smoothing](src/methods/celltype_spatial_smoothing/README.md) | baseline: averages each cell with nearby cells of its own cluster only, so that smoothing does not mix cell types |
| [Expression kNN smoothing](src/methods/expression_knn_smoothing/README.md) | baseline: averages each cell with its k nearest neighbours in expression space |
| [DecontX](src/methods/decontx/README.md) | Bayesian removal of contamination: each cell's counts are a mixture of its own cluster's expression and a contamination profile from the other clusters; returns the decontaminated counts |

Each method's README (linked above) explains how it works, its equations, its reference, the
parameters used here and its caveats.

Controls: [`no_denoising`](src/control_methods/no_denoising/README.md) (the training counts),
[`perfect_denoising`](src/control_methods/perfect_denoising/README.md) (the held-out counts),
[`observed_counts`](src/control_methods/observed_counts/README.md) (all counts) and
[`shuffled_denoising`](src/control_methods/shuffled_denoising/README.md) (profiles assigned to the
wrong cells).

## Metrics

All metrics compare a method's output with the held-out molecules. Those ending in `_rel` are
relative to no denoising: 0 is no better than leaving the training counts alone, higher is better.
`mcv_poisson` and `mcv_sqrt_mse` are losses (lower is better), and the `_pearson` metrics are
correlations (higher is better). The leaderboards use the seven metrics marked ✓, scored by
`scripts/run_benchmark/score_boards.py` cell by cell against the held-out molecules: MCV per cell
and pooled over 15 neighbours, spatial and within-type contrast on profiles normalised to the same
depth per cell (so differences in depth between neighbours don't count) as the calibration slope of
the predicted against the held-out contrast, which needs no noise correction
([docs/contrast_metrics.md](docs/contrast_metrics.md)), and the marker metrics as
each boundary cell's share of other types' markers and amount of its own, compared with its
held-out counts. Molecular cross-validation counts twice, so that its variants don't outweigh the
other questions.

| Metric | What it measures | Ranked |
|---|---|---|
| `mcv_poisson` ([mcv](src/metrics/mcv/README.md)) | how well each cell's denoised profile predicts its held-out molecules (Poisson loss), the standard molecular cross-validation | ✓ |
| `mcv_sqrt_mse` ([mcv](src/metrics/mcv/README.md)) | the same as squared error on the sqrt scale | |
| `mcv_knn15_poisson_rel` ([mcv_spatial_knn](src/metrics/mcv_spatial_knn/README.md)) | the same after pooling each cell with its 15 nearest spatial neighbours, relative to no denoising | ✓ |
| `mcv_knn5_poisson_rel`, `mcv_knn50_poisson_rel`, `mcv_knn*_sqrt_mse_rel` ([mcv_spatial_knn](src/metrics/mcv_spatial_knn/README.md)) | the same at 5 and 50 neighbours, and on the sqrt scale | |
| `spatial_contrast_pearson` ([spatial_contrast](src/metrics/spatial_contrast/README.md)) | whether a method keeps the real differences between a cell and its neighbours, rather than smoothing them away (correlation with the held-out differences, corrected for their noise) | ✓ |
| `spatial_contrast_mse_rel` ([spatial_contrast](src/metrics/spatial_contrast/README.md)) | the squared error between a method's cell-minus-neighbours differences and the true ones, relative to no denoising; unlike the correlation, it also penalises differences that keep their pattern but are shrunk or exaggerated | |
| `within_type_contrast_pearson` ([spatial_contrast_within_type](src/metrics/spatial_contrast_within_type/README.md)) | the same, comparing each cell only with nearby cells of the same type, so that it measures variation within a cell type | ✓ |
| `marker_leakage_rel` ([marker_leakage](src/metrics/marker_leakage/README.md)) | how much of other cell types' marker expression a method removes from cells at a boundary with another type (spillover), relative to no denoising | ✓ |
| `own_marker_retention_rel` ([marker_leakage](src/metrics/marker_leakage/README.md)) | how much of those cells' own marker expression a method keeps, relative to no denoising. A method that removed all expression would also score well on `marker_leakage_rel`, so the two are read together | ✓ |
| `cell_geometry_pearson` | whether a method keeps which cells are similar to which: the correlation between the inner products of all pairs of cells' normalised profiles and those of the held-out counts, corrected for their noise. Smoothing that makes cells alike, or kept noise, lowers it ([details](src/metrics/cell_geometry/README.md)) | ✓ |

Cell types come from the dataset's labels, or from clusters of the counts if it has none. The
README of each metric component (linked in the table) gives its equations, parameters and caveats,
and how the leaderboard computes it.

## Getting started

You need [Viash](https://viash.io), [Nextflow](https://www.nextflow.io) (24.10; set `NXF_VER=24.10.4`,
as Nextflow 26 does not read the configs Viash 0.9 generates) and Docker.

```bash
git clone --recursive https://github.com/openproblems-bio/task_spatial_denoising.git
cd task_spatial_denoising
scripts/sync_resources.sh                        # download the test datasets (needs uv)
viash test src/metrics/mcv/config.vsh.yaml       # test one component
scripts/project/test_all_components.sh           # test everything
```

On an Apple Silicon Mac, run `export DOCKER_DEFAULT_PLATFORM=linux/amd64` first: the OpenProblems
base images are only built for amd64.

## Adding a method

```bash
common/scripts/create_component --name my_method --language python --type method
```

This creates `src/methods/my_method/` with a config and a script to fill in.

- **Input:** `train.anndata.zarr` with raw counts in `layers['counts']` and coordinates in
  `obsm['spatial']`.
- **Output:** the same cells and genes with the denoised values in `layers['denoised']`. The
  values must be non-negative and on the scale of the training counts (not log-transformed).

Test it with `viash test src/methods/my_method/config.vsh.yaml`, or open a pull request and let
GitHub Actions test it (see below). R methods can read the input and write the output with
`src/utils/prediction_io.R`, as `src/methods/alra` does.

## Test data

There are two sets of test data, both from OpenProblems.

**Component tests** use six small datasets hosted by OpenProblems, listed in
`info.test_resources` of `_viash.yaml`. Every component's test (`src/utils/test_component.py`)
runs it on all six, so a component that breaks on one assay fails in GitHub Actions.

| Assay | Dataset | Source |
|---|---|---|
| Visium | mouse brain, ~600 spots | LaminDB |
| Xenium | mouse brain, ~650 cells | LaminDB |
| Xenium | human lung, ~670 cells | LaminDB |
| Slide-tags | human cortex, ~600 nuclei | LaminDB |
| MERFISH | mouse brain, 3,400 cells | LaminDB |
| Visium | mouse olfactory bulb, 278 spots, 182 genes (SpatialSimBench) | S3 |

**The benchmark** uses those six plus crops of larger OpenProblems datasets in LaminDB: one crop
of 2,500 neighbouring cells per tissue section (smaller sections are used whole), 100 datasets in
all. The datasets to crop are listed in `scripts/create_test_resources/crop_datasets.yaml`;
`crop_datasets.py` reads AnnData artifacts lazily (only the cells it keeps) and downloads only the
table of SpatialData artifacts.

| Assay | Dataset | Crops |
|---|---|---|
| CosMx | human colorectal cancer (5 patients); human liver (normal and hepatocellular carcinoma) | 6 + 2 sections |
| MERFISH | mouse brain; human cortex (MTG) | 3 + 1 |
| Xenium | human ovarian cancer (Prime 5K); human kidney; human breast cancer; human lung cancer; mouse brain (4 sections); human lung fibrosis (Vannan et al. 2025, 4 samples); human renal cell carcinoma (Proseg paper, 4 patients) | 1 + 1 + 1 + 1 + 4 + 4 + 4 |
| Slide-tags | human tonsil, human melanoma, mouse embryo | 3 |
| Slide-seqV2 | mouse olfactory bulb; mouse hippocampus | 1 + 1 |
| Stereo-seq | mouse embryo, E9.5 to E16.5; Drosophila embryo; mouse olfactory bulb | 8 + 1 + 1 |
| DBiT-seq | mouse embryo E10 | 1 |
| seqFISH | mouse organogenesis | 1 |
| STARmap | mouse visual cortex | 1 |
| Visium CytAssist | human tonsil and lymph node (SpaMosaic) | 6 sections |
| Visium | human glioblastoma (Greenwald et al. 2024) | 5 sections |
| Visium | human dorsolateral prefrontal cortex (DLPFC, spatialLIBD) | 12 sections |
| Visium | 10x tumour datasets (breast, prostate, ovarian, glioblastoma, colorectal); mouse brain | 9 + 2 |
| Visium HD | mouse lung metastasis (SPAC-seq, segmented cells) | 3 sections |
| Spatial Transcriptomics | mouse brain (wild type and Alzheimer's model); human melanoma (Thrane et al. 2018, 4 patients x 2 replicates) | 2 + 8 sections |
| Atera WTA | human cervical cancer (10x preview, 18,028 genes, with molecule positions) | 1 |

The datasets added on 11 December come from the LaminDB uploads of other hackathon teams (glioblastoma
ZH881T1, Visium HD) and from the papers of the benchmarked methods: STAGATE (DLPFC, Slide-seqV2
hippocampus, Stereo-seq olfactory bulb, Visium mouse brain, STARmap), MIST (10x Visium tumours, ST
mouse brain), DenoIST (Xenium mouse brain) and resolVI and Proseg (Xenium with molecule positions).
Molecule positions: all Xenium datasets, five of the six CosMx sections, the Atera WTA crop (the
only whole-transcriptome one) and the Stereo-seq olfactory bulb. Fifteen STpuppeteer simulations on the Xenium kidney crop (five leakage levels, three seeds),
with known leakage and true expression, are run separately for the boards against the true expression
(`results/latest/simulated_truth/`).

Added on 11 December afternoon, after the user's decision to include publicly downloadable datasets
whose source states no licence: Xenium mouse brain replicates 2 and 3 (10x), four lung fibrosis
samples of Vannan et al. 2025 (GEO), four patients of the Proseg renal cell carcinoma data
(figshare), CosMx human liver (Bruker's ungated download), and the Spatial Transcriptomics melanoma
of Thrane et al. 2018 (a CC BY 4.0 Zenodo copy). Data behind a login or registration form were not
added (CosMx NSCLC and mouse brain, Vizgen MERSCOPE showcases, the resolVI colitis data on Dryad);
see `docs/dataset_provenance.md`.


The Zenodo datasets (Slide-tags, Slide-seqV2, Stereo-seq Drosophila, DBiT-seq, seqFISH, MERFISH
human cortex) are the sources of the `zenodo` loaders in openproblems-bio/datasets
(10.5281/zenodo.12785822, CC BY 4.0), uploaded as full sections to `hackathon/spatial_denoising/` with
`scripts/create_resources/convert_zenodo.py`. The record's licence is not that of every original
dataset. [docs/dataset_provenance.md](docs/dataset_provenance.md) records the source, licence,
LaminDB uid and processing code of every dataset, and how its crop is made. Publicly available
datasets are included even when their source states no licence, since anyone can download them
without a login or accepting terms and the download location and processing script are recorded;
their licence status is listed in
[that table](docs/dataset_provenance.md#datasets-without-a-stated-open-licence).

The Atera crop is 3,000 cells of 10x's preview of its whole-transcriptome imaging assay (CC BY 4.0),
with their molecules. `scripts/create_test_resources/atera_cervical_cancer.py` reads them from the
89 GB output bundle with range requests (under 1 GB), assigns molecules to cells with 10x's cell
mask (their counts equal 10x's) and writes a SpatialData store, uploaded with the bundle's URL
recorded as its input (`upload_dataset.py --source`).

To add a dataset, add it to `crop_datasets.yaml`: it needs raw counts (`layers['counts']`, or name
the layer), coordinates in `obsm['spatial']` and, with several sections, a column with the section
of each cell.

**Uploading a test dataset.** `scripts/upload_dataset.py` checks a small dataset (a SpatialData or
AnnData zarr store) against `src/api/file_common_dataset.yaml`: raw integer counts of a plausible
size, finite coordinates, the dataset metadata, at most 5,000 observations (`--max_obs` for
larger, e.g. full sections that the benchmark crops). It then stores it in
LaminDB. `--source <url>` records the file it was made from (e.g. the vendor's download) as its
input, registered by URL without copying it. Storing needs write access to the instance (`lamin
connect openproblems-bio/openproblems-staging` once); `--dry-run` only runs the checks:

```bash
uv run scripts/upload_dataset.py --input my_dataset.spatialdata.zarr \
  --key hackathon/spatial_denoising/my_dataset.spatialdata.zarr --dry-run
```

## Latest results

**Against a known truth: simulations.** 61 simulations with a known true expression per cell and
gene, on 12 real base datasets across tissues and technologies, each clean and with spillover:
- **STpuppeteer** on 7 imaging datasets (Xenium kidney, mouse brain, lung fibrosis, breast cancer;
  CosMx liver and colorectal; MERFISH cortex). It keeps the real cell positions and types, simulates
  the RNA with Gamma-Poisson noise, and leaks a known share of each cell's molecules into its
  neighbours (0 to 40%).
- **scDesign3** on 5 spot and sequencing datasets (Visium DLPFC and colorectal cancer, Visium HD,
  Slide-seqV2, Stereo-seq), fitted to the real data with cell type and spatial terms.

The boards in [results/latest/simulated_truth](results/latest/simulated_truth/README.md) are the main
boards' figure and seven metrics with the true expression as the truth, with columns per simulator
and base dataset. Against the truth, biPCA (0.82), MAGIC (0.78), DCA and scVI (0.75) lead, and no
denoising scores 0.52.

On the simulations, the held-out metrics rank the methods much as the truth does: Spearman 0.96
(reconstruction, 26 methods), and 0.94-0.98 on the imaging simulations. The real-data boards'
ranking agrees with the truth at 0.86. The exception is scDesign3 on Visium, whose fitted truth is
spatially smooth on 55 µm spots and so favours spatial smoothing (agreement 0.14).

[![Simulated truth leaderboard](results/latest/simulated_truth/leaderboard_reconstruction.png)](results/latest/simulated_truth/leaderboard_reconstruction.svg)

The spillover version and the boards on imaging-based and sequencing-based base datasets are in
[results/latest/simulated_truth](results/latest/simulated_truth/README.md#boards-on-subsets).

**On the real data**, where the truth is each cell's held-out molecules:

Two leaderboards, from all methods on all 100 test datasets across 15 assays, each also with 20%
simulated spillover (the six hosted test datasets, and 94 crops of LaminDB datasets: MERFISH,
Xenium, Atera WTA, Visium, Stereo-seq, CosMx, Slide-tags, DBiT-seq, Slide-seqV2, Visium CytAssist, Xenium
Prime 5K, seqFISH, STARmap, Visium HD, Spatial Transcriptomics), scored with `scripts/run_benchmark/score_boards.py`. The run used reduced
settings so that it fits in one evening on one machine: every dataset cut to 500 cells, DenoIST
with one initialisation, and gene caps for DenoIST, MIST and SAVER (see
[results/latest](results/latest/README.md)); rankings may differ at full size. On both, every
metric compares each cell with its own held-out molecules, as molecular cross-validation does, and
scores are scaled per dataset with shuffled profiles at 0, no denoising at 0.5 and the
held-out counts at 1. Marks are OpenProblems-style rounded squares that grow with the score;
the last columns are each method's mean runtime and peak memory per dataset, measured on crops on
one machine with an H100 GPU. Each board also comes in a version whose smallest mark is no
denoising (`leaderboard_*_from_baseline.png`). See [results/latest](results/latest/README.md) for
how to read them.

**Reconstruction:** methods denoise the training counts as they are.

[![Reconstruction leaderboard](results/latest/leaderboard_reconstruction.png)](results/latest/leaderboard_reconstruction.svg)

**Spillover removal:** 20% of each cell's training molecules were moved to its neighbours before
the methods saw them; the held-out molecules were not.

[![Spillover leaderboard](results/latest/leaderboard_spillover.png)](results/latest/leaderboard_spillover.svg)

**Boards on subsets of the datasets:** imaging-based assays (34 datasets), sequencing-based assays
(66), and imaging datasets with molecule positions (25, where DenoIST and Proseg use them), in
[results/latest](results/latest/README.md#boards-on-subsets-of-the-datasets).

**Background-aware MCV:** the 15 imaging datasets that count negative controls per cell (13 Xenium, CosMx liver) also have
their own boards. There, MCV adds each cell's expected background, from its negative-control probe and
unused-code counts, to every prediction, so a method that keeps the background predicts it twice
([docs/background_mcv.md](docs/background_mcv.md)). Rankings barely change (Spearman 0.997-0.999
overall): [results/latest](results/latest/README.md#background-aware-mcv-on-datasets-with-negative-controls).

## Running the benchmark

**Runs on all test datasets** (100 crops and hosted datasets, each also with simulated spillover)
run on the team's cloud machine with `scripts/run_benchmark/cloud/bench.sh` (see the README there), which has a GPU and
more memory than GitHub's runners. `ONLY_DATASETS` and `METHODS` run part of it, e.g. a new
method on all datasets.

**In GitHub Actions**, the Benchmark workflow is a quick check that every method and metric runs
end to end: whenever a change to a component reaches `main` (or by hand under Actions > Benchmark
> Run workflow), it runs them on the five hosted test datasets, with and without spillover, split
over ten jobs, and shows the scores on the run page. Pull requests get the component tests.

On the cloud machine and in GitHub Actions, DenoIST and MIST run on the genes with the most
counts, to keep their run time down; the other genes keep their training counts
(`scripts/run_benchmark/ci_paramsets.yaml`). MIST uses 2,000 genes: every gene of most imaging
panels and 54 to 90% of the counts of the other datasets. DenoIST, built for imaging panels, uses
2,000 genes on them and 1,000 on whole-transcriptome data. SAVER denoises all genes, but with its
own speed-up (`pred.genes`) only the 1,000 genes with the most counts are predicted from other
genes; the rest are shrunk towards their mean. All other methods use all genes. (The runs on the
boards in `results/` used 500 genes for DenoIST on whole-transcriptome data and for SAVER.)

Every dataset is also run with **simulated spillover**: 20% of each cell's training molecules
are moved to its nearest neighbours, most to the closest ones (on a Visium grid, about 60% to
the first ring of 6 spots, as in SpotClean's model of spot swapping), and the held-out molecules
are left as they are (`--spillover_frac` in `process_dataset`). On datasets with molecule
positions (Xenium, Atera), the molecules nearest to another cell are reassigned to it instead, as a
misplaced segmentation boundary would. The run page compares each method's scores with and
without it. Real spillover is in both halves of the split; this added spillover is in the training
half only, so a method that removes it should score better. In practice it changes the molecular
cross-validation scores very little (most neighbours are the same cell type), and the marker
leakage metric shows it more clearly.

To run the same thing locally, run `uv run scripts/create_test_resources/crop_datasets.py`, then
`scripts/run_benchmark/run_test_local.sh`.

### Quick check and full runs

The quick check (GitHub Actions, and `run_test_local.sh` locally) is there to show
that every method and metric runs. It is not the benchmark result:

| | Quick check | Full run |
|---|---|---|
| Script | `run_test_local.sh` | `process_datasets.py`, `collect_datasets.py`, `run_full_denbi.py` (de.NBI, through Seqera) |
| Datasets | the five hosted test datasets (GitHub Actions), plus crops of a few thousand cells or fewer from LaminDB (`crop_datasets.yaml`, fixed artifact uids) | the spatial common datasets of openproblems-bio/datasets in LaminDB (`datasets/spatial/...`), whole sections, cropped only above 30,000 observations |
| Spillover | `SPILLOVER_FRACS=0.2` | each dataset also as `<id>_spillover20` |
| Parameters | `ci_paramsets.yaml`: fast settings and gene caps for the slow methods | `full_paramsets.yaml`: the methods' own defaults and variants, with 2,000-gene caps for SAVER's prediction and DenoIST |
| Resources | 2 CPUs and 5 GB per process (`labels_ci.config`) | the labels of each method (`labels_denbi.config`); methods with the `gpu` label (MIST, scVI, resolVI, STAGATE, SEDR) run on the GPU partitions |

Scores from the quick check can differ from those of a full run: the crops are small, so learned
models see few cells, and the slow methods see fewer genes, epochs, experts or initialisations.

**Launching a full run** follows version 2 of the OpenProblems task template
([MIGRATION.md](https://github.com/openproblems-bio/task_template/blob/main/MIGRATION.md)): it runs
on the de.NBI cluster through Seqera, and the datasets and results are stored in LaminDB with
nf-lamin. It needs `uv`, the Seqera Platform CLI (`tw`, logged in to the `openproblems-bio`
workspace) and a Lamin login with write access. Each script launches runs; wait for them to finish
before the next. **[docs/running_full_benchmark.md](docs/running_full_benchmark.md)** has the
details.

```bash
uv run scripts/create_resources/process_datasets.py   # task datasets: each common dataset, clean and with spillover
uv run scripts/create_resources/collect_datasets.py   # group them in a collection
uv run scripts/run_benchmark/run_full_denbi.py        # the benchmark on that collection
```

By default they run on the staging instance (`.lamin/current_instance`); add `--test` to rehearse
on the common test datasets, and `--dry-run` to see what would be launched. A run on the
production instance needs a release (`--instance openproblems-bio/openproblems --revision v1.0.0`
with `ALLOW_INSTANCE=1`). Results are published to `task_spatial_denoising/runs/run_<timestamp>/`
in the instance.

The datasets of the full run are the spatial common datasets in LaminDB: 51 in production
(Visium, Xenium mouse brain, DBiT-seq, MERFISH, seqFISH, Slide-seqV2, Stereo-seq, Slide-tags).
The other datasets on the boards in `results/` (CosMx, Xenium Prime 5K and other Xenium tissues,
Atera, Visium HD, STARmap, ST and the simulations) are in `hackathon/spatial_denoising/` on the
staging instance; they join the full run once they are common datasets
([docs/openproblems_datasets_pr](docs/openproblems_datasets_pr/README.md)).

## Open questions

- **Spillover.** Molecules from the wrong cell are in both halves of the split, so molecular
  cross-validation cannot see them and penalises methods that remove them (DenoIST, resolVI).
  Simulated spillover confirms it: molecular cross-validation barely changes, while marker leakage
  separates methods that remove it. Should marker leakage carry more weight in the ranking?
- **Which metrics to rank on**, without counting one question twice. resolVI's marker metrics
  depend on how sparse a method's output is, so they are diagnostics for now (#20).
- **Split choices.** A negative binomial split hardly changes the molecular cross-validation
  rankings (rank correlation 0.99) but reorders spatial contrast (0.73): with the standard split, a
  cell's own overdispersion lands in both halves and favours methods that keep it. Should it be the
  default? A negative binomial loss ranks like the Poisson loss (0.99); a 50/50 split is untested.
- **Datasets.** 100 test datasets across 15 assays, cropped to 2,500 cells per section so a run
  takes hours and can be iterated on. Methods rank differently on imaging and on spot- or
  bin-based assays, and the overall score weights each assay by its number of datasets (Stereo-seq
  has 9): average per assay, or rank the two kinds of data separately?
- **Spot-based assays.** On Visium, a spot at a domain boundary really holds cells of both domains,
  so foreign markers there are partly real. SpotClean estimates spot swapping from the spots
  outside the tissue, which these datasets leave out: here it runs with parameters estimated on
  another slide (see its [README](src/methods/spotclean/README.md)).
- **Molecule positions.** The Xenium datasets (the two hosted test datasets and the kidney crop),
  the Atera WTA crop (whole transcriptome) and five of the six CosMx sections (all but 120, whose file on Zenodo is truncated) give methods
  molecule positions, and only they get molecule-level spillover. The other crop sources in
  LaminDB are tables without molecules (Xenium ovarian, MERFISH) or spot-based. On CosMx, Proseg
  removes much more than on Xenium (net 21-42% of the counts on two sections, against +7% on the
  kidney), likely because CosMx cells there are only 6-7 µm apart.
- **Matched references.** scRNA-seq profiles per cell type could score spillover removal, for
  datasets with a matched reference.
- **Component tests** use the six hosted test datasets only, not the cropped datasets that the
  Benchmark workflow makes from larger LaminDB datasets.
