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
   spot and after pooling each one with its spatial neighbours.

A method that removes noise predicts the held-out molecules better than the raw training counts.

## What's in the repository

| Folder | Contents |
|---|---|
| `src/data_processors` | `process_dataset`: makes the training/held-out split |
| `src/methods` | denoising methods and baselines (see [Methods](#methods)) |
| `src/control_methods` | reference points for the metrics: the held-out data itself, all observed data, no denoising, and shuffled data |
| `src/metrics` | `mcv` (per cell or spot), `mcv_spatial_knn` (pooled over 5, 15 and 50 neighbours), `spatial_contrast` (does a method keep local differences between neighbours?) |
| `src/workflows` | Nextflow pipelines that process datasets and run the full benchmark |
| `src/api` | the file formats and interfaces every component has to follow |

The metric descriptions in each `config.vsh.yaml` explain how they are computed.

## Methods

| Method | What it does |
|---|---|
| MAGIC | diffuses expression over a cell-cell affinity graph in expression space (`magic`, exact; `magic_approx`, on PCA) |
| ALRA | low-rank approximation that keeps likely biological zeros at zero (`alra`, as published; `alra_no_rescale`, without its final rescaling step) |
| SAVER | empirical Bayes recovery of expression, using other genes as predictors |
| scVI | posterior mean expression from a variational autoencoder |
| resolVI | spatial variational model that separates a cell's own molecules from those of its neighbours and the background |
| DenoIST | removes counts that are likely contamination from neighbouring cells, for imaging data |
| biPCA | rescales counts so the noise is homoscedastic, then shrinks the singular values |
| MIST | region-specific low-rank imputation of zeros |
| Truncated SVD | baseline: a rank-k approximation of the normalised counts. It uses ALRA's functions (`choose_k` and the unthresholded matrix of `alra`), so it is ALRA without its thresholding and rescaling |
| Spatial kNN smoothing | baseline: averages each cell with its k nearest spatial neighbours |
| Expression kNN smoothing | baseline: averages each cell with its k nearest neighbours in expression space |

Controls: `no_denoising` (the training counts), `perfect_denoising` (the held-out counts),
`observed_counts` (all counts) and `shuffled_denoising` (profiles assigned to the wrong cells).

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
of 2,500 neighbouring cells per tissue section. The datasets to crop are listed in
`scripts/create_test_resources/crop_datasets.yaml`, and `crop_datasets.py` reads only the cells
it keeps, so no smaller copies have to be uploaded.

| Assay | Dataset | Crops |
|---|---|---|
| CosMx | human colorectal cancer (5 patients) | 6 sections |
| MERFISH | mouse brain | 3 sections |
| Xenium Prime 5K | human ovarian cancer | 1 section |

To add a dataset, add it to `crop_datasets.yaml`: it needs raw counts in `layers['counts']`,
coordinates in `obsm['spatial']` and, with several sections, a column with the section of each cell.

**Uploading a test dataset.** `scripts/upload_dataset.py` checks a small dataset (a SpatialData or
AnnData zarr store) against `src/api/file_common_dataset.yaml`: raw integer counts of a plausible
size, finite coordinates, the dataset metadata, at most 5,000 observations. It then stores it in
LaminDB. Storing needs write access to the instance; `--dry-run` only runs the checks:

```bash
uv run scripts/upload_dataset.py --input my_dataset.spatialdata.zarr \
  --key hackathon/spatial_denoising/my_dataset.spatialdata.zarr --dry-run
```

## Latest results

[![Leaderboard](results/latest/leaderboard.png)](results/latest/README.md)

The leaderboard of the latest benchmark run on `main`, with scores scaled between the controls as
on the OpenProblems website. See [results/latest](results/latest/README.md) for the run, how to
read it and the full table of scores.

## Results in GitHub Actions

You don't need to run the benchmark yourself. The **Benchmark** workflow runs every method and
metric on all test datasets whenever a pull request or a push to `main` changes a component, and
you can start it by hand under Actions > Benchmark > Run workflow. It crops the datasets once,
splits them over eight jobs that run in parallel, and combines their scores into one table on the
run page; the full results can be downloaded as the `benchmark-results` artifact. To keep it
within GitHub's time limits, DenoIST and MIST run on the 500 genes with the most counts there
(`scripts/run_benchmark/ci_paramsets.yaml`).

To run the same thing locally, run `uv run scripts/create_test_resources/crop_datasets.py`, then
`scripts/run_benchmark/run_test_local.sh`.

## Open questions

Work in review is in the pull requests named in brackets.

- **What molecular cross-validation cannot see.** It splits each cell's molecules at random and
  scores how well one half predicts the other, so it measures counting noise only. Molecules from
  a neighbouring cell (segmentation errors, spillover, spot swapping in Visium) or from cells above
  or below the section are in both halves and look like signal, so a method that removes them is
  penalised. This may explain why DenoIST and resolVI score below scVI and MAGIC. Two ways around
  it are in review: simulated spillover, which adds neighbours' molecules to the training half
  only, so that removing them can be scored (#13); and marker leakage, which measures how much of
  other cell types' marker expression a method removes from cells at a boundary (#14, #15). On the
  16 test datasets, DenoIST is the only method that removes foreign markers and keeps the cell's
  own. How realistic the simulated spillover is (fraction, distance) is open.
- **Which metrics to rank on.** The website averages over metrics, so near-duplicates weigh a
  question twice. Proposed: MCV (Poisson and sqrt MSE per cell, and with 5 and 15 neighbours; 50
  neighbours dropped, where all methods look alike), spatial contrast, marker leakage and own-marker
  retention. Within-type spatial contrast (#16) ranks methods almost exactly like spatial contrast
  so far. resolVI's marker cosine similarity (#20) treats sparser or noisier output as less
  spillover, so it is shown as a diagnostic, not ranked; the gene-pair double positives of the
  resolVI paper have the same problem. To settle with the maintainers, together with metrics from
  "spatial information matters".
- **The split.** Molecules are split 90% / 10% into training and held-out. Metrics that compare
  the held-out half with the prediction directly depend on how sparse the held-out half is; a
  50% / 50% split removes most of that but leaves methods less to train on. Running the datasets
  with both splits, and with the negative binomial split (`--split_method negative_binomial`, for
  overdispersed counts), would show whether the ranking depends on these choices.
- **Datasets and assay balance.** The benchmark has 16 test datasets on `main` and 43 in review
  (#22), across 12 assays. Official results should use the curated OpenProblems datasets, which
  are being built into LaminDB (openproblems-bio/datasets#35). The overall score averages over
  datasets, so assays with many datasets (Visium) weigh more; the leaderboard also shows scores
  per assay.
- **Spot-based assays.** In Visium a spot holds several cells, so foreign markers in a spot are
  partly real cells and partly swapped molecules; marker metrics may be best reported for
  single-cell assays only. SpotClean, a Visium decontamination method, needs the spots outside
  the tissue, which the datasets here do not keep.
- **Segmentation quality.** Distorting the segmentation on purpose (growing or shrinking cells)
  would test whether methods recover from it, but needs the molecule positions. The Xenium kidney
  crop in LaminDB (multimodal niche detection task) has them. Rating segmentation quality region
  by region on real data would allow comparing methods where segmentation is good and where it is
  poor.
- **Matched single-cell references.** scRNA-seq has no spillover from neighbouring cells, so a
  matched reference could score how close each denoised cell is to its cell type's profile (as in
  the resolVI paper). This needs datasets with a matched reference and shared cell type labels.
- **Spatial scale.** Pooling over larger neighbourhoods removes noise by itself, so all methods
  look alike at large k. `mcv_spatial_knn` therefore reports each method's gain over no denoising,
  per dataset and per k.
- **Crops in the component tests.** The crops are made in the Benchmark workflow only: the shared
  test workflow downloads the files listed in `_viash.yaml` and has no step to crop one.
