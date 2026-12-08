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
| `src/methods` | denoising methods: MAGIC, ALRA, SAVER, scVI, resolVI, DenoIST, biPCA, MIST and two kNN smoothing baselines (in space and in expression space) |
| `src/control_methods` | reference points for the metrics: the held-out data itself, all observed data, no denoising, and shuffled data |
| `src/metrics` | `mcv` (per cell or spot), `mcv_spatial_knn` (pooled over 5, 15 and 50 neighbours), `spatial_contrast` (does a method keep local differences between neighbours?) |
| `src/workflows` | Nextflow pipelines that process datasets and run the full benchmark |
| `src/api` | the file formats and interfaces every component has to follow |

The metric descriptions in each `config.vsh.yaml` explain how they are computed.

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

All test data is hosted by OpenProblems, and listed in `info.test_resources` of `_viash.yaml`:

| Assay | Dataset | Source |
|---|---|---|
| Visium | mouse brain, ~600 spots | LaminDB |
| Xenium | mouse brain, ~650 cells | LaminDB |
| Xenium | human lung, ~670 cells | LaminDB |
| Slide-tags | human cortex, ~600 nuclei | LaminDB |
| MERFISH | mouse brain, 3,400 cells | LaminDB |
| Visium | mouse olfactory bulb, 278 spots, 182 genes (SpatialSimBench) | S3 |
| CosMx | human colorectal cancer, 1,500 cells | LaminDB, cropped in CI¹ |

¹ OpenProblems hosts CosMx data only as a large dataset. The Benchmark workflow crops 1,500
neighbouring cells from it, reading only those rows from LaminDB
(`scripts/create_test_resources/crop_cosmx.sh`), so no smaller copy has to be uploaded. It is not
yet part of the component tests.

Every component's test (`src/utils/test_component.py`) runs it on the first six, so a component
that breaks on one assay fails in GitHub Actions.

**Uploading a test dataset.** `scripts/upload_dataset.py` checks a small dataset (a SpatialData or
AnnData zarr store) against `src/api/file_common_dataset.yaml`: raw integer counts of a plausible
size, finite coordinates, the dataset metadata, at most 5,000 observations. It then stores it in
LaminDB. Storing needs write access to the instance; `--dry-run` only runs the checks:

```bash
uv run scripts/upload_dataset.py --input my_dataset.spatialdata.zarr \
  --key hackathon/spatial_denoising/my_dataset.spatialdata.zarr --dry-run
```

## Results in GitHub Actions

You don't need to run the benchmark yourself. The **Benchmark** workflow runs every method and
metric on the seven test datasets whenever a pull request or a push to `main` changes a component,
and you can start it by hand under Actions > Benchmark > Run workflow. The run page shows a table
of the scores, and the full results can be downloaded as the `benchmark-results` artifact.

To run the same thing locally, use `scripts/run_benchmark/run_test_local.sh`.

## Open questions

- **Spatial scale.** Pooling over larger neighbourhoods removes noise by itself, so all methods
  look alike at large k. `mcv_spatial_knn` therefore reports each method's gain over no denoising,
  per dataset and per k.
- **Overdispersion.** The standard split assumes Poisson counts. A negative binomial split is
  available (`--split_method negative_binomial`), but how much this matters per assay is open.
- **CosMx in the component tests.** The CosMx crop is made in the Benchmark workflow only: the
  shared test workflow downloads the files listed in `_viash.yaml` and has no step to crop one.
- **Metrics.** Candidates to add next to molecular cross-validation: the metrics used in the
  resolVI paper and in "spatial information matters". To discuss with the maintainers.
