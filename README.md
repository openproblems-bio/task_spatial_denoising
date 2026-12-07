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
| `src/methods` | denoising methods (currently two simple baselines: kNN smoothing in space and in expression space) |
| `src/control_methods` | reference points for the metrics: the held-out data itself, all observed data, no denoising, and shuffled data |
| `src/metrics` | `mcv` (per cell or spot), `mcv_spatial_knn` (pooled over 5, 15 and 50 neighbours), `spatial_contrast` (does a method keep local differences between neighbours?) |
| `src/workflows` | Nextflow pipelines that process datasets and run the full benchmark |
| `src/api` | the file formats and interfaces every component has to follow |

The metric descriptions in each `config.vsh.yaml` explain how they are computed.

## Getting started

You need [Viash](https://viash.io), [Nextflow](https://www.nextflow.io) and Docker.

```bash
git clone --recursive https://github.com/openproblems-bio/task_spatial_denoising.git
cd task_spatial_denoising
scripts/sync_resources.sh                        # download the test data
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

Test it with `viash test src/methods/my_method/config.vsh.yaml`.

## Test data

Each component's test builds its inputs from a small public Visium dataset
(`src/utils/test_component.py`), so the tests run anywhere, including GitHub Actions.

`scripts/create_test_resources/spatial_test_datasets.py` creates small test datasets for eight
assays: Visium, Xenium, MERFISH, seqFISH, STARmap, Slide-seqV2, Stereo-seq and DBiT-seq. They
are not uploaded yet.

## Open questions

- **Spatial scale.** Pooling over larger neighbourhoods removes noise by itself, so all methods
  look alike at large k. `mcv_spatial_knn` therefore reports each method's gain over no denoising,
  per dataset and per k.
- **Overdispersion.** The standard split assumes Poisson counts. A negative binomial split is
  available (`--split_method negative_binomial`), but how much this matters per assay is open.
- **Assays.** The STARmap test file does not contain molecule counts and should not be used as is.
- **Methods.** resolVI, DenoIST, MAGIC, ALRA, SAVER, scVI, biPCA and MIST still need to be added.
