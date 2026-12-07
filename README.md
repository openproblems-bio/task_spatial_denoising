# Spatial Denoising

Removing noise from spatial transcriptomics count data, evaluated with molecular cross-validation
(MCV) at multiple spatial scales. Space Hack 5.0 task, see
[openproblems-bio/openproblems#959](https://github.com/openproblems-bio/openproblems/issues/959).

> [!NOTE]
> This README will eventually be generated from `_viash.yaml` and the component configs by
> `scripts/create_readme.sh`. Until then, it documents how to develop the task.

## Task design

```
common spatial dataset ──process_dataset──▶ train.anndata.zarr     (90% of molecules + obsm['spatial'])  ──▶ method ──▶ prediction.anndata.zarr
 (layers['counts'],                       └▶ solution.anndata.zarr (10% held-out molecules)                                  │
  obsm['spatial'])                                         └──────────────────────────────▶ metric ◀────────────────────────┘
```

* **Methods** get `train.anndata.zarr` (`layers['counts']`, `obsm['spatial']`) and write
  `layers['denoised']`: non-negative values on the scale of the training counts.
* **Control methods** also get the solution.
* **Metrics** rescale the prediction to the held-out library size and compare it with the held-out counts.

| Component | Type | What it does |
|---|---|---|
| `process_dataset` | data processor | largest batch → optional contiguous spatial crop → `poisson` (binomial thinning) or `negative_binomial` (beta-binomial) split |
| `mcv` | metric | `mcv_poisson`, `mcv_mse` (log CP10k) per cell or spot |
| `mcv_spatial_knn` | metric | the same after summing each observation with its k nearest spatial neighbours, k = 5, 15, 50 |
| `spatial_contrast` | metric | MSE and Pearson between (observation − mean of 10 spatial neighbours) of denoised vs held-out, log CP10k |
| `perfect_denoising` | control | held-out counts rescaled to the training scale (oracle) |
| `no_denoising` | control | training counts as-is (uncorrected) |
| `shuffled_denoising` | control | training profiles permuted across observations |
| `spatial_knn_smoothing` | method | mean over k spatial neighbours (variants k = 5, 10, 15) |
| `expression_knn_smoothing` | method | mean over k neighbours in PCA space of log CP10k |

Shared code (splitting, kNN graphs, losses) is in `src/utils/spatial_mcv.py`.

## Setup

```bash
git clone --recursive https://github.com/openproblems-bio/task_spatial_denoising.git
cd task_spatial_denoising
conda env create -f scripts/project/environment.yml && conda activate spatial_denoising
curl -fsSL -o $CONDA_PREFIX/bin/viash https://github.com/viash-io/viash/releases/download/0.9.7/viash && chmod +x $CONDA_PREFIX/bin/viash
```

On Apple Silicon, the OpenProblems base images are amd64 only: `export DOCKER_DEFAULT_PLATFORM=linux/amd64`.

## Test data: one small dataset per assay

```bash
python scripts/create_test_resources/spatial_test_datasets.py
```

Downloads (~350 MB, cached in `temp/raw_sources`) and builds, per assay, a common dataset in
`resources_test/common/<id>/` and train/solution/prediction/score in `resources_test/task_spatial_denoising/<id>/`.
Datasets are **spatially contiguous crops** (not random subsamples), so neighbourhoods stay intact.

| id | assay | obs × genes | median counts/obs | source |
|---|---|---|---|---|
| `visium_mouse_brain_coronal` | Visium | 600 × 500 | 838 | OP test resources |
| `xenium_mouse_brain` | Xenium | 310 × 248 | 195 | OP test resources (SpatialData table) |
| `merfish_human_cortex` | MERFISH | 1500 × 250 | 222 | Zenodo 12785822 |
| `seqfish_mouse_embryo` | seqFISH | 1500 × 351 | 196 | Zenodo 12785822 |
| `starmap_mouse_cortex` | STARmap | 1500 × 28 | 439,814 ⚠️ | Zenodo 12785822 |
| `slideseqv2_mouse_olfactory_bulb` | Slide-seqV2 | 1424 × 1000 | 123 | Zenodo 12785822 |
| `stereoseq_drosophila_embryo` | Stereo-seq | 1039 × 1000 | 1652 | Zenodo 12785822 (`layers['raw_counts']`) |
| `dbitseq_mouse_embryo` | DBiT-seq | 936 × 1000 | 5436 | Zenodo 12785822 |

Per-assay crop size and gene limits are in `DATASETS` at the top of the script.

## Fast loop for developing metrics (no Docker, no Nextflow)

```bash
python scripts/run_benchmark/run_test_native.py                      # everything, ~1 min
python scripts/run_benchmark/run_test_native.py --no_build --metrics spatial_contrast --datasets merfish_human_cortex
python scripts/run_benchmark/run_test_native.py --split_method negative_binomial
```

Builds every component as a native executable (`target/native`), runs every method/variant on every
test dataset, scores with every metric and prints one datasets × methods table per metric id.
Scores: `temp/test_native/<split>/scores.tsv`; logs next to each prediction.

To iterate on one script directly, edit the `## VIASH START` block paths and run it with `python`.

## Official path (Docker + Nextflow)

```bash
scripts/project/build_all_docker_containers.sh
viash test src/metrics/mcv/config.vsh.yaml        # one component
scripts/project/test_all_components.sh            # all components
scripts/run_benchmark/run_test_local.sh           # run_benchmark workflow on one test dataset
```

## First observations on the test data (to discuss)

1. **Cell-level Poisson MCV behaves as expected.** On all count-based assays:
   perfect < smoothing methods < no denoising < shuffled.
2. **Log-normalised MSE (`mcv_mse`) ranks no denoising above every smoothing method.** The held-out
   10% has very few molecules per observation (≈20 for MERFISH/seqFISH/Xenium). Log CP10k of such sparse
   data is dominated by zeros, which a sparse prediction matches better than a smooth one. The same
   metric is in `task_denoising`. Options: MSE on rescaled counts, sqrt transform with the
   correction of Batson et al., or larger held-out fractions.
3. **The spatial kNN metrics compress differences as k grows.** Aggregation itself denoises, so at k = 50
   all methods approach no denoising. Absolute Poisson values depend on the magnitude of the counts and
   are only comparable within a dataset and k (scaling between controls handles this).
4. **`spatial_contrast` MSE and Pearson disagree.** MSE rewards shrinking contrast towards 0 when the
   held-out contrast is noisy, so smoothers win. Pearson is ≈0 for smoothers with k ≥ 10 (they remove
   local contrast by construction), and no denoising wins. A noise-aware version (e.g. contrast on
   aggregated held-out data, or Poisson-based) is likely needed.
5. **Negative binomial splitting with a global, per-gene overdispersion breaks the split.** No denoising
   scores about the same as the shuffled control. Method-of-moments overdispersion across all
   observations absorbs biological heterogeneity, so b is underestimated and the beta-binomial split
   scrambles cell identity. b should be estimated given a cell- or cluster-level mean (e.g. GLM-based).
6. **STARmap (`zstep10_0`) does not contain molecule counts** (≈440k per cell over 28 genes), so the
   Poisson loss is meaningless (≈ −1e4). Exclude it, or find the raw counts.
7. The oracle (`perfect_denoising`) gives MSE exactly 0 and contrast correlation exactly 1. The issue
   proposes an oracle that uses the *full* observed matrix (train + test) instead, which would be a less
   trivial upper bound.

## Open TODOs

* Methods from the issue: resolVI, DenoIST, MAGIC, ALRA, SAVER, scVI, biPCA, MIST (MAGIC, ALRA, SAVER
  can be ported from `task_denoising`).
* Full datasets: `scripts/create_resources/resources.sh` expects spatial common datasets at
  `s3://openproblems-data/resources/datasets/spatial/**`. The newest datasets repo stores spatial data
  as SpatialData zarr. `process_dataset` already reads the `table` of a SpatialData store.
* Upload test resources (LaminDB or S3) and point `info.test_resources` in `_viash.yaml` at them.
* Replace `thumbnail.svg`.
