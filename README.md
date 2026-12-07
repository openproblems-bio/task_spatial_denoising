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
| `process_dataset` | data processor | largest batch → optional contiguous spatial crop → `poisson` (binomial thinning) or `negative_binomial` (beta-binomial, overdispersion estimated around cluster means) split |
| `mcv` | metric | `mcv_poisson`, `mcv_sqrt_mse` (sqrt scale with the Batson et al. correction) per cell or spot, raw losses |
| `mcv_spatial_knn` | metric | gain over no denoising, `1 - loss(method) / loss(no denoising)`, after summing each observation with its k nearest spatial neighbours, k = 5, 15, 50 (Poisson deviance and corrected sqrt MSE) |
| `spatial_contrast` | metric | local contrast (observation − mean of 10 spatial neighbours) in count space, corrected for held-out Poisson noise: error gain over no denoising, and correlation with the true contrast |
| `perfect_denoising` | control | held-out counts rescaled to the training scale (exact oracle) |
| `observed_counts` | control | all observed counts (train + held-out) rescaled to the training scale (realistic oracle) |
| `no_denoising` | control | training counts as-is (uncorrected) |
| `shuffled_denoising` | control | training profiles permuted across observations |
| `spatial_knn_smoothing` | method | mean of library-size-normalised profiles over k spatial neighbours, rescaled to the observation's own library size (variants k = 5, 10, 15) |
| `expression_knn_smoothing` | method | the same over k neighbours in PCA space of log CP10k |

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
python scripts/run_benchmark/run_test_native.py --split_method negative_binomial                         # cluster-based overdispersion
python scripts/run_benchmark/run_test_native.py --split_method negative_binomial --nb_dispersion global  # for comparison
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

## Results on the test data

Median over the 7 count-based test datasets (STARmap excluded, see below), Poisson split, from
`python scripts/run_benchmark/run_test_native.py`. For the `_rel` metrics, 0 = no denoising,
1 = exact oracle, negative = worse than no denoising.

| metric | perfect | observed counts | no denoising | shuffled | expression kNN | spatial kNN k=5 | k=10 | k=15 |
|---|---|---|---|---|---|---|---|---|
| `mcv_poisson` (↓) | 0.046 | 0.144 | 0.374 | 0.617 | 0.207 | 0.246 | 0.209 | 0.197 |
| `mcv_sqrt_mse` (↓) | 0.0026 | 0.044 | 0.054 | 0.114 | 0.052 | 0.073 | 0.074 | 0.075 |
| `mcv_knn5_poisson_rel` (↑) | 1 | 0.53 | 0 | −0.67 | 0.37 | 0.22 | 0.28 | 0.30 |
| `mcv_knn15_poisson_rel` (↑) | 1 | 0.37 | 0 | −0.68 | 0.21 | 0.13 | 0.17 | 0.20 |
| `mcv_knn50_poisson_rel` (↑) | 1 | 0.26 | 0 | −1.01 | 0.06 | −0.02 | 0.01 | 0.02 |
| `mcv_knn5_sqrt_mse_rel` (↑) | 0.95 | 0.18 | 0 | −0.48 | 0.036 | 0.012 | 0.020 | 0.017 |
| `mcv_knn50_sqrt_mse_rel` (↑) | 0.96 | 0.18 | 0 | −1.08 | −0.017 | −0.034 | −0.057 | −0.055 |
| `spatial_contrast_mse_rel` (↑) | 1* | 1* | 0 | −1.99 | 0.59 | 0.27 | 0.22 | 0.25 |
| `spatial_contrast_pearson` (↑) | 1* | 1* | 0.67 | −0.01 | 0.79 | 0.55 | 0.46 | 0.50 |

\* clipped, see 3. The median hides assay differences, e.g. `mcv_sqrt_mse` per dataset: spatial
smoothing beats no denoising on seqFISH, Slide-seqV2, Stereo-seq, Visium and DBiT-seq, but clearly
loses on MERFISH human cortex (0.073 vs 0.051), where neighbouring cells are often of different types.

1. **Cell-level Poisson MCV behaves as expected.** Exact oracle < observed counts < smoothing methods <
   no denoising < shuffled, on every count-based assay.
2. **Spatial scale: gains shrink as k grows, which is expected.** Summing over neighbours already removes
   noise, so at k = 50 every method is close to no denoising. The raw losses also depend on the depth
   of the dataset and on k, so they are only comparable within one dataset and one k. `mcv_spatial_knn`
   therefore reports each method's gain over no denoising at the same dataset and k. These gains are
   comparable across datasets, and their decay with k shows how far a method's gain extends to
   coarser resolutions. The raw losses are in the component logs.
3. **Local contrast, noise-corrected.** The first version (log CP10k, uncorrected) disagreed with itself:
   MSE rewarded flattening local differences, while the correlation was near zero for any smoother. It
   is now computed in count space, with the Poisson noise of the held-out contrast subtracted. This gives
   an unbiased error against the true contrast, and a correlation that is not attenuated by held-out
   noise. The correction assumes that the prediction is independent of the held-out counts. That is not
   true for the two positive controls, whose unclipped scores overshoot (gain ≈ 9.8 for the exact
   oracle), so scores are clipped to their declared range. Open question: the contrast is computed on
   counts, so it includes differences in cell size or depth between neighbours. Contrast on
   size-normalised profiles would isolate differences in composition.
4. **Log CP10k MSE was replaced with a corrected sqrt MSE.** The log CP10k MSE ranked no denoising above
   every smoother. Two causes:
   * Log CP10k of the very sparse held-out data (≈20 molecules per observation for imaging assays) is
     biased towards zero. Now: sqrt of counts, no per-cell normalisation, comparing sqrt(held-out) with
     E[sqrt(Poisson(prediction))] (Batson et al. 2019), whose expected loss is minimised by the true
     rate. On simulated Poisson data the naive sqrt MSE prefers a prediction shrunk to 0.8× the true
     rate, while the corrected version picks the true rate.
   * The first kNN baselines averaged raw counts, so each observation inherited its neighbours' library
     size. They now average size-normalised profiles and rescale to the observation's own depth, which
     is what kNN smoothing methods do. With both fixes, smoothers beat no denoising on sqrt MSE on most
     assays.

   The sqrt MSE includes the irreducible Poisson noise of the held-out counts, so its gains are much
   smaller than for the Poisson deviance, and the exact oracle scores 0.95 rather than 1.
5. **Negative binomial splitting needs overdispersion estimated around cluster means.** With one global
   mean per gene, between-cluster expression differences are absorbed into overdispersion (median b
   0.16 to 2.0), and the split scrambles the identity of observations. No denoising then scores about
   the same as shuffled (MERFISH 0.86 vs 0.93). With k-means cluster means (`--nb_dispersion cluster`,
   the default), b is 5 to 20× larger and no denoising is clearly better than shuffled again (MERFISH
   0.22 vs 0.86). A per-cell model (e.g. GLM with spatial or latent covariates) is a possible next step.
6. **Two positive controls.** `perfect_denoising` (the held-out counts) is trivially perfect.
   `observed_counts` (all observed molecules) is a realistic upper reference: on the Poisson metrics,
   methods currently close about a third to two thirds of the gap between no denoising and it.
7. **STARmap (`zstep10_0`) does not contain molecule counts** (≈440k per cell over 28 genes). Every
   count-based metric is meaningless on it (Poisson losses ≈ −1e4, gains in the thousands). Exclude it,
   or find the raw counts.

## Open TODOs

* Methods from the issue: resolVI, DenoIST, MAGIC, ALRA, SAVER, scVI, biPCA, MIST (MAGIC, ALRA, SAVER
  can be ported from `task_denoising`).
* Full datasets: `scripts/create_resources/resources.sh` expects spatial common datasets at
  `s3://openproblems-data/resources/datasets/spatial/**`. The newest datasets repo stores spatial data
  as SpatialData zarr. `process_dataset` already reads the `table` of a SpatialData store.
* Upload test resources (LaminDB or S3) and point `info.test_resources` in `_viash.yaml` at them.
* Replace `thumbnail.svg`.
