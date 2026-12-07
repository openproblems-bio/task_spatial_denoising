# task_spatial_denoising x.y.z

## NEW FUNCTIONALITY

* Initial task structure, based on `task_template` (viash 0.9.7, AnnData zarr files, json scores).

* `data_processors/process_dataset`: Poisson (binomial thinning) and negative binomial (beta-binomial)
  count splitting, with an optional spatially contiguous crop and gene limit.

* Metrics: `mcv` (Poisson loss and log-normalised MSE per cell or spot), `mcv_spatial_knn` (the same
  after aggregating over spatial kNN neighbourhoods with k = 5, 15, 50), `spatial_contrast` (recovery of
  the difference between each observation and its spatial neighbours).

* Control methods: `perfect_denoising`, `no_denoising`, `shuffled_denoising`.

* Methods: `spatial_knn_smoothing`, `expression_knn_smoothing`.

* Test resources for eight assays (Visium, Xenium, MERFISH, seqFISH, STARmap, Slide-seqV2, Stereo-seq,
  DBiT-seq), created by `scripts/create_test_resources/spatial_test_datasets.py`.

* `scripts/run_benchmark/run_test_native.py`: runs every method and metric on the test datasets without
  Docker or Nextflow, for developing metrics.
