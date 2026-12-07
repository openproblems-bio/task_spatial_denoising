# task_spatial_denoising x.y.z

## NEW FUNCTIONALITY

* Initial task structure, based on `task_template` (viash 0.9.7, AnnData zarr files, json scores).

* `data_processors/process_dataset`: Poisson (binomial thinning) and negative binomial (beta-binomial)
  count splitting, with an optional spatially contiguous crop and gene limit.

* Metrics: `mcv` (Poisson loss and sqrt MSE with the Batson et al. correction, per cell or spot), `mcv_spatial_knn` (gain over
  no denoising after aggregating over spatial kNN neighbourhoods with k = 5, 15, 50, so that scores are
  comparable across datasets and scales), `spatial_contrast` (noise-corrected recovery of the
  difference between each observation and its spatial neighbours, in count space).

* `negative_binomial` splitting estimates overdispersion around k-means cluster means by default
  (`--nb_dispersion cluster`); `global` is kept for comparison.

* The solution stores the training counts (`layers['train_counts']`) for baseline-relative metrics.

* Control methods: `perfect_denoising`, `observed_counts`, `no_denoising`, `shuffled_denoising`.

* Methods: `spatial_knn_smoothing`, `expression_knn_smoothing` (average library-size-normalised
  profiles, rescaled to each observation's own library size).

* Test resources for eight assays (Visium, Xenium, MERFISH, seqFISH, STARmap, Slide-seqV2, Stereo-seq,
  DBiT-seq), created by `scripts/create_test_resources/spatial_test_datasets.py`.

* Component tests build their inputs from a public common Visium test dataset
  (`src/utils/test_component.py`), until task-specific test resources are uploaded.
