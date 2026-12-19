# task_spatial_denoising x.y.z

## BREAKING CHANGES

* Version 2.0.0 of the OpenProblems task template (`info.task_template_version`,
  [MIGRATION.md](https://github.com/openproblems-bio/task_template/blob/main/MIGRATION.md)): full
  runs go to the de.NBI cluster through Seqera, with the datasets and results in LaminDB instead
  of S3. `scripts/create_resources/process_datasets.py` makes the task datasets from the spatial
  common datasets (each as it is and with 20% spillover), `collect_datasets.py` groups them, and
  `scripts/run_benchmark/run_full_denbi.py` runs the benchmark with `full_paramsets.yaml`;
  `fetch_lamin_run.py` lays a run out for `score_boards.py`. Removed: `resources.sh`,
  `full_datasets.sh`, `run_full_seqeracloud.sh`, `run_test_seqeracloud.sh`, `run_full_local.sh`,
  `fetch_full_run.sh` and `sync_resources.py` (`sync_resources.sh` calls
  `common/scripts/sync_resources`). `common` at the commit of the template's v2.0.0, the
  openproblems repository at v2.2.0, the Build workflow at viash-actions v7. `run_benchmark` takes
  `--component_uids` as `<namespace>/<name>:<uid>` strings and publishes the report as one
  directory. Test resources: the spatial common test datasets from the production instance, and
  `resources_test/task_spatial_denoising/mouse_brain_xenium`
  (`scripts/create_test_resources/mouse_brain_xenium.py`); `spatialsimbench_mobnew` (S3) is no
  longer used.

## NEW FUNCTIONALITY

* `score_boards.py --keep-resources`: methods that the given traces don't cover keep their runtime
  and memory from the existing `runtime_memory*.tsv` in the output directory. Without the flag,
  they are dropped. This lets a method be added with `--from-raw` to a board whose traces are gone.

* Method: `spavae` (spaVAE: a variational autoencoder whose latent space is partly under a Gaussian
  process prior over the spatial coordinates; posterior mean of its negative binomial decoder, on the
  scale of the training counts; source downloaded at a fixed commit). Run on all 200 test datasets
  and added to the boards in `results/latest`, scaled against the published controls: 0.59 in
  reconstruction and in spillover removal, 11th of 27 methods on both. No published score changes.
  It has no runtime or memory columns (see `results/latest/README.md`).

* `run_test_local.sh` uses `ci_paramsets.yaml` by default (`PARAMSETS=none` for the methods'
  config variants), so it runs through in reasonable time: with the configs' defaults DenoIST
  modelled all ~18,000 genes of whole-transcriptome datasets for hours. DenoIST's cap on
  whole-transcriptome data in `ci_paramsets.yaml` is now 1,000 genes (was 500), and SAVER
  predicts 1,000 genes (`pred_genes`, was 500).

* Sanity: the wrapper returns each gene's share `exp(LTQ)`, renormalised to sum to 1 per
  observation, times the library size, instead of the log-normal posterior mean
  `exp(LTQ + err^2/2)`, which inflated genes with uncertain estimates (on the Atera crop each cell's
  shares summed to about 34). Sanity rerun on every dataset; boards updated.

* Test dataset 44: a crop of 3,000 cells of the 10x Atera WTA preview of human cervical cancer
  (18,028 genes), with molecule positions, the first whole-transcriptome dataset that has them.
  `atera_cervical_cancer.py` reads it from the 89 GB 10x bundle with range requests and assigns
  molecules to cells with 10x's cell mask; uploaded as `gAt4s58zvNBy2tpU0000`.
  `upload_dataset.py --source <url>` records the file a dataset was made from as its input,
  registered by URL without copying it.

* Leaderboards: the spatial and within-type contrast columns are now the calibration slope
  `beta = sum(P T) / sum(P^2)` of the predicted against the held-out contrast (distance
  `|log beta|`), instead of the noise-corrected correlation. Training and held-out noise are
  independent, so the slope needs no noise subtraction, and it sees whether the contrast is shrunk
  to the true size. On the STpuppeteer simulations it ranks methods like the slope against the true
  expression (Spearman 0.93 and 0.80, against 0.72 and 0.36 for the correlation).
  `src/utils/contrast_metrics.py`; validation, the other candidates (cross-split direction, relative
  error, spatial power spectrum) and why they are not used: `docs/contrast_metrics.md`.
  `score_boards.py --contrast correlation` gives the earlier metric.

* Full-size datasets from LaminDB for the full runs: `scripts/create_resources/full_datasets.sh`
  exports every dataset of `crop_datasets.yaml` (`crop_datasets.py --full`: whole sections, with
  their molecule positions when they have them) and uploads them with state files;
  `resources.sh` runs `process_datasets` on them (clean and 20% spillover; the 30,000-observation
  patch cap stays). `crop_datasets.yaml` stays the one list of the datasets; `full_only` entries
  (the full sources of the hosted test datasets) are skipped by the quick check. `process_datasets`
  no longer drops SpatialData and h5ad inputs: its schema check (which reads AnnData zarr only)
  now runs on AnnData zarr inputs only. LaminDB is read anonymously.

* Full runs: `full_paramsets.yaml` caps SAVER's regression prediction (`pred_genes: 2000`) and
  DenoIST's genes (2,000, also on whole-transcriptome data), whose full-size runtimes were
  estimated at days per dataset otherwise; it names the methods that run with their defaults
  (incl. spARC and DecontX). `scripts/run_benchmark/check_paramsets.py` (Test workflow) keeps it in
  step with the methods' variants and arguments. Proseg gets `highmem`, Proseg and biPCA
  `hightime`. Estimated full-size runtime and memory: `docs/running_full_benchmark.md`.

* `docs/running_full_benchmark.md`: running the whole benchmark at full size on the OpenProblems
  cloud, for maintainers (prerequisites, commands, estimated runtime and memory per method, scoring,
  adding datasets and methods). `run_full_seqeracloud.sh` stores the predictions
  (`STORE_PREDICTIONS`, `--store_steps method`), and `scripts/run_benchmark/fetch_full_run.sh`
  downloads a full run in the layout `score_boards.py` reads, so its leaderboards are made as those
  of the test runs.

* Full runs on Seqera Cloud: `run_full_seqeracloud.sh` runs the benchmark on the task's datasets
  on S3 with `full_paramsets.yaml` (the methods' own defaults and variants, no gene caps or fast
  settings). `resources.sh` makes each dataset twice, as it is and with 20% simulated spillover
  (`<id>_spillover20`), with the new `--spillover_frac` and `--n_obs_limit` of `process_datasets`.
  DenoIST and Sanity get the `hightime` label. The README explains how the quick check differs.

* 21 more test datasets (43 in all): Zenodo sources of the openproblems-bio/datasets loaders
  (Slide-tags ×3, Slide-seqV2, Stereo-seq Drosophila, DBiT-seq, seqFISH, MERFISH human cortex),
  uploaded to `hackathon/spatial_denoising/`; the Stereo-seq mouse embryo (8 time points); and the
  Visium and Xenium RNA tables of the multimodal niche detection task. `crop_datasets.py` reads
  SpatialData tables and other layer and label names.

* Simulated spillover at the molecule level for datasets with molecule positions: the training
  molecules nearest to another cell are reassigned to it (`uns['spillover_mode']`: `molecules`).

* Molecule positions: for SpatialData inputs with `points/transcripts` (Xenium), the training data
  gets the positions of its molecules (`uns['transcripts']`; held-out molecules never included).
  DenoIST uses them; the `denoist_centroids` variant places every molecule at its cell's centre.

* `own_marker_retention_rel` compares the amount of a cell's own-marker expression with the
  training counts, not its share, which rose whenever a method removed other genes.

* Simulated spillover: `process_dataset --spillover_frac` moves a fraction of each observation's
  training molecules to its nearest neighbours, weighted by distance (held-out molecules unchanged), so
  molecular cross-validation can score how well methods remove molecules from the wrong cell. The
  Benchmark workflow also runs every dataset with 20% spillover (`<id>_spillover20`, twelve jobs),
  and the summary compares each method with and without it.
* Method: `celltype_spatial_smoothing`, spatial smoothing over nearby observations of the same
  k-means cluster of the training counts, so that smoothing does not mix cell types.
* Metric: `spatial_contrast_within_type`, as `spatial_contrast` but contrasting each observation
  only with nearby neighbours of the same cell type, so it scores whether a method keeps variation
  within a cell type across neighbourhoods.
* Metric: `marker_leakage` (foreign-marker removal and own-marker retention on cells bordering
  another cell type, relative to no denoising). Markers come from the spatial data itself
  (3-fold enrichment over every other type, detected in at least 10% of the type), not from a
  single-cell reference.

* The solution stores cell types (`obs['cell_type']`, never in the training data) for metrics:
  the dataset's labels (`--obs_cell_type`), or k-means clusters of the observed counts
  (`--n_cell_type_clusters`, default 8) if it has none; `uns['cell_type_source']` says which.
* The Benchmark workflow no longer runs on pull requests (only on `main` and by hand);
  `scripts/run_benchmark/cloud/` benchmarks a branch on a cloud machine instead.
* `results/latest/`: a leaderboard of the latest benchmark run in the style of the OpenProblems
  website (`scripts/run_benchmark/plot_leaderboard.py`), linked from the README.

* `alra_no_rescale`: ALRA without its final rescaling step, which inflated values and scored worse
  than no denoising on the squared-error metrics on the test datasets.

* Method: `truncated_svd`, a rank-k approximation of the sqrt-normalised counts, using ALRA's
  `choose_k` and its unthresholded matrix (ALRA without thresholding and rescaling).

* README: a table describing each method.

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

* Methods: `magic` (exact and approximate solver), `alra` and `saver`, adapted from
  `task_denoising` to the spatial task's files. R methods share `src/utils/prediction_io.R`.

* Method: `scvi` (posterior mean normalised expression, rescaled to each observation's training
  library size).

* Method: `resolvi` (unsupervised; corrected cell-intrinsic expression, rescaled to each
  observation's training library size).

* Method: `denoist` (removes counts likely to come from neighbouring cells or background; the
  transcript positions it needs are approximated by the cell centroids).

* Method: `bipca` (biwhitened PCA with optimal singular value shrinkage).

* Method: `mist` (region-specific rank-minimisation imputation of zeros; source downloaded at a
  fixed commit, with neighbours by distance rather than the Visium grid).

* `Benchmark` GitHub Actions workflow: runs the full benchmark on the test datasets and shows the
  scores on the run page (`scripts/run_benchmark/summarize_results.py`).

* Test datasets: six spatial transcriptomics datasets hosted by OpenProblems (two Visium, two Xenium,
  Slide-tags, MERFISH) from LaminDB and S3. Every component is tested on all of them
  (`src/utils/test_component.py`). `scripts/sync_resources.sh` downloads them locally.

* Benchmark test datasets: crops of 2,500 cells per section of larger OpenProblems datasets in
  LaminDB (CosMx, MERFISH, Xenium Prime 5K; `scripts/create_test_resources/crop_datasets.yaml`),
  made in the Benchmark workflow, which runs them in eight parallel jobs (with DenoIST and MIST on
  500 genes, `scripts/run_benchmark/ci_paramsets.yaml`).

* `process_dataset` reads SpatialData stores (table and dataset metadata), AnnData zarr and h5ad.
