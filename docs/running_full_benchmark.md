# Running the full benchmark

For OpenProblems maintainers: how to run the whole benchmark at full size on the OpenProblems
cloud (Seqera Platform, AWS Batch), score it and extend it. The scripts follow those of the other
OpenProblems tasks (e.g. task_batch_integration, task_label_projection): `resources.sh` launches
`process_datasets` with `tw`, `run_full_seqeracloud.sh` launches `run_benchmark`, both with
`common/nextflow_helpers/labels_tw.config`, and the methods that need a GPU carry the `gpu` label.

The quick check (GitHub Actions, `run_test_local.sh`) only shows that every component runs; see
"Quick check and full runs" in the README for how it differs.

> **Not measured at full size.** Nothing has been run at full size yet (up to 30,000 observations
> per dataset). The runtime and memory in [Expected resources](#expected-resources) are
> extrapolated from runs on 500-observation crops, and the resource labels were set from them.
> Whoever runs the full benchmark first should check them against the run's trace (see
> [After the first full run](#after-the-first-full-run)).

## Prerequisites

- The Seqera Platform CLI (`tw`) with access to the OpenProblems workspace (53907369739130) and
  its AWS compute environments (the IDs are in the scripts).
- The AWS CLI with write access to `s3://openproblems-data/resources/task_spatial_denoising/`.
- [uv](https://docs.astral.sh/uv/), for the Python scripts (they declare their own dependencies).
- No LaminDB account: the datasets are read anonymously from the instance
  `openproblems-bio/openproblems-staging` (checked with an empty home directory, so no stored
  credentials, on 11 Dec 2026). With a `lamin login` the same reads work too.
- The repository built on the `build/main` branch (the Build workflow does this on every push to
  `main`); `REVISION=<branch or tag>` runs another build.
- For the dataset export: a machine with about 100 GB of free disk and, for the largest datasets,
  tens of GB of memory (see step 1).

## Commands

From the root of the repository:

```bash
# 1. export the datasets from LaminDB at full size and upload them (once per dataset version)
scripts/create_resources/full_datasets.sh            # or: full_datasets.sh <id> ... for some

# 2. split them into training and held-out data, clean and with 20% spillover, on Seqera
scripts/create_resources/resources.sh                # two Seqera runs: clean and 20% spillover

# 3. run the benchmark on Seqera
scripts/run_benchmark/run_full_seqeracloud.sh

# 4. after the run: download it and make the leaderboards
scripts/run_benchmark/fetch_full_run.sh run_<date> temp/full_runs/run_<date>
uv run scripts/run_benchmark/score_boards.py temp/full_runs/run_<date> results/full/run_<date>
```

### 1. Datasets: `full_datasets.sh`

The task's datasets are listed in one place, `scripts/create_test_resources/crop_datasets.yaml`:
each entry is a LaminDB artifact (uid), its assay, the column of its sections, its labels and
counts layer. The quick check crops 2,500 observations of every section from it; the full run uses
the same entries whole. `full_datasets.sh` runs `crop_datasets.py --full`, which writes, per
section (a dataset with several sections gives `<id>_<section>`):

- `dataset.spatialdata.zarr` when the source has molecule positions (`points/transcripts`, e.g.
  Xenium, CosMx, Stereo-seq cell bins): the table and the molecules of the section, so that DenoIST
  and Proseg get them and the simulated spillover moves molecules (not counts);
- otherwise `dataset.h5ad`;
- and a `state.yaml` (`id`, `output_dataset`).

It uploads them to `s3://openproblems-data/resources/task_spatial_denoising/full_inputs/`
(`FULL_INPUTS`). Entries marked `full_only: true` are the full sources of the hosted test
datasets of the quick check; they are only exported here. About 110 sections in all. The LaminDB
artifacts total about 35 GB; the largest are the CosMx colorectal store (11 GB, 6 sections), the
Stereo-seq mouse embryo (7 GB, 8 time points) and three whole Xenium mouse brain sections (4 GB and
~60M molecules each). Datasets already written are skipped, so the script can be rerun after a
failure; a dataset that fails is reported at the end and the others are still written.

### 2. Training and held-out data: `resources.sh`

Runs the `process_datasets` workflow twice on the uploaded inputs (`INPUT_STATES`): with
`spillover_frac` 0 and 0.2. Each dataset is split into training and held-out molecules
(`process_dataset`), and sections of more than 30,000 observations are cropped to a spatially
contiguous patch of 30,000 (`n_obs_limit`; set it in `settings` to change it). The spillover
version gets the id `<id>_spillover20`. Output:
`s3://openproblems-data/resources/task_spatial_denoising/datasets/<id>/{train,solution}.anndata.zarr`
and `state.yaml`.

`INPUT_STATES` can name other inputs too, e.g. common datasets published by
openproblems-bio/datasets: any state file whose `output_dataset` is a SpatialData store, an AnnData
zarr store or an h5ad file with `layers['counts']` and `obsm['spatial']`.

### 3. Benchmark: `run_full_seqeracloud.sh`

Runs `run_benchmark` on every dataset in `.../datasets/`, with the parameter sets of
`scripts/run_benchmark/full_paramsets.yaml` (the methods' defaults and variants, with gene caps for
SAVER and DenoIST, see below). Results go to
`s3://openproblems-data/resources/task_spatial_denoising/results/run_<date>/`:

- `score_uns.yaml`, `dataset_uns.yaml`, `method_configs.yaml`, `metric_configs.yaml`,
  `task_info.yaml`: the inputs of the OpenProblems website, as for every task;
- `runs.yaml`: every method and metric run, whether it succeeded and the resources it used;
- `trace.txt`: Nextflow's trace (runtime, peak memory of every task);
- `<dataset>/<method>/<paramset>/prediction.anndata.zarr`: the prediction of every method run
  (`STORE_PREDICTIONS`, on by default; `STORE_PREDICTIONS= run_full_seqeracloud.sh` switches it
  off). They are dense (observations x genes): up to ~5 GB for a whole-transcriptome dataset of
  30,000 observations, and of the order of 1 TB for the whole run.

### 4. Leaderboards: `fetch_full_run.sh` and `score_boards.py`

The task's leaderboards (reconstruction and spillover boards, per assay, with runtime and memory)
are made by `scripts/run_benchmark/score_boards.py` from the predictions, the training and the
held-out data of a run, not from `score_uns.yaml`. `score_boards.py` reads a run directory laid
out as by the local test runs (`temp/test_benchmark/<dataset>/`, predictions under `work/`).
`fetch_full_run.sh <run id> [<run dir>]` downloads a full run (with its stored predictions and the
datasets it used) and lays it out that way; `ONLY_DATASETS=<egrep pattern>` limits it. Then:

```bash
uv run scripts/run_benchmark/score_boards.py <run dir> <output dir>
```

writes `leaderboard_reconstruction.png/.svg/.tsv`, `leaderboard_spillover.*`, `raw_scores.tsv`,
`scaled_scores.tsv` and `runtime_memory.tsv` (from `<run dir>/trace.txt`). `score_boards.py` needs
the predictions (so the run must have stored them), the solution files (held-out counts, cell types
for the marker metrics) and, for the spillover board, the `_spillover20` datasets; it runs on a
laptop for a few datasets and takes tens of GB of memory and some hours for a whole full run. The
README's "Latest results" and `results/latest/` show the boards of the test runs; boards of a full
run would go next to them (e.g. `results/full/<run id>/`). The other options of `score_boards.py`
(`--subset`, `--truth true_mu`, `--negcontrol-dir`, ...) are described at the top of the script.

## Expected resources

**Unmeasured at full size.** Extrapolated from Nextflow's traces of the crop runs on the team's
cloud machine (~28,000 tasks on 500-observation crops of ~110 sections, each task limited to
2 CPUs; `~/bigrun*/results/trace_*.txt`), with the fast settings of `ci_paramsets.yaml`, and from
the methods' algorithms and documentation. The 500-observation columns are measured, the
30,000-observation columns are estimates that assume runtime proportional to the number of
observations (unless noted) and half of linear speed-up from 2 CPUs to the labelled CPUs
(lowcpu 5, midcpu 15, highcpu 30; GPU nodes 16). The slowest crops are those of
whole-transcriptome data (Visium, ST, Slide-seq, Stereo-seq; ~20,000 genes); at full size, these
have up to 5,000 observations (Visium) or 30,000 (Slide-seq, Stereo-seq), imaging panels
(Xenium, CosMx, MERFISH) 300 to 5,000 genes.

| Method | Labels | 500 obs., 2 CPUs: median / max time, max memory | Estimate at 30,000 obs. (labelled resources) | Notes |
|---|---|---|---|---|
| ALRA | midtime, highmem, midcpu | 21 s / 92 s, 1.9 GB | < 30 min, 20-30 GB | randomised SVD of the dense matrix |
| biPCA | hightime, highmem, midcpu | 30 s / 27 min, 2.3 GB | up to ~7 h, 30-50 GB | Sinkhorn scaling and SVD of the dense matrix |
| Cell-type spatial smoothing | midtime, midmem, lowcpu | 4 s / 17 s, 1.0 GB | < 30 min, < 20 GB | |
| DCA | hightime, midmem, midcpu | 49 s / 7 min, 1.3 GB | ~2 h, ~10 GB | TensorFlow 2.4 on CPU |
| DecontX | midtime, midmem, lowcpu | not in the crop runs (added after them) | < 1 h, < 20 GB (from celda's documentation: minutes for ~10,000 cells) | |
| DenoIST | hightime, highmem, midcpu | 41 s / 21 min, 3.7 GB (1 initialisation, ≤ 2,000 genes) | 10 initialisations, ≤ 2,000 genes: typically 5-15 h, up to ~2 days (Visium HD, 2,000 genes), 20-60 GB | slowest method; 3 variants |
| Expression kNN smoothing | midtime, midmem, lowcpu | 4 s / 18 s, 0.9 GB | < 30 min, < 20 GB | |
| MAGIC (exact, approximate) | midtime, highmem, midcpu | 7 s / 33 s, 1.3 GB | < 1 h, 30-40 GB | exact: dense observation x observation kernel (7 GB at 30,000) |
| MIST | hightime, midmem, midcpu, gpu | 17 s / 79 s, 3.0 GB (500 genes, 2 experts) | 2,000 genes, 5 experts: 2-13 h, < 20 GB | rank minimisation on the GPU |
| Proseg | hightime, highmem, midcpu | 3 s / 9.5 min, 1.0 GB | 1-3 h, up to ~60 GB | scales with molecules; only datasets with molecule positions |
| resolVI | hightime, midmem, lowcpu, gpu | 72 s / 2.3 min, 2.7 GB | 1-2 h, 10-20 GB | |
| Sanity | hightime, midmem, midcpu | 97 s / 10.5 min, 0.9 GB | ~3 h, 20-30 GB (midmem retries with 100 GB) | scales with observations x genes |
| SAVER | hightime, highmem, highcpu | 5 min / 25 min, 1.4 GB (500 predicted genes) | 2,000 predicted genes: 3-14 h, ~30 GB | with every gene predicted: several days (see below) |
| scVI | hightime, midmem, lowcpu, gpu | 33 s / 84 s, 5.1 GB | ~1 h, 10-20 GB | fewer epochs on more cells (scvi-tools default) |
| SEDR | midtime, midmem, lowcpu, gpu | not in the crop runs (36-46 s, 2 GB on the test datasets) | < 1 h, < 20 GB | sparse graph |
| spARC | hightime, highmem, midcpu | not in the crop runs (10-17 s, < 1 GB on 500 obs.) | 0.5-2 h, ~50 GB | dense observation x observation matrices, time ~ n³ |
| SpotClean | midtime, midmem, midcpu | not in the crop runs (25-65 s, 1.4 GB on 500 obs.; 4.4 min, 2.5 GB on a 2,500-spot crop) | Visium only (up to ~5,000 spots): < 1 h, < 20 GB; other assays return the training counts in seconds | dense spot x spot matrices, time ~ genes x spots² |
| Spatial kNN smoothing (k 5, 10, 15) | midtime, midmem, lowcpu | 3 s / 9 s, 0.8 GB | < 15 min, < 20 GB | |
| STAGATE | hightime, midmem, lowcpu, gpu | 19 s / 37 s, 2.5 GB | < 1 h, < 20 GB | |
| Truncated SVD | midtime, highmem, midcpu | 18 s / 81 s, 1.7 GB | < 30 min, ~20 GB | |
| Control methods | midtime, midmem, lowcpu | 3 s / 9 s, 0.8 GB | < 15 min, < 20 GB | |
| Metrics | midtime, midmem/highmem, lowcpu/midcpu | 3-5 s / 20 s, 1.5 GB | < 30 min, up to ~25 GB (contrast metrics) | |
| process_dataset | midtime, highmem, midcpu | | < 1 h, 20-40 GB for a whole Xenium section with ~60M molecules | |

Labels in `labels_tw.config`: lowmem 20 GB, midmem 50 GB, highmem 100 GB, veryhighmem 200 GB
(doubled and tripled on the second and third attempt after running out of memory);
lowcpu 5, midcpu 15, highcpu 30 CPUs; `gpu`: 16 CPUs and 1 GPU on the GPU queue. The time labels
(lowtime, midtime, hightime) are not limits on AWS: `labels_tw.config` defines no time limits.
A whole run is about 220 datasets (110 sections, clean and with spillover) x 30 method runs and
6 metric components per prediction; DenoIST (3 variants) and SAVER dominate the compute.

**Caps in `full_paramsets.yaml`.** Two methods would take days per dataset with all genes:

- SAVER predicts every gene from all others (a Poisson LASSO per gene). At 500 observations and
  500 predicted genes, the slowest whole-transcriptome crop took 25 min on 2 CPUs; at 30,000
  observations and ~20,000 predicted genes that is ~2,400 times more, several days on 30 CPUs. The
  full runs predict the 2,000 genes with the most counts (`pred_genes: 2000`, SAVER's own speed-up);
  the other genes get SAVER's estimate under its null model. All genes are denoised.
- DenoIST models every gene and is built for imaging panels. The full runs use at most 2,000 genes
  (every gene of panels up to 2,000 genes; the 2,000 with the most counts of Xenium Prime 5K and
  whole-transcriptome data); the other genes keep their observed counts. With its default 10
  initialisations it remains the slowest method. If that is too long, `n_inits: 3` in its three
  paramsets cuts it about threefold.

**Methods with a size limit.** spARC builds dense observation x observation matrices: about 7 GB
each at 30,000 observations and ~50 GB in all, within `highmem`. Raising `n_obs_limit` above
~40,000 would need `veryhighmem` for spARC, and MAGIC's exact solver grows the same way.

### After the first full run

The labels above were set from estimates. After the first full run:

1. `scripts/run_benchmark/fetch_full_run.sh <run id>` and
   `score_boards.py` write `runtime_memory.tsv` (mean runtime and peak memory per method), or read
   `trace.txt` directly (`realtime`, `peak_rss`, `exit`, `attempt` of every task).
2. Look for tasks that ran out of memory (exit 137 or 139, retried with more memory), failed on
   all attempts (`runs.yaml`: `status: failed`), or ran for more than a day.
3. Raise or lower the method's labels in `src/methods/<id>/config.vsh.yaml` (memory labels), and
   replace the estimates in the table above with the measured values.

## Adding a dataset

1. Upload the dataset to LaminDB (instance `openproblems-bio/openproblems-staging`) as an AnnData
   or SpatialData artifact with raw counts (`layers['counts']`, or name the layer with `layer`),
   coordinates in `obsm['spatial']`, and the dataset metadata (`dataset_name`, `dataset_summary`,
   `dataset_description`, `dataset_organism`, ...) in `uns` or the store's attributes. For molecule
   positions, a SpatialData store with `points/transcripts` (columns `x`, `y`, `feature_name`,
   `cell_id`) and `obs['cell_id']` in the table. Better still, add a loader to
   openproblems-bio/datasets (see `docs/openproblems_datasets_pr/`).
2. Add an entry to `scripts/create_test_resources/crop_datasets.yaml` (`id`, `uid`, `assay`, and
   `section_column`, `label_column`, `layer`, `negative_controls` as needed). The quick check then
   crops it (this changes the quick check's datasets; `full_only: true` keeps it out of the quick
   check).
3. `scripts/create_resources/full_datasets.sh <id>`, then `resources.sh` (it reprocesses every
   dataset; to process only the new one, set `INPUT_STATES` to its state file).

## Adding a method

See "Adding a method" in the README. For full runs, also:

- give it resource labels that fit 30,000 observations of a whole-transcriptome dataset (see the
  table above), and `gpu` if it needs a GPU;
- if it has `info.variants`, list them in `scripts/run_benchmark/full_paramsets.yaml` (with the
  method's defaults, or caps where it would take more than about a day); otherwise name it among the
  methods run with their defaults in the header of that file. `check_paramsets.py` (Test workflow)
  fails until it is listed or named;
- register it in `src/workflows/run_benchmark` (config and `main.nf`), as for the quick check.
