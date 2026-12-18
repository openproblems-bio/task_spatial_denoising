# Running the full benchmark

For OpenProblems maintainers: how to run the whole benchmark at full size, score it and extend it.
The task follows version 2 of the OpenProblems task template
([MIGRATION.md](https://github.com/openproblems-bio/task_template/blob/main/MIGRATION.md)): full
runs go to the de.NBI cluster through Seqera Platform, and nf-lamin stores the datasets and results
in LaminDB. The launch scripts are those of the template, adapted to the task:

- `scripts/create_resources/process_datasets.py` makes the task datasets from the spatial common
  datasets, each as it is and with 20% simulated spillover;
- `scripts/create_resources/collect_datasets.py` groups them in a collection;
- `scripts/run_benchmark/run_full_denbi.py` runs the benchmark on that collection, with
  `scripts/run_benchmark/full_paramsets.yaml`.

The quick check (GitHub Actions, `run_test_local.sh`) only shows that every component runs; see
"Quick check and full runs" in the README for how it differs.

> **Not measured at full size.** Nothing has been run at full size yet (up to 30,000 observations
> per dataset). The runtime and memory in [Expected resources](#expected-resources) are
> extrapolated from runs on 500-observation crops, and the resource labels were set from them.
> Whoever runs the full benchmark first should check them against the run (see
> [After the first full run](#after-the-first-full-run)).

## Prerequisites

- [uv](https://docs.astral.sh/uv/): the scripts are uv scripts that get `common` as a dependency.
- The Seqera Platform CLI (`tw`), logged in to the `openproblems-bio` workspace (53907369739130),
  whose de.NBI compute environment the scripts use.
- A Lamin login (`lamin login`) with write access to the instance: the staging instance
  (`openproblems-bio/openproblems-staging`, `.lamin/current_instance`) by default.
- The repository built on the `build/main` branch (the Build workflow does this on every push to
  `main`), or a release (below); `--revision <branch or tag>` runs another build.

## Commands

From the root of the repository, each after the runs of the one before have finished:

```bash
# 1. task datasets: process_datasets on every spatial common dataset, clean and with 20% spillover
uv run scripts/create_resources/process_datasets.py

# 2. group them in the collection task_spatial_denoising/datasets/<version>
uv run scripts/create_resources/collect_datasets.py

# 3. the benchmark on that collection, storing the predictions for the leaderboards
uv run scripts/run_benchmark/run_full_denbi.py --store-steps method

# 4. after the run: download it and make the leaderboards
uv run scripts/run_benchmark/fetch_lamin_run.py run_<timestamp>
uv run scripts/run_benchmark/score_boards.py temp/full_runs/run_<timestamp> results/full/run_<timestamp>
```

`--dry-run` shows what a script would launch or store, `--test` runs it on the common test
datasets instead (to rehearse, published under `task_spatial_denoising/datasets/test/`), and
`--ids a,b` limits `process_datasets.py` to some datasets (`--no-spillover`: only as they are).

**Staging and production.** By default everything runs on the staging instance, which takes any
branch. The production instance (`openproblems-bio/openproblems`) only takes a release, and only
after the same steps ran on staging: run the Build workflow on `main` with a version (e.g.
`1.0.0`), tag the commit it adds to `release/1.0.x` as `v1.0.0`, and run the three scripts with
`--instance openproblems-bio/openproblems --revision v1.0.0` and `ALLOW_INSTANCE=1`, without
`--test`. After each run, check in the instance that it registered what it made: a run can succeed
on Seqera without registering anything.

### 1. Datasets: `process_datasets.py`

Launches the `process_datasets` workflow on the latest version of every common dataset that
matches `datasets/spatial/<id>/dataset.spatialdata.zarr`, twice: with `spillover_frac` 0 (id
`<id>`) and 0.2 (`<id>_spillover20`). Each is a run of its own, so LaminDB links each task
dataset to its common dataset. Each dataset is split into training and held-out molecules
(`process_dataset`), and sections of more than 30,000 observations are cropped to a spatially
contiguous patch of 30,000 (`n_obs_limit`). Output:
`task_spatial_denoising/datasets/<version>/<id>/{train,solution}.anndata.zarr`, where the version
is `vMAJOR.MINOR` for a release and `dev` otherwise.

The production instance has 51 spatial common datasets (Visium, Xenium mouse brain, DBiT-seq,
MERFISH, seqFISH, Slide-seqV2, Stereo-seq, Slide-tags); the staging instance has none, so on
staging only `--test` finds datasets. The task's other datasets (CosMx, Xenium Prime 5K and other
Xenium tissues, Atera, Visium HD, STARmap, ST, the simulations; `crop_datasets.yaml`) are in
`hackathon/spatial_denoising/` on staging and join the full run once they are common datasets (see
[Adding a dataset](#adding-a-dataset)). `process_dataset` leaves out a dataset it cannot process
without failing the run: compare the datasets `collect_datasets.py` lists with the ones expected.

### 2. Collection: `collect_datasets.py`

Groups the latest version of every complete task dataset (train and solution) under
`task_spatial_denoising/datasets/<version>/` in the collection with that key. A dataset that
misses a file, e.g. because its run failed, is left out and listed.

### 3. Benchmark: `run_full_denbi.py`

Registers every method and metric as a transform in LaminDB, then runs `run_benchmark` on every
dataset in the latest collection of the revision's version (`--datasets <uid>` for another), with
the parameter sets of `scripts/run_benchmark/full_paramsets.yaml`, read from GitHub at the commit
that runs (the methods' defaults and variants, with gene caps for SAVER and DenoIST, see below;
`PARAMSETS=<file>` or `PARAMSETS=none` for others). Results go to
`task_spatial_denoising/runs/run_<timestamp>/` in the instance:

- `results/`: `score_uns.yaml`, `dataset_uns.yaml`, `method_configs.yaml`, `metric_configs.yaml`,
  `task_info.yaml` (the inputs of the OpenProblems website, as for every task) and `runs.yaml`
  (every method and metric run, whether it succeeded, and the version of its component);
- `report/`: the report of the run;
- with `--store-steps method`: `<dataset>/<method>/<paramset>/prediction.anndata.zarr`, the
  prediction of every method run. They are dense (observations x genes): up to ~5 GB for a
  whole-transcriptome dataset of 30,000 observations, and of the order of 1 TB for the whole run.

Nextflow's trace stays on the cluster (`/vol/scratch/results/<prefix>/`);
`common/scripts/fetch_denbi_run` fetches it.

### 4. Leaderboards: `fetch_lamin_run.py` and `score_boards.py`

The task's leaderboards (reconstruction and spillover boards, per assay, with runtime and memory)
are made by `scripts/run_benchmark/score_boards.py` from the predictions, the training and the
held-out data of a run, not from `score_uns.yaml`. `score_boards.py` reads a run directory laid
out as by the local test runs (`temp/test_benchmark/<dataset>/`, predictions under `work/`).
`fetch_lamin_run.py <run id> [<run dir>]` downloads a full run (its stored predictions and the
datasets it used) and lays it out that way; `--only <regex>` limits it. Then:

```bash
uv run scripts/run_benchmark/score_boards.py <run dir> <output dir>
```

writes `leaderboard_reconstruction.png/.svg/.tsv`, `leaderboard_spillover.*`, `raw_scores.tsv`,
`scaled_scores.tsv` and `runtime_memory.tsv` (from `<run dir>/trace.txt`, if it was fetched from
the cluster). `score_boards.py` needs the predictions (so the run must have stored them), the
solution files (held-out counts, cell types for the marker metrics) and, for the spillover board,
the `_spillover20` datasets; it runs on a laptop for a few datasets and takes tens of GB of memory
and some hours for a whole full run. The README's "Latest results" and `results/latest/` show the
boards of the test runs; boards of a full run would go next to them (e.g. `results/full/<run id>/`).
The assay of a common dataset id is not yet among the labels `score_boards.py` knows (it knows the
ids of the test runs), so the per-assay boards of a full run need those labels added. The other
options of `score_boards.py` (`--subset`, `--truth true_mu`, `--negcontrol-dir`, ...) are described
at the top of the script.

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

Labels in `common/nextflow_helpers/labels_denbi.config`: lowmem 20 GB, midmem 50 GB, highmem
100 GB, veryhighmem 200 GB (doubled and tripled on the second and third attempt after running out
of memory, up to a node's 480 GB); lowcpu 5, midcpu 15, highcpu 30 CPUs on 64-CPU nodes; `gpu`:
32 CPUs, 115 GB and one T4 GPU in the `gpu` partition. The time labels (lowtime, midtime, hightime)
are not limits there: `labels_denbi.config` defines no time limits.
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

1. Fetch the run's trace from the cluster (`common/scripts/fetch_denbi_run`) and read it
   (`realtime`, `peak_rss`, `exit`, `attempt` of every task), or let `score_boards.py` write
   `runtime_memory.tsv` (mean runtime and peak memory per method) from it.
2. Look for tasks that ran out of memory (exit 137 or 139, retried with more memory), failed on
   all attempts (`runs.yaml`: `status: failed`), or ran for more than a day.
3. Raise or lower the method's labels in `src/methods/<id>/config.vsh.yaml` (memory labels), and
   replace the estimates in the table above with the measured values.

## Adding a dataset

A full run uses the spatial common datasets in LaminDB, made by
[openproblems-bio/datasets](https://github.com/openproblems-bio/datasets). To add one:

1. Add a loader for it to openproblems-bio/datasets, which publishes it as
   `datasets/spatial/<source>/<assay>/<name>/dataset.spatialdata.zarr` (with raw counts,
   coordinates, the dataset metadata and, for molecule positions, `points/transcripts`).
   `docs/openproblems_datasets_pr/` has a prepared pull request for the task's other datasets.
2. Once it is in the instance, `process_datasets.py --ids <id>` makes its task datasets and
   `collect_datasets.py` adds them to the collection.
3. For the quick check, add an entry to `scripts/create_test_resources/crop_datasets.yaml` (`id`,
   `uid`, `assay`, and `section_column`, `label_column`, `layer`, `negative_controls` as needed):
   it then crops it (`full_only: true` keeps it out of the quick check).

## Adding a method

See "Adding a method" in the README. For full runs, also:

- give it resource labels that fit 30,000 observations of a whole-transcriptome dataset (see the
  table above), and `gpu` if it needs a GPU;
- if it has `info.variants`, list them in `scripts/run_benchmark/full_paramsets.yaml` (with the
  method's defaults, or caps where it would take more than about a day); otherwise name it among the
  methods run with their defaults in the header of that file. `check_paramsets.py` (Test workflow)
  fails until it is listed or named;
- register it in `src/workflows/run_benchmark` (config and `main.nf`), as for the quick check.
