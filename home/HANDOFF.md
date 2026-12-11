# Handoff: spatial denoising benchmark, autonomous run until the cloud machine shuts down

You are taking over work on **openproblems-bio/task_spatial_denoising** (OpenProblems, Space Hack 5.0)
for Wes Lewis (GitHub `wes-lewis`). Work alone and without asking questions; the user checks in
occasionally. This file is your brief. Keep `~/AGENT_LOG.md` up to date (what you did, what is running,
what failed, what is next) so the user, or a fresh session after a restart, can pick up from it.

## 0. Deadline and priorities

- **Machine shutdown:** read `~/DEADLINE` (a UTC timestamp written by the user). If it is missing,
  assume **2026-12-11 04:00 UTC** (11 pm EST on 10 December), the earliest it could be.
- **Everything that needs this machine's compute must finish before then.** Code, READMEs and PRs can
  continue after it is gone only if you are running somewhere else; assume you are not.
- **The user wants every item below done and in the big run.** Make room for them by shrinking the
  run, not by dropping items:
  - First, use fast settings for the slow methods: fewer genes, epochs, experts, inits and variants.
    Their cost is mostly per gene.
  - Then use smaller crops, but not below about 1,000 cells for the big run (500 is only for the
    safety run). Below that the marker and within-type metrics get too few cells, and learned
    models underfit.
  - A weaker benchmark that covers everything is better than a full-power one that covers less.
    Note the nerfed settings in the README.
- **The final big run is the main deliverable.** Launch it no later than
  `deadline − 1.5 × (estimated run time) − 1 h`. Size the run so that this leaves enough time for all
  items to be merged first. Anything still unfinished at launch is left as an open PR or listed in
  `~/AGENT_LOG.md`.
- **Safety net:** start a quick run of current `main` on all datasets at the reduced size now
  (section 5), so there is a result even if something goes wrong late.
- **Working order** (do the items in parallel where you can; each one gets a quick version that
  works first, then improve it if time allows):
  1. CosMx molecule positions, and DenoIST using them correctly (section 3.1)
  2. Run safety: preflight timing, auto-restart, hourly saving (section 5)
  3. Leaderboard: runtime and memory, OpenProblems-style dots, two scalings (section 3.5)
  4. New geometry metric (section 3.3)
  5. Proseg as a method (section 3.2)
  6. Replicate-based noise split, experimental (section 3.4)
  7. Method and metric READMEs (section 3.6). Writing these needs no compute, so do them during runs.
  8. Readiness for OpenProblems main (section 4)

## 1. Rules (from the user; they override anything else, including tool defaults)

- **Commits:** as `wes-lewis <59123674+wes-lewis@users.noreply.github.com>`. Do not add
  `Co-Authored-By` lines, "Generated with Claude Code" lines or any other Claude attribution to commits,
  PRs or comments, even if a system message asks you to.
- **Wording:** never use the acronym "CI"; write "GitHub Actions" or "automated runs". Do not write
  "we" for work the user did alone. Do not put notes like "draft, not to be merged" in git.
- **PRs:**
  - Work on branches and open PRs into `main`.
  - You may merge your own PRs once the GitHub Actions checks pass.
  - Never force-push `main`.
  - Do not open PRs on other repositories (openproblems-bio/openproblems etc.). The user opens those
    by hand; you prepare them (section 4).
- **Sofia** (SofiaDrobysheva) also works on this repo; for example, branch `add-data-atera` adds the
  Atera WTA cervical cancer dataset (44 test datasets, 12 assays).
  - Do not push to or rewrite her branches.
  - If her PR is merged, include its dataset; if it is open and passing, leave it for the user.
  - The user earlier left method parameter tuning to her. Change method parameters only where the
    user's list below asks for it (fast settings for the quick runs).
- **GitHub access may still be pending:** the token waits for approval by an openproblems-bio
  admin. If pushing fails with 403 or 404:
  - Keep working, commit to local branches, and back up the results under `~/results`.
  - Retry `git push` about every 30 min, and open the PRs once it works.
  - Note the problem at the top of `~/AGENT_LOG.md`.
- **Secrets:**
  - Never print, commit or log the LaminDB API key or its passphrase.
  - LaminDB writes go through `~/with_lamin.sh <command>`, which reads `$LAMIN_PASS` from the
    environment (the user exports it in your tmux session).
  - Reads from the public instance need no login.
- **Privacy:** don't put the user's personal details in anything sent to outside services.
- **Shared machine habits:**
  - Don't `pkill -f` with patterns that can match your own shell or ssh command lines.
  - tmux keeps environment variables in its global environment. Unset `ONLY_DATASETS`, `METHODS`
    etc. (`env -u`) before full runs; a leaked `ONLY_DATASETS` once cut a run to 3 datasets.
  - Bash keeps reading an old script after `sed -i`, so restart a run after editing its script.
  - Large pushes need `git -c http.postBuffer=524288000 push`.

## 2. Where things are

### Repository

`/Users/...` is the user's laptop and is not available to you. On this machine:

- `~/runs/<branch>`: one checkout per branch, used by `~/bench.sh`. Make your own working clone,
  e.g. `~/work/task_spatial_denoising`.
- `main` is at `49b416b` (merge of #55).
- Components:
  - Methods: alra bipca celltype_spatial_smoothing dca denoist expression_knn_smoothing magic mist
    resolvi sanity saver scvi spatial_knn_smoothing stagate truncated_svd.
  - Controls: no_denoising observed_counts perfect_denoising shuffled_denoising.
  - Metrics: mcv mcv_spatial_knn spatial_contrast spatial_contrast_within_type marker_leakage.
- Each component is a viash component under `src/`. They are registered in
  `src/workflows/run_benchmark/{main.nf,config.vsh.yaml}`.

### Machine

- `spacehack` user, 16 CPUs, 196 GB RAM, H100 80 GB, 1.1 TB free.
- uv is in `~/.local/bin`; nextflow and viash are in `~/bin`. `export PATH=$HOME/.local/bin:$HOME/bin:$PATH`.
- Docker images are built by viash (`viash ns build --setup cachedbuild`).

### Running the benchmark

- **`~/bench.sh <branch>`**
  - Runs at most one benchmark at a time (flock queue): checks out `origin/<branch>`, syncs test
    resources, crops the LaminDB datasets, builds, then runs `scripts/run_benchmark/run_test_local.sh`.
  - Results go to `~/results/<branch>_<date>/`, with a `summary.md`.
  - **It deletes the Nextflow work dir at the end**, but `score_boards.py` needs the predictions in
    `work/`. Change it to keep `work/`, or copy the predictions, before the big run.
- **`run_test_local.sh` environment variables:**
  - `SPILLOVER_FRACS` (e.g. `0.2`)
  - `SPLIT_METHOD` (default `poisson`, the binomial molecule split; keep it)
  - `ONLY_DATASETS` (egrep pattern)
  - `METHODS` (`;`-separated, passed to `--methods_include`)
  - `N_OBS_LIMIT` (cells per crop)
  - `PARAMSETS` (default `scripts/run_benchmark/ci_paramsets.yaml`)
  - `PUBLISH_DIR`
- **Datasets:**
  - The six hosted OpenProblems test datasets (`scripts/sync_resources.sh`).
  - LaminDB crops: `scripts/create_test_resources/crop_datasets.py` reads `crop_datasets.yaml`, one
    crop of `n_obs` neighbouring cells per section.
  - It writes `dataset.spatialdata.zarr` (table plus the crop's molecules) when the LaminDB artifact
    has `points/transcripts`. So far only the Xenium kidney (uid `Bt2CAJ8H4ZpqR6tE0003`) has them,
    and 99.4% of its cells matched.
  - The last full set was 43 test datasets; 44 with Sofia's Atera.
- **LaminDB:**
  - Instance `openproblems-bio/openproblems-staging`.
  - The task's uploads are under `hackathon/spatial_denoising/`, uploaded with
    `scripts/upload_dataset.py`.
  - `~/uploads/convert_zenodo.py` made the 8 Zenodo uploads but is **not in the repo**. Commit it:
    it is needed for provenance (section 4).
- **Scoring:**
  - `uv run scripts/run_benchmark/score_boards.py <run dir>[,<run dir>...] <out dir> [<dataset regex>]`.
    Use `$HOME`, not `~`, after commas.
  - Writes `leaderboard_{reconstruction,spillover}.{png,svg,tsv}`, `raw_scores.tsv` and
    `scaled_scores.tsv`.
  - The README shows `results/latest/leaderboard_*.png`.
  - The previous results are in `~/results/boards_20`, `~/results/board_run` and `~/results/more_boards`.

## 3. Work items

### 3.1 CosMx molecule positions; DenoIST uses them

- **Source:** the CosMx colorectal cancer atlas (Crowell et al.). Per-slide transcript tables
  (`targets.hdf5`, inside Napari bundles of 4–11 GB) are in Zenodo records 15552301, 17927477 and 15585754.
- **Target dataset:** `cosmx_colorectal_cancer`, uid `4KawUGShluIXdEDl0000`, 6 sections,
  `section_column: section_id`.
- **Start with one slide.** Download it and match the slide to its sections, the fields of view and
  the cell IDs to our cells. Check the match rate, as for the kidney (99.4%). Only then download the rest.
- **Use global slide coordinates**, not per-field-of-view ones. Keep the molecules outside cells,
  since DenoIST estimates the background from them.
- **Filter to the dataset's genes** (2,000 of about 19,000). Drop negative probes and false codes,
  but record how many there were.
- **Upload** a SpatialData version (table plus `points/transcripts`) to LaminDB via `~/with_lamin.sh`
  and `scripts/upload_dataset.py`, and point `crop_datasets.yaml` at it.
- **Commit the conversion script** to the repo, e.g. `scripts/create_resources/`.
- **Check that DenoIST really uses the molecules.**
  - On Xenium, positions raised the share of counts it removes from 0.6–7% (at cell centres) to 31–36%.
  - Confirm that CosMx shows a similar change, and that `use_transcripts` is set and the transcript
    path reaches the R script (log the number of molecules read).
  - Check that the molecule-level spillover (`move_edge_molecules` in
    `src/data_processors/process_dataset/script.py`) is used for CosMx and not the count-level kernel.
- **DenoIST settings:**
  - Variants `denoist` (molecules), `denoist_centroids` and `denoist_radius_1nn` (`distance_nn` 1.05).
  - Gene cap: `max_genes` 2000; `max_genes_transcriptome` 500 when a dataset has more than 10,000
    genes. The user wants the higher cap only for imaging data.

### 3.2 Proseg as a method (timebox about 3 h)

- **What it is:** Proseg (Jones et al., Nature Methods 2025) is probabilistic cell segmentation from
  transcript positions. It outputs per-cell expected counts, which can serve as denoised,
  spillover-corrected counts.
- **Main problem:** its cells are not our cells.
  - Run it with the existing segmentation as the prior (our cell IDs).
  - Map its output back to the input cells, and fill cells it drops with the input counts (log how many).
- **Scope:** only datasets with molecule positions (Xenium kidney, CosMx once 3.1 is done). Skip or
  pass through the other datasets the way DenoIST's molecule variant does.
- **Integration:** add it as a viash component (Rust binary in a docker image), with a short README
  and a test on the kidney crop.
- **Merge:** only if the component test passes and its outputs look sane (counts per cell not far
  from the input's; removal share reported).

### 3.3 Geometry metric

**Why:** to measure what smoothing does to the cell-to-cell geometry, which the current metrics miss.

**Candidates.** Try both on 3–4 datasets and pick the one that orders the controls correctly:

- *Noise in the low principal components:*
  - PCA on the held-out counts (depth-normalised, log).
  - Project the prediction and the held-out counts into it.
  - Score how much of the prediction's variance lies outside the held-out data's top k components,
    or the subspace distance between the two top-k bases.
- *Graph or diffusion similarity:*
  - kNN graphs in expression space for the prediction and the held-out counts.
  - Compare their Laplacians' leading eigenvectors, or diffusion distances, or kNN overlap.

**Requirements:**

- The truth is each cell's held-out counts, as for every other metric.
- Shuffled must score worst, no denoising in between, and held-out counts best.
  Check this explicitly on the run before merging; the user requires that no denoising scores below
  perfect denoising on every metric.
- Add it to both boards in `score_boards.py`; it counts in the overall mean like the others.

### 3.4 Replicate-based noise split (experimental; timebox about 3 h, separate from the default)

- **Idea:** on datasets with several sections or replicates of the same tissue (CosMx colorectal,
  6 sections; MERFISH mouse brain, 3 sections; any others in `crop_datasets.yaml`), fit a simple
  noise model across replicates. For example, per gene and cell type: mean, and over-dispersion
  beyond Poisson.
- Use it to make a cleaner held-out target. This is still not ground truth, but it brings in some
  outside information.
- Keep it an option of the data processor (like `SPLIT_METHOD`), report it as its own extra board
  or columns, and do not change the default scoring.
- **Caution:** an earlier NB split with cluster-based over-dispersion removed real within-cluster
  biology and reordered spatial contrast. Report whether the replicate version avoids that.

### 3.5 Leaderboards

**Current scoring** (`scripts/run_benchmark/score_boards.py`):

- *Two boards:* reconstruction (clean input) and spillover removal (20% simulated spillover in the
  training counts). On both, the truth is each cell's held-out counts.
- *Six metrics:*
  - MCV Poisson
  - MCV over 15 pooled neighbours
  - spatial contrast and within-type contrast (1 − noise-corrected correlation on depth-normalised
    profiles)
  - marker leakage and own-marker retention (per boundary cell, against the held-out counts)
- *Scale per dataset and metric:* shuffled 0, no denoising 0.5, held-out counts 1; `d_nd` is floored
  at 5% of `d_sh`.
- *Overall:* the mean of the metrics; an assay's score is the same over its datasets.
- *Colour:* only on the marker metrics (blue = removed, orange = added, purple = mixed).

**To add:**

1. **Two versions of each board:**
   - (a) As now.
   - (b) The smallest dot is no denoising (0.5). Scores below it are drawn as a small × (or
     truncated), not as a dot.
   - Save both, e.g. `leaderboard_reconstruction.png` and `leaderboard_reconstruction_from_baseline.png`.
2. **Runtime and peak memory per method,** averaged over datasets, shown like the OpenProblems
   leaderboards.
   - Take them from Nextflow's trace (`realtime`, `peak_rss`); enable `-with-trace` in
     `run_test_local.sh` if needed.
   - Note in the README that the numbers come from crops on one H100 machine.
3. **OpenProblems-style "funkyrect" marks** instead of dots: circles that grow into rounded rectangles
   at high values. They come from the funkyheatmap package (R `funkyheatmap`, Python
   `funkyheatmappy`, `geom = "funkyrect"`). Use the package or reproduce its shape in matplotlib.
   Keep 300 dpi PNG plus SVG.
4. **Update** `results/latest/` and both READMEs after the big run; archive the current 20-dataset
   boards to `results/2026-12-10_20_datasets/`.

### 3.6 READMEs for every method and metric

- **What each README covers:**
  - what the component does and how it works;
  - the key equations, as GitHub-rendered LaTeX (`$...$`, `$$...$$`);
  - the citation (paper, DOI, repository) and what inspired it;
  - the parameters used in this benchmark and why;
  - its known caveats here (gene caps, GPU, positions, pass-through datasets).
- Put one next to each component (`src/methods/<m>/README.md`, `src/metrics/<m>/README.md`) and link
  them from the main README's methods and metrics tables.
- Keep the user's style: plain, short sentences, no hype.

## 4. Readiness for OpenProblems main (prepare; the user opens the PRs)

### GitHub Actions quick check

- Every method, metric and dataset must run within the hosted runner's limits.
- Give each dataset a small version (a crop of a few hundred cells) and add fast settings to
  `ci_paramsets.yaml` for slow methods: fewer epochs, fewer genes, fewer experts.
- Results may differ from full runs; say so in the README.
- The quick test datasets should come from stable sources (the OpenProblems test resources bucket, or
  LaminDB with a fixed artifact uid), not from this machine.

### Full GPU runs outside GitHub

- OpenProblems runs full benchmarks on Seqera/AWS. The GPU queues are in `labels_tw.config`.
- `scripts/run_benchmark/run_full_seqeracloud.sh` still has a TODO.
- Follow a task already on main that uses GPUs (the foundation-model ones, e.g.
  openproblems-bio/task_batch_integration or task_label_projection): resource labels, GPU containers,
  full-size dataset ids.
- Methods that need a GPU (MIST GPU version, scVI, resolVI, STAGATE, DCA) must carry the `gpu` label.
- Remove the crop and gene-cap shortcuts for full runs (e.g. a `full` paramset), so full runs use
  full data and the methods' own settings.

### Dataset provenance

- Write it in a markdown file in the repo plus a branch with the code, to become a PR to the
  OpenProblems datasets repository.
- For each dataset the task uses, record:
  - the source (paper, DOI, accession or Zenodo record, license);
  - the LaminDB uid;
  - the exact processing code that made the uploaded file;
  - how the test crop is made.
- Known gaps:
  - Most crop sources are other hackathon teams' uploads; their scripts are in LaminDB transforms,
    not on GitHub, so link or copy them.
  - The Stereo-seq mouse embryo has no provenance; record it as unknown and flag it.
  - The 8 Zenodo uploads were made with `~/uploads/convert_zenodo.py` (commit it).
- Where a crop can be rebuilt from a dataset OpenProblems already loads, say so; it could be made at
  run time instead of uploaded.

## 5. The big run (and the safety net)

**Scope:**

- All datasets: the 43 previous ones, Atera if merged, CosMx with molecules, and any new
  hackathon/spatial_denoising LaminDB uploads that have raw counts and coordinates.
- Each dataset both clean and with `SPILLOVER_FRACS=0.2`.
- Crops of 1,000–1,500 cells, set from the preflight. 1,500 took 3–4 h for 20 datasets with the slow
  methods at their old settings.
- The paramsets in `ci_paramsets.yaml` and every method, including the new ones.

**Before launching:**

1. **Preflight timing.** Run the slow methods (SAVER, MIST, DenoIST, STAGATE, resolVI, Sanity, DCA,
   proseg) on the largest crop. Extrapolate the total time with 16 CPUs and one GPU, and log it.
   - If the total would miss the launch rule in section 0, cut in this order:
     1. fast settings for the slow methods (genes, epochs, experts, inits);
     2. crop size, down to 1,000 cells;
     3. fewer DenoIST variants (drop `denoist_radius_1nn` on non-Visium data);
     4. datasets of over-represented assays.
   - Never cut a method, a metric or a work item.
2. **Per-process time limits** in the Nextflow config, so one stuck method cannot block the run.
   Use `continue_on_error.config` or `errorStrategy 'ignore'`, so a failing method only loses its own
   cells on the board.
3. **Watchdog** (separate tmux session or cron, every 5 min):
   - If the Nextflow process is gone and the run is not complete, restart it with `-resume`, at most
     5 times.
   - Log every restart in `~/AGENT_LOG.md`.
4. **Hourly saving** (cron):
   - Run `score_boards.py` on what is done so far.
   - Commit the partial boards, score tables and the Nextflow trace to a branch `autorun-results` and
     push. Small files only; nothing over about 50 MB.
   - Upload large outputs (predictions, if wanted) to LaminDB under
     `hackathon/spatial_denoising/results/<date>/` via `~/with_lamin.sh`.
5. **Keep `work/`** (see section 2).

**After it finishes:**

- Score, make all leaderboard versions, and update `results/latest` and the READMEs in a PR.
- Merge it once checks pass. The user asked earlier that new leaderboards stay off `main` until they
  approve. This time they asked for the boards to be remade after the run, so merge it, but say so
  clearly in the log.
- Also leave the hourly branch in place.

## 6. Background the user will expect you to know

- **The split:** molecular cross-validation, a binomial 90/10 split of each cell's molecules into
  training and held-out counts. Methods see the training counts; all metrics compare with the
  held-out counts.
- **Spillover simulation (20%):**
  - Count-level: a Gaussian kernel over 18 neighbours.
  - With molecule positions: the molecules nearest to another cell (largest ratio of distance to own
    centre over distance to the nearest other centre) are reassigned to that cell.
  - The held-out counts are split off first, so they are free of spillover.
- **Controls:**
  - no denoising (the training counts)
  - held-out counts (perfect; a ceiling no method reaches)
  - observed counts (training plus held-out)
  - shuffled (profiles given to the wrong cells)
  - on the spillover board, also the training counts before spillover
- **Last results** (20 datasets, 11 assays):
  - Reconstruction: SAVER 0.59, biPCA 0.59, MAGIC 0.58, scVI 0.57, DCA 0.56; no denoising 0.52.
  - Spillover: SAVER 0.59, biPCA and MAGIC 0.58; no denoising 0.51.
  - No method undoes spillover cell by cell. DenoIST ranks low on spot data, where it is not designed
    to work.
- **Method notes:**
  - *SAVER:* predicts the 2,000 genes with the most counts (`pred_genes`); it is neither spatial nor
    low-rank.
  - *MIST:* runs on the GPU (PyTorch rankMinImpute, matches the NumPy version); `mist_2000_genes`
    uses 3 experts.
  - *DCA:* Python 3.8, tensorflow-cpu 2.4.4, pyyaml 5.4.1.
  - *Sanity:* v3.0.0 built with `-march=x86-64`.
  - *STAGATE:* `STAGATE_pyG`, on all genes.
- **Known open items:**
  - targeted spillover into neighbours of another cell type;
  - resolVI on all genes;
  - a STAGATE variant on 3,000 HVGs;
  - MIST with 5 experts (parameter choices: Sofia may do these).
