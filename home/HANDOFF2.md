# Handoff 2: more datasets in the big benchmark (borrowed cloud time)

You are the same agent as in `~/HANDOFF.md`, on a second assignment. **Its section 1 (rules) and
section 2 (where things are) still apply in full.** In short:

- Commit as wes-lewis, with no Claude attribution. Don't use the acronym "CI".
- Merge your own PRs once the checks pass.
- Do not touch Sofia's PRs, and do not open PRs on other repositories.
- LaminDB writes go through `~/with_lamin.sh`; `LAMIN_PASS` is in your environment.

Keep `~/AGENT_LOG.md` up to date under a new heading `# Assignment 2` at the top.

## Time

- The machine was due to shut down at 04:00 UTC on 11 December. **It is still running, but it can
  disappear at any moment.** Treat every hour as possibly the last.
- Never hold more than about an hour of results only on this machine.
- `~/DEADLINE` gives the latest time the runner keeps going, not a guarantee that the machine
  lasts that long.

## State at handover (11 December, ~07:30 UTC)

**`main`** has the big run: all methods on 43 test datasets, each clean and with 20% simulated
spillover (86 in total), 500-cell crops, the fast paramsets in `ci_paramsets.yaml`.

- Results are in `results/latest`, scored from `~/runs/bigrun`. Its `work/` directory has every
  prediction; keep it.
- Merged since your first assignment:
  - #68: the DenoIST wrapper retries with other seeds when the fit fails for most cells.
  - #69: DenoIST rerun on CosMx section 221 (its predictions are in
    `~/runs/bigrun/work/zz/denoist221fix/`), and the boards rescored.
- The rescoring command:

  ```
  uv run scripts/run_benchmark/score_boards.py $HOME/runs/bigrun <out> --trace <comma-separated ~/bigrun/results/trace_*.txt>
  ```

  `score_boards.py` takes several run directories separated by commas, and a dataset comes from
  the first run directory that has it.

## Task: add every usable dataset, run it, and fold it into the big benchmark

### 1. Datasets already on LaminDB but not yet used

(Checked 11 December; instance openproblems-bio/openproblems-staging.)

| Dataset | uid | What it is | What to do |
|---|---|---|---|
| greenwald2024_zh881t1 | `0kD8cl0ZYc4Yjiac0001` | Visium glioblastoma, the fifth section, 2,315 spots, `counts` layer | Add to `crop_datasets.yaml`. Easy. |
| spac_seq | `OMolcBz70V1z2Yly0002` | **Visium HD** (a new assay), mouse lung metastasis, 3 mice, 530k segmented cells, 2,000 genes, `counts` layer, `section_id` | Add one crop per section. Check that `counts` are raw integers. |
| STpuppeteer `rcccrop_leakage_<0.00…0.40>_seed<1-3>` | e.g. `x1hwxJ3EVTLwWCjM0000` for 0.40 seed 1 | Simulations with **known leakage levels**, built on the Xenium kidney crop | See section 3. |
| atera_human_cervical_cancer | `gAt4s58zvNBy2tpU0000` | Sofia's dataset, PR #54 | Only if #54 is merged by someone else. Do not merge it yourself. |

**Not usable; skip them and say why in the log:**

- The `task_spatial_foundation_models` atlases (crc_atlas_msi, luca_stage, combat): dissociated
  single-cell data with no spatial coordinates.
- The `spatial_proteomics_preprocessing` datasets: protein intensities, not counts.
- `SpatialGlue_sim*`: tiny multimodal simulations.
- The `rcccrop_niche_*` and `rcccrop_identity_*` simulations: they vary niches and identity, not
  noise.
- The full Xenium kidney section `kwJpBI3C7mkxFMhu0001`: the crop already comes from it.

### 2. Datasets from the method papers

For each method in the benchmark, find the spatial datasets its paper used. Read the paper and
check the methods' READMEs in `src/methods/*/README.md`.

Starting points (verify each one; do not trust this list blindly):

- STAGATE: the DLPFC Visium 12 sections (spatialLIBD), Slide-seqV2 mouse hippocampus, Stereo-seq
  mouse olfactory bulb.
- MIST: Spatial Transcriptomics (ST) mouse olfactory bulb and breast cancer.
- DenoIST: the Xenium lung data (Vannan 2025, already hosted) and any CosMx data it used.
- resolVI and Proseg: Xenium (e.g. 10x human breast), MERSCOPE, CosMx NSCLC. **Molecule positions
  are wanted here.**
- SAVER, Sanity, DCA, MAGIC, scVI, ALRA and biPCA used mostly dissociated single-cell data; skip
  those unless a paper used spatial data.

**Order:**

1. Small, public, raw-count datasets first.
2. Then datasets with molecule positions; they are the ones where DenoIST and Proseg get a fair
   test.
3. Prefer datasets that OpenProblems already loads (`openproblems-bio/datasets`; the Zenodo
   record 10.5281/zenodo.12785822 used before).

**For each one:**

1. Download it and convert it with a script committed to `scripts/create_resources/`. Record the
   source, DOI or accession, licence and processing steps in `docs/dataset_provenance.md`.
2. Upload it to `hackathon/spatial_denoising/` via `~/with_lamin.sh` and
   `scripts/upload_dataset.py`.
3. Add it to `crop_datasets.yaml`.
4. Open a PR per batch, and merge it once the checks pass.

**Requirements and limits:**

- Datasets need raw counts, coordinates and, if possible, cell-type labels.
- Skip any dataset whose licence does not allow redistribution.
- Timebox about 45 minutes per dataset. Skip and log anything that fights back.
- The DLPFC sections also give a replicate group (12 sections of one tissue). Add them to
  `REPLICATE_GROUPS` in `run_test_local.sh`.

### 3. The STpuppeteer leakage simulations (experimental; timebox about 2 h)

- **What they are:** simulated RNA on the kidney crop, with leakage 0, 0.05, 0.10, 0.20 and 0.40,
  three seeds each. `obs` holds per-cell simulation parameters (`baseline_mu`, `c*_exp_mu`,
  `c*_exp_phi`, …).
- **First, find out:** whether the simulation's true expression per cell and gene, before leakage
  and noise, can be recovered. Read the STpuppeteer docs or code, and the LaminDB transform that
  made them.
- **If it can:** this is a dataset with a **real ground truth**. Score every method against the
  true expression instead of the held-out counts, as a separate experimental board
  `results/latest/simulated_truth/`. Report how the ranking compares with the held-out boards, and
  whether methods track the known leakage level.
- **If it cannot:** run them as ordinary datasets (the leakage 0 and 0.40 versions are enough),
  and log why.

### 4. Run and fold in

- **What to run:** only the new datasets, at the same settings as the big run: `main`, 500-cell
  crops, clean plus `SPILLOVER_FRACS=0.2`, and `ci_paramsets.yaml`.
- **How:** use your `~/bigrun` tooling (`prepare.sh` with an `ONLY_DATASETS` pattern for the new
  ones, `nf.sh`, `supervise.sh`, `hourly.sh`), into a new run directory, e.g. `~/runs/bigrun2`.
  Remember that `-resume` fails with this workflow. For a crash, rerun the datasets that are
  missing.
- **Batches:** run in batches as datasets land. Don't wait for all of them.
- **Scoring:** score with both run directories (`$HOME/runs/bigrun,$HOME/runs/bigrun2`) and all
  traces, so the boards cover old and new datasets together. Update `results/latest` and both
  READMEs (dataset count, assays, the new assay Visium HD), and merge.
- **Check DenoIST** on every new dataset for 0% removed together with failed fits; the wrapper now
  logs "the fit failed for N of M cells".

### 5. Saving (the machine can vanish)

- **Every merged dataset PR is saved by itself.** Merge early and often.
- **During runs:** the hourly saver pushes partial boards and traces to branch `autorun-results`.
  Also push a partial `results/latest` PR as soon as one batch is scored. Don't wait for
  everything.
- **Large files** (raw downloads, converted datasets) go to LaminDB as soon as they're converted.
  Optionally, upload the predictions of new runs under `hackathon/spatial_denoising/results/`.
- **Disk:** about 880 GB free. Delete raw downloads once their LaminDB upload is verified.

## Done when

- every usable dataset is added and run;
- the boards on `main` include them;
- the log lists what was skipped and why.

Then create `~/AGENT_STOP`.
