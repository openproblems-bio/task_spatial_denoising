# Handoff 3: skipped public datasets, and a noise-aware board

You are the same agent as in `~/HANDOFF.md` and `~/HANDOFF2.md`.

- **Still in force:** `~/HANDOFF.md` sections 1 (rules) and 2 (where things are), and
  `~/HANDOFF2.md`'s sections "Time", "4. Run and fold in" and "5. Saving". The machine is borrowed
  and can vanish at any moment, so merge early.
- **Log:** keep `~/AGENT_LOG.md` up to date under a new top heading `# Assignment 3`.
- **Run settings:** use the same settings as the earlier runs.

## A. Licences: the user's decision

The user decided that publicly available datasets are included even without a stated licence. The
benchmark records where to download them and how to reproduce the processing, and that is enough.

1. **Change the "Licence unclear" wording** in `docs/dataset_provenance.md`, `results/latest/README.md`
   and the main README. These datasets are included because they are publicly downloadable; each
   one's source and processing script are recorded. Keep a column with the licence status as
   information.
2. **Add the datasets skipped only because of their licence,** if they can be downloaded without a
   login, a registration form or accepting terms. Examples from your assignment 2 log:
   - Proseg's Xenium RCC on figshare;
   - the other Vannan 2025 lung samples;
   - CosMx NSCLC and liver, and the MERSCOPE showcases, if a direct public download exists;
   - anything else in the log skipped for licence alone.

   **Still skip:** data behind a login, registration or click-through terms (record them in the
   log), and sources that are offline.
3. **Run and fold them in** as in assignment 2 (runs folded into the boards on `main`). Imaging
   datasets with molecule positions are the most valuable.

## B. A noise-aware board (evaluate; merge only if it helps)

**Background.**

- The PR #60 experiment (`docs/replicate_heldout_target.md`) replaced the held-out target with a
  posterior towards the cell type's mean, estimated from the other sections. It failed: the target
  became about 85% type mean and rewarded type-mean predictions.
- The new idea: **use the replicates only to estimate noise**. The held-out counts stay the truth
  everywhere.

**The catch to handle explicitly.** Over-dispersion within a cell type, estimated across sections,
mixes technical noise with real biological variation within the type. If you treat all of it as
noise in the contrast and geometry noise corrections, you subtract real biology. That is the
earlier failure: correlations above 1, and the perfect control at 9.9.

**Build** (`score_boards.py`, an option like `HELDOUT_TARGET`; the default boards unchanged):

1. **NB MCV.** MCV and MCV over 15 neighbours with a negative-binomial loss, with gene and type
   over-dispersion `phi_tj` from the replicate sections (`replicate_prior` in
   `src/utils/spatial_mcv.py`). The truth is the held-out counts.
2. **Contrast and geometry with NB noise.** The noise term becomes `s^2 (y + phi * y(y-1))`, an
   unbiased estimate of the NB variance, instead of the Poisson `s^2 y`.
   - Try `phi` scaled by a technical fraction `f` in {0.25, 0.5, 1}. f = 0 is the current board.
   - Report how scores and ranks move with f.
3. **Optional, if time allows: a measured technical noise floor.** For CosMx (negative probes and
   false codes, in the slide transcript files under `~/cosmx` if still there) and Xenium (negative
   control codewords), estimate the background rate per cell and gene. Use it as the additive
   technical noise. This is a measured quantity, unlike `phi`.

**Where:** the replicate groups (`REPLICATE_GROUPS`: CosMx colorectal, MERFISH mouse brain,
glioblastoma, SpaMosaic tonsil and lymph node, DLPFC's 12 sections, Visium breast block A), clean
and with spillover. Also the STpuppeteer simulations: their three seeds are replicates. Rebuild the
truth for seeds 2 and 3 with `scripts/create_resources/stpuppeteer_leakage_truth.py` if needed.

**Validation (decides whether to merge):**

- **(a) Controls:** shuffled < no denoising < held-out counts on every dataset and metric, and no
  held-out score far above 1 (more than about 1.2 before clipping) for any f.
- **(b) Ground truth:** on the STpuppeteer simulations, the simulation's true over-dispersion is
  known. Check whether the replicate estimate recovers it.
  - The key test: is the noise-aware board's ranking closer to the simulated-truth ranking
    (`results/latest/simulated_truth/`) than the default held-out board's? Report the Spearman
    correlation for each f.
- **(c) Robustness:** which methods move a lot between f = 0 and f = 1, and why.

**Merge rule:** if (a) holds and (b) improves agreement with the truth at some f, merge. Add the
board to `results/latest/noise_aware/`, with a README covering the method, the f chosen, the caveat
about technical versus biological noise, and the validation numbers.

**Otherwise:** do not merge the board into `results/`. Put the code and evaluation in a PR marked
experimental, with the numbers, and merge only the code if it doesn't change the default boards.
**Either way,** write the findings in `docs/noise_aware_board.md`.

## Done when

A and B are finished or skipped with reasons in the log. Then create `~/AGENT_STOP`.

## C. Better spatial contrast metrics (added 11 Dec 17:20 UTC, from the user)

**Why:**

- The contrast truth (a cell's difference from its neighbours) is mostly noise at 10% held-out
  depth. Its noise correction, `sum T^2 - sum N`, subtracts two nearly equal numbers; the held-out
  counts' corrected r has a median of 12 on real data.
- Correlation ignores magnitude: shrinking every contrast tenfold still scores perfectly.
- MSE rewards shrinking.
- What should be asked: does a method shrink the observed contrast *to the true size*?

**Key fact:** the training and held-out noise are independent. Any product of a prediction (made
from the training data) with the held-out counts is unbiased, with no noise subtraction.

**Build** (in `score_boards.py`, side by side with the current contrast metrics; same depth
normalisation; genes standardised as in `cell_geometry`):

1. **Calibration slope.** `beta = sum(P*T) / sum(P^2)`, with P the predicted contrast and T the
   held-out contrast. For the truth, beta = 1; over-smoothed gives beta > 1; noisy or over-sharp
   gives beta < 1. Distance `|log beta|`, two-sided.
   Do it for spatial contrast and within-type contrast.
2. **Direction without subtraction.** Keep the numerator `sum(P*T)`. Replace `sum T^2 - sum N`
   with the cross-split estimate of the true contrast variance, `sum(C_train * T)`, which is
   unbiased: `r = sum(P*T) / sqrt(sum(P^2) * sum(C_train*T))`.
3. **Spatial power spectrum.**
   - Use the eigenvectors of the spatial kNN graph Laplacian, or a fast approximation such as
     graph wavelets or Chebyshev filters if n is large.
   - Take the prediction's power per frequency band, and the true power per band estimated by the
     cross-split product of the training and held-out projections (unbiased).
   - Score the mismatch per band, e.g. the mean `|log(power_pred / power_true)|` over 5-8 bands,
     two-sided. Report the high-frequency bands separately: they are where smoothing shows.
   - **Check that it is not redundant with `cell_geometry`**, which works in expression space, not
     physical space. Report the correlation of the two metrics' scaled scores over datasets and
     methods, and adopt the spectrum only if it adds information (for example, a correlation below
     about 0.8).

**Validation (on the STpuppeteer simulations first, then real data):**

- **(a) Tracks the truth.** On the simulations, compute each metric against the true expression
  (`true_mu`) and against the held-out counts. A metric is good if its held-out version ranks
  methods like its true-expression version. Report Spearman for each metric, against the current
  contrast metrics.
- **(b) Controls.** On every dataset, shuffled < no denoising < held-out. For the slope and the
  spectrum, the ideal is beta = 1 or the matched spectrum.
- **(c) Real methods score well.** At least some real methods clearly above no denoising, not
  everything squeezed near 0.5.
- **(d) Stability.** No undefined values, and no denominators near zero or negative.

**Merge rule:**

- If a new version meets (a)-(d) and beats the current contrast metric on (a), replace the
  current one on the boards.
- Add the spectrum as a new column if it meets (a)-(d) and isn't redundant with geometry.
- Rescore all datasets, redraw every board, including the `--subset` boards (#85), and update the
  READMEs and the metric READMEs (with the equations).
- Otherwise put it in a PR marked experimental, with the numbers, and leave the boards unchanged.
- Either way, write `docs/contrast_metrics.md` with the validation table.

## D. Background-aware MCV and a board for it (added 11 Dec, from the user; this replaces "dropped")

**Data:** imaging datasets that record negative-control counts per cell:

- CosMx: `n_neg_probe` and `n_false_code`, e.g. `cosmx_human_liver`. For the colorectal CosMx data,
  check whether per-cell counts were kept when the molecules were converted.
- Xenium: negative-control probe and codeword counts, kept in `obs` in the full uploads of #80-#83.
  Check which Xenium datasets have them, including the hosted ones.

**Background per cell and gene:**

- `f_ij = n_neg_i / (number of negative-probe species) + n_false_i / (number of unused codes)`.
  This is the expected false detections of one gene's probe in cell i.
- It is uniform over genes unless the assay documents otherwise.
- Bring it to the held-out depth: `s * f_ij`, with s the held-out fraction.
- The counts must also be in the crop. If the crop drops these `obs` columns, keep them in
  `crop_datasets.py` and in the processed dataset.

**Metric:** `mcv_background` and `mcv_background_knn15` (the 15-neighbour version).

- The Poisson loss of the held-out counts under `x_hat + s * f_i`, instead of under `x_hat`.
- The ideal: the held-out counts' own loss, as for the current MCV.
- What it does:
  - A method that keeps the background in its output predicts it twice, and is penalised.
  - Removing exactly the background is right.
  - Removing more than the background is penalised as usual.
- Check the controls: shuffled < no denoising < held-out.
- Report how much rankings differ from the ordinary MCV on the same datasets, especially for
  DenoIST, Proseg and the low-rank methods.

**Board:** a separate pair of boards (reconstruction and spillover, both scalings) on the imaging
datasets that have negative-control counts only.

- In them, `mcv_background` and `mcv_background_knn15` *replace* the two MCV columns. The other
  metrics stay.
- `score_boards.py --subset negcontrol`, which also switches the MCV columns.
- Files `leaderboard_*_negcontrol*`.
- A section in `results/latest/README.md` and a line in the main README. Its metric README goes in
  `src/metrics/` or in docs, with the equation.

**Merge:** if the controls hold. The default boards are unchanged.

(See section E below.)

## E. Simulated-truth boards, the same as the main boards (added 11 Dec, from the user; do this FIRST once bigrun3s is scored)

**What the user said:** the simulated-truth board "doesn't include all the same info or look as nice
and consistent as the other boards". It must be the same kind of figure as the main boards, made by
the same code.

1. **Same metrics, truth swapped.**
   - Compute the main boards' seven metrics with the true expression (`true_mu`, brought to the
     held-out depth) as the truth instead of the held-out counts: MCV Poisson, MCV over 15
     neighbours, spatial contrast, within-type contrast, marker leakage, own-marker retention, and
     cell-cell geometry.
   - Use the true contrast, true markers, etc. No noise correction is needed against the truth;
     check each metric's code path.
   - Add it as an option in `score_boards.py` (e.g. `--truth true_mu`), so that the scaling, marks,
     colours and layout are identical.
   - The current four truth metrics (cell and gene correlation, log RMSE, misplaced share) may stay
     as extra columns, or go in a secondary figure.
2. **Same layout.**
   - Overall bar with the no-denoising line, then the metric columns.
   - The **leakage levels (0, 5, 10, 20, 40%) in place of the assay columns**.
   - Runtime and peak memory from the traces.
   - The same controls. Add the true expression as the ideal, and note that the held-out counts row
     here is a 10% sample, not the ideal.
   - Both boards (reconstruction, and spillover = with the benchmark's 20% simulated spillover).
   - Both scalings (`_from_baseline`). PNG at 300 dpi plus SVG.
   - The same title and subtitle pattern. Use the funkyrect marks and the marker-direction colours.
3. **Seeds 1-3:** average over seeds per leakage level. Record each method's standard deviation
   across seeds in the tsv.
4. **Replace the figure** in `results/latest/simulated_truth/` (keep the old heatmap only as a
   secondary file if useful). Update its README, the main README paragraph and the image (the main
   README shows `leaderboard_simulated_truth.png`; point it at the new reconstruction board), and
   the rank comparison with the held-out boards, now metric by metric.
5. **Merge once checks pass.** The user wants this on main.

(See section F below.)

## F. Four new methods: spARC, SpotClean, GraphST or SEDR, DecontX (added 11 Dec 18:15 UTC, from the user)

**Who does what:**

- **Components:** the supervisor started four helper agents (tmux `h_sparc`, `h_spotclean`,
  `h_graphnn`, `h_decontx`, status files `~/work/STATUS_h_<name>.md`). Each one writes a viash
  component, tests it with `viash test` on its own component, registers it in the workflow, opens a
  PR and merges it once the checks pass.
- **Runs (your job, the lead):** once a component is merged, run it on ALL datasets of the existing
  runs (`~/runs/bigrun`, `bigrun2`, `bigrun2b`, `bigrun2c`, `bigrun3s`, `bigrun3t`), clean and with
  spillover.
  - Use the same processed datasets (the same split), not new ones. Reuse each run directory's
    `temp/test_benchmark/<dataset>`, or rerun from `main` with `METHODS=<new method>` and check that
    the solution files are identical to the existing ones (the processor is deterministic).
  - Put the predictions in new run directories under `~/runs/bigrun*`, so the backup picks them up.
  - Methods can be run together once two or more are merged. Do not wait for all four.
- **Fold** the new methods into `results/latest`: all boards (main, subsets, simulated truth), the
  READMEs, and the methods table in the main README.

**Applicability:**

- SpotClean applies only to Visium-type spot data. On other assays it returns the input (log it),
  as DenoIST's centroid mode does.
- The helpers record such limits in each method's README.

Assignment 3 is done when A-F are finished or skipped with reasons.

## G. Ready for full runs on OpenProblems' cloud (added 11 Dec 18:50 UTC, from the user)

**Goal:** once merged into OpenProblems, maintainers can run the whole benchmark on their own cloud
compute (Seqera/AWS) with untruncated datasets, with no further work from us. A supervisor helper
(`h_fullrun`) does this.

**Gaps found:**

1. `scripts/create_resources/resources.sh` reads only OpenProblems' common spatial datasets
   (`s3://openproblems-data/resources/datasets/spatial/`). The ~90 LaminDB datasets, including the
   molecule-position ones, are used only through the crop script.
2. `full_paramsets.yaml` does not list the new methods (sparc, decontx, sedr, spotclean). Resource
   labels are untested at full size; spARC builds dense cell x cell matrices.
3. Nothing has run at full size (up to 30,000 cells per dataset). The user decided: no full-size measurement runs now; labels are set from crop measurements and marked unmeasured, for whoever runs the full benchmark first.

## H. More simulations across tissues and technologies (added 11 Dec 19:05 UTC, from the user)

A supervisor helper (`h_sims`) builds, runs and scores these:

- **STpuppeteer** on 5-6 more imaging datasets with molecule positions.
- **scDesign3** on 4-5 spot and sequencing datasets.
- Each with known true expression, 2 seeds and several leakage or spillover levels.
- The simulated-truth boards get base-dataset, assay and simulator columns.

**Lead:** do not run these yourself. Leave Nextflow capacity free when the helper asks in
`~/work/STATUS_h_sims.md`.
