# Latest benchmark results


**Run:** all methods on all 100 test datasets across 15 assays, each also with 20% simulated
spillover (200 datasets), on the team's cloud machine, 10 to 11 December 2026, settings in
`scripts/run_benchmark/ci_paramsets.yaml`: the six test datasets hosted by OpenProblems and 94 crops of
LaminDB datasets (`scripts/create_test_resources/crop_datasets.yaml`). Scored with
`scripts/run_benchmark/score_boards.py`.
- The first 43 datasets (86 with spillover) are the big run of 10 December (`main` at 5a4abd4).
  On CosMx section 221, DenoIST's fit failed for every cell with its random seed and returned the
  training counts; its two molecule-position variants were rerun there with the fix of #68 (seed 1).
- The 36 datasets added on 11 December (#70-#75; see the main README and
  `docs/dataset_provenance.md`) were run in three batches at the same settings, from `main` at
  fc0aaa9, 38cdd73 and 981f073 (the methods did not change between these and 5a4abd4 except the
  DenoIST retry of #68): glioblastoma ZH881T1 and Visium HD (new assay); the datasets of the STAGATE,
  MIST, DenoIST, resolVI and Proseg papers (DLPFC 12 sections, 10x Visium tumours and mouse brain,
  Slide-seqV2 hippocampus, Stereo-seq olfactory bulb, STARmap, Spatial Transcriptomics mouse brain,
  four Xenium sections with molecule positions). Their scores were added to the per-dataset scores
  of the big run (scaling is per dataset, so this is the same as scoring all runs together), and
  the boards redrawn with every run's trace.
- The 10 Xenium datasets added on 11 December afternoon (#80, #81, #83: 10x mouse brain replicates
  2 and 3, four samples of the Vannan et al. lung fibrosis study, four patients of the Proseg renal
  cell carcinoma data, all with molecule positions) were run as one batch from `main` at 92582f8, at
  the same settings, and added the same way. DenoIST's fit failed for no cell on them; with molecule
  positions it removes 28-41% of the counts, at centroids 0-5%, with radius 1 4-17%.
- The 10 datasets of #84 and #86 (the Spatial Transcriptomics melanoma of Thrane et al. 2018, 4
  patients x 2 replicates, and CosMx human liver, normal and carcinoma, with molecule positions) were
  run as one batch from `main` at 92582f8, at the same settings, and added the same way. DenoIST's
  fit failed for no cell; on the liver it removes 33-40% with molecule positions and 0-1% at
  centroids; on the melanoma spot grid 0% (its default radius, as on the other spot data), 0-13%
  with radius 1.
- The Atera WTA cervical cancer crop (#54, 10x's whole-transcriptome imaging preview, 16,828 genes
  after the split, molecule positions) was run on 12 December on a second machine (sonnyrolans,
  RTX 5070 Ti) from `main` at 14c4d8f, at the same settings, and added the same way. It took 6
  minutes for all methods. SAVER leads there (0.67), then MAGIC and Sanity (0.63) and scVI (0.62).
- Sanity's wrapper changed on 12 December (#113) and Sanity was rerun on every dataset, real and
  simulated, on sonnyrolans; its scores replace the old ones on every board, and no other method's
  scores change. The old wrapper returned the log-normal posterior mean `exp(ltq + err^2/2)`, which
  inflates genes with uncertain estimates. On the Atera crop (about 1,200 counts per cell over 16,828
  genes) each cell's shares summed to about 34 instead of 1 and Sanity scored 0.13. The new wrapper
  returns `exp(ltq)` renormalised per cell. Sanity rose on every board: reconstruction 0.61 to 0.69
  (now first, just ahead of SAVER), spillover 0.64 to 0.68, against the simulated truth 0.69 to
  0.74, Atera 0.13 to 0.63. The change was made after seeing the Atera result; it follows from the
  model (Sanity's shares are fractions of the cell's mRNA), not from tuning on the scores. Sanity's
  runtime column is from the original runs (the change only affects the last step).
- spaVAE (`src/methods/spavae`, from adf0d60, at its defaults: it has no entry in
  `ci_paramsets.yaml`) was run on 18 December on all 200 datasets on a laptop (Apple M5 Pro, CPU
  only, 3 threads per task). The cloud machine was gone, so the datasets were split again at the
  board's settings (`process_dataset`, seed 123, `N_OBS_LIMIT=500`, 0% and 20% spillover) and the
  controls rescored. The splits and the scoring ran in the amd64 `process_dataset` Docker image:
  natively on arm64, equidistant neighbours on spot grids come out in a different order (spillover
  reassignment, the 500-cell crop, kNN graphs), and the splits differ. In Docker, the controls' raw
  scores match the published ones (to 1e-9) on 190 of the 200 datasets. On the other 10, the held-out
  counts differ slightly (DBiT-seq mouse embryo; SpaMosaic lymph node s2 and tonsil s1 and s3; ST
  Alzheimer B06 E1; each with and without spillover), on either platform. spaVAE's rows were added
  to the published raw scores and scaled against the published controls, so no other method's score
  changes. On those 10 datasets, scaling against the local controls instead would change spaVAE's
  overall score by -0.0001 (reconstruction) and -0.0003 (spillover). Leaving them out would change
  it by -0.0015 and -0.0009. Neither changes its rank. Its runtime and memory columns are empty
  (n/a): its runs have no Nextflow trace, and times on a laptop are not comparable with the cloud
  machine's. It is not scored against the simulated truth.
- Molecule positions: all Xenium datasets, the Atera crop, five of the six CosMx sections (all but
  120) and the Stereo-seq olfactory bulb.
- Not scored on every dataset: biPCA did not converge on three of the four Spatial Transcriptomics
  datasets (195 of 198). Batches 2 and 3 ran at the same time on the machine, so the runtimes of their
  datasets are longer than they would be alone; the runtime column mixes both.
- DenoIST on the new datasets: on no dataset did the fit fail for most cells (at most 54 of 500, on
  a Spatial Transcriptomics section). With molecule positions or at centroids it removes 0% on the
  10x Visium and ST spot grids (its default radius; as on the Visium datasets of the big run), and
  the radius-1 variant removes 2-16% there.
- Boards against a known true expression (STpuppeteer simulations, 3 seeds, not part
  of these boards; the same figure and metrics as here, leakage levels as columns) are in
  [simulated_truth/](simulated_truth/README.md).

**Datasets without a stated open licence.** Publicly available datasets are included even when
their source states no licence: they can be downloaded without a login, registration or
click-through terms, and [docs/dataset_provenance.md](../../docs/dataset_provenance.md) records each
one's download location and processing script. These are Visium HD (SPAC-seq), Stereo-seq olfactory
bulb, Spatial Transcriptomics mouse brain, STARmap, Slide-seqV2 hippocampus, the Vannan lung and
SpatialSimBench test datasets, the Stereo-seq mouse embryo, and the Zenodo 12785822 datasets under
Single Cell Portal terms or with no stated licence. Their licence status is listed in
[the table](../../docs/dataset_provenance.md#datasets-without-a-stated-open-licence).

**Reduced settings, so that the run fits in one evening on one machine.** These make the
benchmark weaker than one at full size; rankings may change at full size.
- Every dataset is cut to 500 neighbouring cells (`N_OBS_LIMIT=500`; the crops in LaminDB are
  2,500 cells per section).
- DenoIST: one initialisation of its mixture model (its default is 10), the 2,000 genes with the
  most counts (500 on whole-transcriptome data); three variants (molecule positions, cell
  centroids, a radius of one neighbour spacing).
- MIST: the 500 genes with the most counts and 2 experts. SAVER: predicts the 500 genes with the
  most counts from other genes (`pred_genes`) and shrinks the rest towards their mean. Proseg: its
  default iterations. The other genes of DenoIST and MIST keep their training counts.
- Every task counted as 2 CPUs and had a 45-minute limit; a method that failed or ran out of time
  on a dataset only loses that dataset (the leaderboard shows the mean over the datasets it has).

**Summary.**
- Reconstruction: Sanity 0.69, SAVER 0.69, MAGIC (approximate) 0.67, biPCA 0.67, MAGIC 0.67,
  expression kNN smoothing 0.62, DCA 0.61, spARC 0.61; no denoising 0.53. Spillover removal: Sanity
  0.68, SAVER 0.68, MAGIC (approximate) 0.66, MAGIC 0.66, biPCA 0.65; no denoising 0.51.
- Four methods added on 11 December (#94, #95, #97, #103), run on all datasets at the same settings
  and scored with the same split (predictions restored from the LaminDB backup and scored with
  `score_boards.py --raw-only` / `--from-raw` after the cloud machine went down): **spARC** 0.61 in
  reconstruction (8th, close behind DCA; 0.61 in spillover removal), **SpotClean** 0.50 (it changes
  only Visium-type spot data and returns the training counts elsewhere), **DecontX** 0.47 and **SEDR**
  0.43, both below no denoising: DecontX removes counts as contamination, which costs it on MCV, and
  SEDR's reconstruction smooths cells strongly. Against the simulated truth (kidney
  simulations), spARC scores 0.77 (7th) and SEDR 0.70 (11th), well above no denoising (0.54), unlike on
  the held-out boards; DecontX 0.49 and SpotClean 0.54. On the background-aware MCV boards: SEDR 0.60,
  spARC 0.59, SpotClean 0.51, DecontX 0.46 (no denoising 0.51). The rank comparison of the simulated
  truth with the held-out metrics (`simulated_truth/rank_comparison.tsv`) is from before these four.
- **spaVAE** (added 18 December; see the run notes above): 0.59 in reconstruction and 0.59 in
  spillover removal, 11th of 27 methods on both, between truncated SVD and ALRA without rescaling
  (no denoising 0.53 and 0.51). On MCV it is level with scVI and DCA (Poisson 0.77, 15 neighbours
  0.67). It shrinks the contrast less than the leading methods (0.78 spatial, 0.75 within type). Of
  all methods above no denoising, it scores lowest on cell-cell geometry (0.31): its smoothed
  profiles make cells too alike. Its gain over no denoising is largest on Xenium Prime 5K, seqFISH
  and Visium HD (+0.18 to +0.24 in reconstruction) and smallest on Stereo-seq and MERFISH (within
  0.02). On the subsets, reconstruction: imaging 0.58 (13th), sequencing 0.60 (10th), with molecule
  positions 0.58 (13th), background-aware MCV 0.57 (13th).
- The contrast metrics are the calibration slope since 11 December
  ([docs/contrast_metrics.md](../../docs/contrast_metrics.md)): whether a method shrinks the noisy
  observed contrast to its true size. Most denoisers do so well (SAVER 0.96, MAGIC and biPCA about
  0.9, slightly over-smoothed). Spatial kNN smoothing with 10 or 15 neighbours shrinks it far too
  much (0.18-0.37). DenoIST and Proseg stay near no denoising. Most methods still lose on cell-cell
  geometry, where smoothing makes similar cells too alike. With the earlier noise-corrected
  correlation, SAVER was the only method well above no denoising on contrast; the overall scores
  were lower (SAVER 0.61) and the order in the middle differed. Proseg dropped from 7th to 14th of 22
  in reconstruction, and expression kNN smoothing rose from 11th to 5th.
- DenoIST at cell centroids and Proseg change little on datasets without molecule positions
  (Proseg returns the training counts there), so they sit near no denoising. With positions,
  DenoIST removes 13-40% of the counts on the seven CosMx sections with positions and 26-41% on
  the Xenium datasets; Proseg removes net 21-42% on the colorectal CosMx sections.
- Controls: per dataset and metric, shuffled < no denoising < held-out counts holds in 1,345 of
  1,354 cases (ties counted as holding). The exceptions: own-marker retention on one glioblastoma
  crop and two DLPFC sections (both boards); cell-cell geometry on one Spatial Transcriptomics
  section with spillover; and the two contrast slopes on that section and the spatial slope on the
  MERFISH whole-brain section with spillover. On these low-depth sections the held-out counts,
  normalised by their own few molecules, are a noisy contrast; the slope's ideal is the true size
  ($\beta = 1$), not the held-out counts.

## Reconstruction

Methods denoise the training counts as they are.

![Reconstruction leaderboard](leaderboard_reconstruction.png)

## Spillover removal

Before the methods saw them, 20% of each cell's training molecules were moved to its neighbours
(on datasets with molecule positions, Xenium and CosMx, the molecules nearest to another cell are reassigned to it). The held-out molecules
were split off before that, so they are free of the simulated spillover.

![Spillover leaderboard](leaderboard_spillover.png)

## Boards on subsets of the datasets

The same scores, averaged over a subset of the datasets. Scaling is per dataset, so no dataset's
scores change. Each board also has a version drawn from no denoising (`*_from_baseline.png`). The
simulated-truth boards on the same subsets are in [simulated_truth](simulated_truth/README.md#boards-on-subsets).

### Imaging-based assays

34 datasets (68 with spillover): Xenium, Xenium Prime 5K, Atera WTA, CosMx, MERFISH, seqFISH, STARmap.
Reconstruction: biPCA 0.68, SAVER 0.67, Sanity 0.67, scVI 0.67, MAGIC 0.66; no denoising 0.51.

[![Reconstruction, imaging-based assays](leaderboard_reconstruction_imaging.png)](leaderboard_reconstruction_imaging.svg)

[![Spillover removal, imaging-based assays](leaderboard_spillover_imaging.png)](leaderboard_spillover_imaging.svg)

### Sequencing-based assays

66 datasets (132 with spillover): Visium, Visium CytAssist, Visium HD, Slide-seqV2, Slide-tags,
Stereo-seq, DBiT-seq, Spatial Transcriptomics. Reconstruction: Sanity 0.70, SAVER 0.69, MAGIC 0.68, biPCA 0.66;
no denoising 0.54.

[![Reconstruction, sequencing-based assays](leaderboard_reconstruction_sequencing.png)](leaderboard_reconstruction_sequencing.svg)

[![Spillover removal, sequencing-based assays](leaderboard_spillover_sequencing.png)](leaderboard_spillover_sequencing.svg)

### Imaging datasets with molecule positions

25 datasets (50 with spillover): 17 Xenium, 7 CosMx and the Atera WTA crop, whose molecule positions are the input of
DenoIST and Proseg. The Stereo-seq olfactory bulb also has them but is in the sequencing subset.
Reconstruction: biPCA 0.68, SAVER 0.67, scVI 0.67; no denoising 0.51, Proseg 0.49, DenoIST 0.31 with
molecules and 0.48 with centroids. Both score below no denoising here: DenoIST removes 13-41% of the
counts, which costs it on MCV, and neither gains on the marker metrics against the held-out counts,
which contain the same real segmentation spillover.

[![Reconstruction, imaging datasets with molecule positions](leaderboard_reconstruction_molecules.png)](leaderboard_reconstruction_molecules.svg)

[![Spillover removal, imaging datasets with molecule positions](leaderboard_spillover_molecules.png)](leaderboard_spillover_molecules.svg)

## Background-aware MCV on datasets with negative controls

A separate pair of boards on the 15 imaging datasets that count negative controls per cell:

- Xenium mouse brain replicates 1-3 and the hosted `mouse_brain_xenium`.
- Xenium lung fibrosis (4 sections) and the hosted `vannan2025_lung_xenium`.
- Xenium renal cancer (4 patients).
- CosMx liver (normal and carcinoma).

Files `leaderboard_*_negcontrol*`. The two MCV columns are replaced by `mcv_background` and `mcv_background_knn15`:

- The Poisson loss of the held-out counts under the prediction plus each cell's expected background $s f_i$.
- $f_i$ is the cell's negative-control probe molecules per probe species plus its unused-code molecules per code.
- $s = 0.1$ is the held-out fraction.

The other five metrics are unchanged. A method that keeps the background predicts it twice. Removing exactly the background is ideal. Equation and data: [docs/background_mcv.md](../../docs/background_mcv.md).

| Check (15 datasets, both boards) | Result |
|---|---|
| Controls: held-out < no denoising < shuffled (distance to the ideal) | holds on 30 of 30 for both metrics |
| Rank agreement with the ordinary MCV, method means (MCV / 15 neighbours) | Spearman 0.997 / 0.955 (reconstruction), 0.998 / 0.963 (spillover) |
| Overall board rank, all seven metrics | Spearman 1.000 (reconstruction, no method moves), 0.994 (spillover, 4 of 22 methods move) |

Rankings hardly change, because the background is small next to the counts: on Xenium 0.0004 to
0.011 false molecules per gene and cell, against 0.5 to 1.3 molecules per gene and cell; on the
CosMx liver 0.04-0.07, larger, but still a small share of the counts of the 1,000-gene panel.

- **Main effect:** every score moves towards no denoising. All methods carry the same background, so the distance to the ideal grows by a similar amount for all of them. The 15-neighbour version moves more, by about 0.05: pooling removes noise, so the bias counts for more.
- **DenoIST:** gains, because it removes counts. The 15-neighbour score rises by +0.07 (molecules) and +0.04 (radius 1nn). It stays at the bottom (21st-22nd).
- **Proseg:** drops by 0.007 per cell and 0.017 over 15 neighbours. Per cell its rank is unchanged (17th). Over 15 neighbours it moves from 19th to 17th (reconstruction), as the methods around it drop more.
- **Low-rank methods (15-neighbour version, reconstruction):** truncated SVD drops by 0.07 and moves from 12th to 15th of 22. ALRA drops by 0.03 and rises by one place. biPCA drops by 0.08 and moves from 3rd to 4th.

A side effect: the background is a floor under predictions of exactly zero. The Poisson loss of a zero prediction for a held-out molecule is large ($\log 10^{-6}$), and a floor of $s f_i$ lowers it. This helps the training counts and methods that output zeros (DenoIST, Proseg, ALRA), even where $f_i$ is tiny.

Per-method details are in `background_mcv_ranks.tsv` (each MCV metric) and `background_mcv_overall.tsv` (overall). The control checks are in `background_mcv_controls.tsv`.

Not included:

- **CosMx colorectal:** its per-cell counts were not kept.

![Reconstruction, datasets with negative controls, background-aware MCV](leaderboard_reconstruction_negcontrol.png)

## How to read them

**The truth.** On both boards, every metric compares each cell with its own held-out molecules,
an independent sample of the same cell, as molecular cross-validation does:

| Metric | Compared with each cell's held-out molecules |
|---|---|
| MCV Poisson | its predicted counts (Poisson loss) |
| MCV, 15 neighbours | the same after pooling it with its 14 nearest neighbours |
| Spatial contrast | its difference from its 10 nearest neighbours, on profiles normalised to the same depth per cell: the calibration slope $\beta = \sum PT / \sum P^2$ of the predicted ($P$) against the held-out ($T$) differences, distance $\lvert\log\beta\rvert$; 1 is the true size, blue too small (smoothed), orange too large (noise kept) ([docs/contrast_metrics.md](../../docs/contrast_metrics.md)) |
| Within-type contrast | the same against neighbours of its own type |
| Marker leakage | at a cell-type boundary, its share of other types' markers |
| Own-marker retention | at a cell-type boundary, its amount of its own type's markers |
| Cell-cell geometry | which cells are alike: the inner products between all pairs of cells' normalised profiles (correlation, noise-corrected) |

**The scale.** Per dataset and metric, shuffled profiles score 0, no denoising (the training
counts as they are) 0.5 and the held-out counts 1. The held-out counts'
score is a ceiling no method can reach, as they also match their own sampling noise; what matters
is how far a method gets above no denoising. The overall score is the mean of the seven metrics; an
assay's the same over its datasets. For the two contrast metrics, the ideal is the true size of the contrast
($\beta = 1$), not the held-out counts. Scored as a prediction, the held-out counts are normalised
by their own small depth, so their slope is mostly a little below 1 (median 0.96). They score about
0.95 there, and below no denoising on two low-depth spillover datasets.

**The marks.** As on the OpenProblems leaderboards (funkyheatmap's "funkyrect"), a score is a
circle that grows with it up to 0.8, then a square whose corners get sharper up to 1. Each board
also comes in a version "from baseline" (`leaderboard_*_from_baseline.png`), in which the smallest
mark is no denoising (0.5) and scores below it are a small ×, so the differences between methods
above no denoising are easier to see.

**Colour.** For the marker metrics, blue means a method has, on average, fewer foreign or own
markers than the held-out counts (removed), orange more (leakage added, own markers inflated). For the contrast metrics, blue means the predicted
contrast is smaller than the true one ($\beta > 1$: over-smoothed), orange larger ($\beta < 1$:
noise kept or exaggerated).

**The controls.** No denoising: the training counts. Held-out counts: the target itself. Observed
counts: training plus held-out, so they contain the target. Shuffled: profiles given to the wrong
cells. On the spillover board, also the training counts before the spillover, as a reference.

**Runtime and memory.** The last two columns are each method's wall time and peak memory, averaged
over the board's datasets, from Nextflow's trace (`realtime` and `peak_rss` of the method's task;
CPU memory only, not GPU memory). They come from crops of at most a few thousand cells, run on one
machine with an H100 GPU and 16 CPUs, often several tasks at a time, so they are only a rough
comparison. A darker box is faster or smaller. spaVAE has none (n/a): it ran on another machine,
without a trace.

## Files

| File | Contents |
|---|---|
| `leaderboard_*.png`, `leaderboard_*.svg` | the figures (300 dpi, and vector) |
| `leaderboard_*_from_baseline.png`, `.svg` | the same with marks starting at no denoising |
| `leaderboard_*.tsv` | the scaled scores, runtime (s) and peak memory (GB) in the figures |
| `runtime_memory.tsv` | runtime and peak memory per board and method: mean and maximum over datasets |
| `*_imaging*`, `*_sequencing*`, `*_molecules*` | the boards, tables and `runtime_memory_<subset>.tsv` on the subsets |
| `*_negcontrol*`, `background_mcv_*.tsv` | the background-aware MCV boards, their raw and scaled scores, and the comparison with the ordinary MCV |
| `scaled_scores.tsv` | every scaled score (dataset, board, method, metric) |
| `raw_scores.tsv` | every raw distance before scaling |

**Updating.** In a repository where `scripts/run_benchmark/run_test_local.sh` has run (it keeps
the predictions in Nextflow's `work/` directory):

    uv run scripts/run_benchmark/score_boards.py <repository> results/latest --trace <publish dir>/trace.txt

`run_test_local.sh` writes the trace to `<publish dir>/trace.txt`. Without `--trace`, the script
uses `<repository>/trace.txt` and `<repository>/temp/results/*/trace.txt` if they exist, and leaves
out the resource columns if there is none. `--plot-only` redraws the figures from an existing
`scaled_scores.tsv` in the output directory, without scoring again; with `--subset imaging`,
`sequencing` or `molecules` it draws the boards on that subset (molecule positions are looked up in
the run directories' `temp/test_benchmark/<dataset>/train.anndata.zarr`).

To add a method to these boards without rescoring the others, score its run with `--raw-only`
(the controls must be in the same run, to check the split against `raw_scores.tsv`). Then append
its rows to `raw_scores.tsv` and redraw with `--from-raw <combined raw scores> --keep-resources`.
`--keep-resources` keeps the runtime and memory of the methods that the run's traces don't cover
from the existing `runtime_memory*.tsv`. Without it, they are dropped from the redrawn boards.
Draw each subset the same way with `--subset`; for `negcontrol`, use `raw_scores_negcontrol.tsv`.
spaVAE was added this way, scored and drawn in the amd64 `process_dataset` image (see the run notes).

The previous leaderboard, on 43 datasets with the earlier scoring, is in
[`results/2026-12-09_43_datasets`](../2026-12-09_43_datasets/README.md). The boards of the big run alone
(86 datasets, before the datasets of 11 December) are in this directory at commit 052f12c.
