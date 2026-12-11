# Latest benchmark results


**Update, 11 December (partial):** the boards now also include the first batch of datasets added
on 11 December (glioblastoma ZH881T1 and three Visium HD mouse lung metastasis sections, each clean
and with spillover: 94 datasets), run at the same settings from `main` at fc0aaa9. More batches follow;
the text below still describes the 86-dataset run.

**Run:** all methods on all 43 test datasets across 11 assays, each also with 20% simulated
spillover (86 datasets), on the team's cloud machine, 10 to 11 December 2026 (`main` at 5a4abd4; settings in `scripts/run_benchmark/ci_paramsets.yaml`):
the six test datasets hosted by OpenProblems and 37 crops of LaminDB datasets
(`scripts/create_test_resources/crop_datasets.yaml`). Molecule positions: the Xenium datasets and
five of the six CosMx sections (all but 120). Scored with `scripts/run_benchmark/score_boards.py`.
On CosMx section 221, DenoIST's fit failed for every cell with its random seed and returned the
training counts; its two molecule-position variants were rerun there with the fix of #68 (seed 1)
and the boards rescored on 11 December (DenoIST's overall score drops by about 0.005).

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
- Reconstruction: SAVER 0.59, biPCA 0.54, MAGIC 0.54, ALRA without rescaling 0.54; no denoising
  0.53. Spillover removal: SAVER 0.58, MAGIC 0.53, biPCA 0.53; no denoising 0.52.
- Most methods gain on MCV but lose on spatial contrast and cell-cell geometry, where smoothing
  makes neighbouring or similar cells too alike; SAVER is the only method well above no denoising
  on the contrast metrics.
- DenoIST at cell centroids and Proseg change little on datasets without molecule positions
  (Proseg returns the training counts there), so they sit near no denoising. With positions,
  DenoIST removes 13-38% of the counts on the five CosMx sections with positions and 26-29% on
  the Xenium kidney; Proseg removes net 21-42% on CosMx.
- Controls: per dataset and metric, shuffled < no denoising < held-out counts holds in 577 of 578
  cases; the exception is own-marker retention on one glioblastoma crop, where shuffled profiles
  score 0.51.

## Reconstruction

Methods denoise the training counts as they are.

![Reconstruction leaderboard](leaderboard_reconstruction.png)

## Spillover removal

Before the methods saw them, 20% of each cell's training molecules were moved to its neighbours
(on datasets with molecule positions, Xenium and CosMx, the molecules nearest to another cell are reassigned to it). The held-out molecules
were split off before that, so they are free of the simulated spillover.

![Spillover leaderboard](leaderboard_spillover.png)

## How to read them

**The truth.** On both boards, every metric compares each cell with its own held-out molecules,
an independent sample of the same cell, as molecular cross-validation does:

| Metric | Compared with each cell's held-out molecules |
|---|---|
| MCV Poisson | its predicted counts (Poisson loss) |
| MCV, 15 neighbours | the same after pooling it with its 14 nearest neighbours |
| Spatial contrast | its difference from its 10 nearest neighbours (correlation, noise-corrected), on profiles normalised to the same depth per cell |
| Within-type contrast | the same against neighbours of its own type |
| Marker leakage | at a cell-type boundary, its share of other types' markers |
| Own-marker retention | at a cell-type boundary, its amount of its own type's markers |
| Cell-cell geometry | which cells are alike: the inner products between all pairs of cells' normalised profiles (correlation, noise-corrected) |

**The scale.** Per dataset and metric, shuffled profiles score 0, no denoising (the training
counts as they are) 0.5 (the red line on each bar) and the held-out counts 1. The held-out counts'
score is a ceiling no method can reach, as they also match their own sampling noise; what matters
is how far a method gets above no denoising. The overall score is the mean of the seven metrics; an
assay's the same over its datasets.

**The marks.** As on the OpenProblems leaderboards (funkyheatmap's "funkyrect"), a score is a
circle that grows with it up to 0.8, then a square whose corners get sharper up to 1. Each board
also comes in a version "from baseline" (`leaderboard_*_from_baseline.png`), in which the smallest
mark is no denoising (0.5) and scores below it are a small ×, so the differences between methods
above no denoising are easier to see.

**Colour.** For the marker metrics, blue means a method has, on average, fewer foreign or own
markers than the held-out counts (removed), orange more (leakage added, own markers inflated).

**The controls.** No denoising: the training counts. Held-out counts: the target itself. Observed
counts: training plus held-out, so they contain the target. Shuffled: profiles given to the wrong
cells. On the spillover board, also the training counts before the spillover, as a reference.

**Runtime and memory.** The last two columns are each method's wall time and peak memory, averaged
over the board's datasets, from Nextflow's trace (`realtime` and `peak_rss` of the method's task;
CPU memory only, not GPU memory). They come from crops of at most a few thousand cells, run on one
machine with an H100 GPU and 16 CPUs, often several tasks at a time, so they are only a rough
comparison. A darker box is faster or smaller.

## Files

| File | Contents |
|---|---|
| `leaderboard_*.png`, `leaderboard_*.svg` | the figures (300 dpi, and vector) |
| `leaderboard_*_from_baseline.png`, `.svg` | the same with marks starting at no denoising |
| `leaderboard_*.tsv` | the scaled scores, runtime (s) and peak memory (GB) in the figures |
| `runtime_memory.tsv` | runtime and peak memory per board and method: mean and maximum over datasets |
| `scaled_scores.tsv` | every scaled score (dataset, board, method, metric) |
| `raw_scores.tsv` | every raw distance before scaling |

**Updating.** In a repository where `scripts/run_benchmark/run_test_local.sh` has run (it keeps
the predictions in Nextflow's `work/` directory):

    uv run scripts/run_benchmark/score_boards.py <repository> results/latest --trace <publish dir>/trace.txt

`run_test_local.sh` writes the trace to `<publish dir>/trace.txt`. Without `--trace`, the script
uses `<repository>/trace.txt` and `<repository>/temp/results/*/trace.txt` if they exist, and leaves
out the resource columns if there is none. `--plot-only` redraws the figures from an existing
`scaled_scores.tsv` in the output directory, without scoring again.

The previous leaderboard, on 43 datasets with the earlier scoring, is in
[`results/2026-12-09_43_datasets`](../2026-12-09_43_datasets/README.md).
