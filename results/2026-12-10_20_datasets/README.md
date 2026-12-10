# Benchmark results, 10 December 2026 (20 datasets)

Archived: these were the leaderboards in `results/latest` before the run on all 43 test datasets.

**Run:** all methods on 20 test datasets across 11 assays, each also with 20% simulated spillover,
on the team's cloud machine, 10 December 2026: the six test datasets hosted by OpenProblems
(branch `board-run`), and 14 crops of LaminDB datasets cut to at most 1,500 neighbouring cells
(branch `more-boards`, `N_OBS_LIMIT=1500`): CosMx (2 sections), Xenium Prime 5K (ovarian cancer),
Xenium (kidney, with molecule positions), MERFISH (mouse brain, human cortex), seqFISH, Stereo-seq
(Drosophila embryo, mouse embryo E9.5), Visium CytAssist (tonsil), Visium (glioblastoma),
Slide-seqV2, DBiT-seq and Slide-tags (tonsil). DenoIST and MIST run on the genes with the most
counts, and SAVER predicts the 2,000 genes with the most counts from other genes
(`scripts/run_benchmark/ci_paramsets.yaml`; SAVER rerun with that on the hosted datasets too).
Scored with `scripts/run_benchmark/score_boards.py` from both runs.

## Reconstruction

Methods denoise the training counts as they are.

![Reconstruction leaderboard](leaderboard_reconstruction.png)

## Spillover removal

Before the methods saw them, 20% of each cell's training molecules were moved to its neighbours
(on Xenium, the molecules nearest to another cell are reassigned to it). The held-out molecules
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

**The scale.** Per dataset and metric, shuffled profiles score 0, no denoising (the training
counts as they are) 0.5 (the red line on each bar) and the held-out counts 1. The held-out counts'
score is a ceiling no method can reach, as they also match their own sampling noise; what matters
is how far a method gets above no denoising. The overall score is the mean of the six metrics; an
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
