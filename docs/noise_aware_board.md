# Noise-aware board (experimental, not adopted)

**Question.** The held-out counts are the truth on every board, and their noise is assumed to be
Poisson: the contrast and geometry metrics subtract an estimate of the Poisson noise, and MCV uses a
Poisson loss. Real counts are over-dispersed. Does a board that models the held-out counts' noise as
negative binomial (NB), with the over-dispersion estimated from replicate sections, rank methods
closer to the truth?

**Answer: no.** On the simulations with a known truth, the noise-aware board appears to agree better
with the truth (rank correlation 0.54 to 0.74). The gain comes only from the two contrast metrics
breaking down: the estimated noise becomes larger than the total contrast variance, the metrics stop
measuring anything, and leaving them out gives the same agreement at f = 0. The controls fail at
every f > 0 on real data too. The default boards are unchanged. The option stays in
`score_boards.py` for further work.

Unlike the replicate-informed target of PR #60 (`docs/replicate_heldout_target.md`), the replicates
here only estimate the noise. The truth stays the held-out counts.

## Method

`scripts/run_benchmark/score_boards.py --noise-aware F` (or `NOISE_AWARE_F=F`):

- **Over-dispersion.** For each gene j and cell type t, `phi_tj` comes from `replicate_prior`
  (`src/utils/spatial_mcv.py`). It is estimated on the other sections of the same tissue: the
  2,500-cell crops in `--replicate-crops`, grouped by `REPLICATE_GROUPS` of `run_test_local.sh`. The
  three seeds of each STpuppeteer simulation count as replicates too. The model is
  `x_ij ~ NB(n_i m_tj, phi_tj)`. Groups labelled with per-section clusters (`label_column: cluster*`)
  are skipped, since their labels don't match between sections. Datasets without replicates are
  skipped.
- **Technical share f.** Only `f * phi` is treated as noise:
  - MCV and MCV over 15 neighbours use the NB loss (`nb_nll`) with over-dispersion `f * phi`. For
    the pooled counts, phi is aggregated with the replicate means.
  - In the contrast and geometry corrections, the held-out noise variance is
    `s^2 (y + f phi y (y - 1))`, an unbiased estimate of the NB variance, instead of `s^2 y`.
  - f = 0 reproduces the default board exactly (checked on CosMx section 120: largest difference 0).
- **Data.**
  - Real: all replicate groups of the current runs, 68 datasets (34 clean, 34 with spillover):
    CosMx colorectal (6 sections), MERFISH mouse brain (3), glioblastoma (5), SpaMosaic tonsil (3)
    and lymph node (3), DLPFC (12), Visium breast block A (2).
  - Simulated: STpuppeteer seed 1 at five leakage levels, clean and with spillover (10 datasets).
    Phi comes from seeds 2 and 3 (`stpuppeteer_kidney_leak<L>_seed{2,3}`, added in #82).
- **Scripts:** `scripts/run_benchmark/noise_aware/`:
  - `sim_phi.py`: recovery of the simulated over-dispersion;
  - `compare_f.py`: controls, held-out correlations, and rank changes with f;
  - `sim_rank.py`, `sim_rank_metric.py`: agreement with `results/latest/simulated_truth/`.

Median replicate phi per group:

| Group | Median phi |
|---|---|
| CosMx colorectal | 1.5-2.5 |
| MERFISH mouse brain | 1.0-1.4 |
| DLPFC | 0.22 |
| glioblastoma | 0.16-0.23 |
| SpaMosaic | 0.01-0.10 |
| Visium breast | 0.04-0.05 |
| STpuppeteer | 1.2-2.0 |

## The catch: technical versus biological variation

Phi estimated across sections within a cell type mixes:

- technical noise: capture and counting variation;
- real variation of the cells within the type (states, gradients, misannotated cells);
- differences in the type's mean between sections.

Only the technical part is noise relative to the held-out truth. f is the share assumed to be
technical. Nothing in the replicates tells the two apart, so f has to come from elsewhere:

- **On the simulations, f is known.** STpuppeteer draws `lambda ~ Gamma(mu*, CV)` with
  `CV = 0.87 mu*^-0.38`, then `y ~ Poisson(s lambda)`. Its truth (`true_mu`) excludes the Gamma
  noise, so the Gamma noise is the technical part.
- **On real data, f is not known.**
- **Measured floor (optional item).** The Xenium negative controls give a measured technical floor,
  but they measure only additive background:
  - Lung fibrosis: 0.010 negative-control codewords, 0.013 negative-control probes and 0.025
    unassigned codewords per cell, against 204 gene counts per cell over 343 genes.
  - Renal carcinoma: 0.006, 0.012 and 0.038 per cell, against 184 counts per cell.
  - Even with as few as 10 control features, the background per gene is under 0.5% of the mean
    count. It is Poisson-like additive noise, already covered by the Poisson term, and it says
    nothing about multiplicative (capture-efficiency) over-dispersion.
  - CosMx is different. On slide 1 of the colorectal atlas (whole transcriptome, 432,221 cells,
    `targets.hdf5`), the 50 negative probes give 1.08 counts per cell: 0.022 per probe and cell.
    For comparison:
    - the mean count of a gene is 0.042 per cell (median gene 0.031);
    - the mean of the 2,000 most-detected genes, the benchmark's selection, is 0.145.
  - So background is about 15% of a typical benchmark gene's count, and 24% of all genes have a
    mean below one probe's background. It is technical, but it is an additive bias with
    Poisson-like variance. It is part of every held-out count, so a method that removes it is
    penalised by the held-out truth. It is not over-dispersion and still cannot set f.
  - For CosMx, the measured floor could instead be used to report how much of a method's removal
    is background. That is not done here.

## Validation

### (b) Does the replicate estimate recover the simulated over-dispersion?

`sim_phi.py` compares phi estimated from seeds 2 and 3 with the truth, per type and gene.

- **tech:** the Gamma noise CV², weighted by mu².
- **bio:** the within-type variation of `true_mu` around the type's mean.

| Leakage | phi_hat median | tech median | bio median | total median | log corr (hat, total) | tech / phi_hat (weighted) | tech / total (weighted) |
|---|---|---|---|---|---|---|---|
| 0% | 1.99 | 1.94 | 0.12 | 2.64 | 0.83 | 0.84 | 0.73 |
| 5% | 1.90 | 1.94 | 0.12 | 2.60 | 0.82 | 0.88 | 0.75 |
| 10% | 1.80 | 1.94 | 0.11 | 2.60 | 0.82 | 0.93 | 0.75 |
| 20% | 1.58 | 1.94 | 0.12 | 2.55 | 0.81 | 1.05 | 0.76 |
| 40% | 1.24 | 1.94 | 0.16 | 2.62 | 0.80 | 1.33 | 0.72 |

- The estimate follows the true total (log correlation 0.80-0.83) but is about 25% low at 0%
  leakage.
- Leakage lowers it further: leaked molecules average over neighbours.
- In this simulation most of the over-dispersion is technical, so the right f is about 0.8-1.
  Real tissue is unlikely to be like this: the simulation's within-type biology is small (0.12).

### (b) Agreement of the rankings with the simulated truth

Spearman correlation between the ranks of the 22 methods on the noise-aware board and on
the four-metric simulated-truth board of that time (now `results/latest/simulated_truth/four_metrics/`,
on seeds 1-3), over the same 10 seed-1 simulations. f = 0 is the default
held-out board.

| f | Reconstruction | Spillover |
|---|---|---|
| 0 | 0.54 | 0.52 |
| 0.25 | 0.52 | 0.56 |
| 0.5 | 0.75 | 0.70 |
| 1 | 0.74 | 0.73 |

Per metric (reconstruction; spillover similar):

| Metric | f = 0 | f = 0.5 | f = 1 |
|---|---|---|---|
| MCV | 0.87 | 0.86 | 0.86 |
| MCV, 15 neighbours | 0.78 | 0.80 | 0.80 |
| Cell-cell geometry | 0.58 | 0.58 | 0.58 |
| Marker leakage | 0.34 | 0.34 | 0.34 |
| Spatial contrast | 0.43 | 0.32 | undefined (all equal) |
| Within-type contrast | -0.28 | undefined | undefined |
| Mean without the two contrast metrics | **0.76** | 0.74 | 0.74 |

- **The NB loss changes almost nothing.** Neither does the NB noise in geometry. For contrast and
  geometry this is a structural limit: the noise term only changes the denominator of the
  noise-corrected correlation, one factor per dataset shared by all methods. It cannot reorder
  methods within a dataset. It only changes how far apart they are after scaling.
- **The gain at f ≥ 0.5 is the contrast metrics dropping out.** The within-type contrast
  disagrees with the truth (-0.28) and is removed. The board without the two contrast metrics
  reaches 0.76 already at f = 0.

### (a) Controls

| Data | f | Order violations (held-out < no denoising < shuffled) | Contrast undefined | Held-out spatial contrast r (median) | Held-out geometry r (median) |
|---|---|---|---|---|---|
| Sims (70 dataset-metrics) | 0 | 0 | 0% | 3.85 | 2.20 |
| Sims | 0.25 | 1 | 0-10% | 5.37 | 2.24 |
| Sims | 0.5 | 14 | 40-100% | (undefined) | 2.28 |
| Sims | 1 | 20 | 100% | (undefined) | 2.31 |
| Real (460) | 0 | 5 (own-marker retention, as on the default board) | 0% | 12.2 | 2.98 |
| Real | 0.25 | 56 | 37% | 16.1 | 3.09 |
| Real | 0.5 | 98 | 69% | (undefined) | 2.62 |
| Real | 1 | 137 | 97% | (undefined) | 1.67 |

- **(a) fails at every f > 0.** The added noise term often exceeds the total variance of the
  held-out contrast. The noise-corrected true variance becomes negative, every prediction
  (including the held-out counts) gets correlation 0, and the metric scores everyone 0.5.
- **The default board (f = 0) also fails the "about 1.2" criterion.** The held-out counts'
  noise-corrected correlation is far above 1 already with Poisson noise (median 12 on real data,
  3.9 on the simulations). On 500-cell crops at 10% held-out depth, the true contrast variance is a
  small difference of two large numbers. The boards clip the distance at 0, so this is hidden. It
  means the contrast metrics' scaling rests on a poorly estimated true variance, with or without NB
  noise.
- Geometry stays defined at every f. Its held-out r moves towards 1 at f = 1 on real data (2.98 to
  1.67) and stays near 2.2-2.3 on the simulations.

### (c) Robustness: who moves between f = 0 and f = 1

Real data, reconstruction board; Spearman of the method ranks against f = 0:

| f | Reconstruction | Spillover |
|---|---|---|
| 0.25 | 0.998 | 0.998 |
| 0.5 | 0.96 | 0.94 |
| 1 | 0.79 | 0.77 |

- **Up:** spatial kNN smoothing k15 (+0.13 overall, rank 22 to 15), k10 (+0.12), k5 (+0.08),
  scVI (+0.07, 13 to 7), cell-type spatial smoothing (+0.07), STAGATE (+0.06), resolVI (+0.06),
  expression kNN smoothing (+0.05), DCA (+0.04).
  - Almost all of it is contrast: spatial kNN k15 gains +0.45 on spatial contrast and +0.39 on
    within-type contrast, against +0.01 on MCV. scVI and STAGATE gain +0.19-0.21 on the contrast
    metrics.
  - These methods make neighbouring cells alike, which the contrast metrics penalise. When the
    metrics collapse to 0.5, the penalty disappears.
- **Down:** SAVER (-0.04: -0.11 on the contrast metrics, -0.06 on geometry) and Sanity (-0.00 to
  -0.02). They keep cell-to-cell differences, which the contrast metrics rewarded.
- MCV with the NB loss moves every method by about +0.01. MCV over 15 neighbours moves scVI
  (+0.03) and Sanity (+0.03) slightly.

## Decision

The merge rule is (a) holds and (b) improves at some f. It is not met:

- (a) fails at every f > 0.
- The (b) improvement comes from the contrast metrics breaking down, not from a better noise model.

So no noise-aware board goes into `results/`. The code is kept as an experimental option; the
default boards are unchanged (f = 0 is identical, and without `--noise-aware` nothing changes).

What the evaluation does suggest:

1. **The contrast metrics are the weak point.** On the simulations they agree with the truth worst
   (0.43 and -0.28). Their held-out correlation is far above 1 already with Poisson noise. A more
   stable estimate of the true contrast variance (e.g. pooling over genes or more cells) or a
   different normalisation would help more than a better noise model.
2. **The geometry metric stays defined under NB noise**, and on real data the held-out
   correlation moves towards 1 as f grows. It could use NB noise with a modest f once f can be
   set.
3. **Setting f needs a measurement of technical over-dispersion.** Examples: technical replicates
   of the same cells, or spike-ins. The negative-control counts of Xenium and CosMx measure only
   the additive background, which is negligible here.

## Addendum: all three seeds

With seeds 2 and 3 run as well (30 simulated datasets; phi for each seed from the other two), the
default held-out board agrees with the four-metric truth board (`simulated_truth/four_metrics/`) at 0.51 (reconstruction) and 0.49 (spillover). The
noise-aware board agrees at 0.66 and 0.65 (f = 0.5) and at 0.66 and 0.68 (f = 1). Per metric at
f = 1 (reconstruction), MCV falls from 0.93 to 0.82, MCV over 15 neighbours from 0.80 to 0.76, and
geometry stays at 0.55; the contrast metrics are undefined. The default board without its contrast
metrics agrees at 0.74, better than any noise-aware board. The conclusion stands: the NB noise model
does not bring the rankings closer to the truth, and dropping the contrast metrics accounts for the
apparent gain.
