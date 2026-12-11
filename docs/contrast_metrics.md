# Spatial contrast metrics from cross-split products

**Question.** The spatial and within-type contrast metrics compare a cell's difference from its
neighbours in the prediction with the same difference in the held-out counts. At 10% held-out depth
the held-out contrast is mostly noise. The earlier metric corrected for it by subtracting the
expected noise, `sum T^2 - sum N`: two nearly equal numbers. The held-out counts then score a
corrected correlation far above 1 (median 3.9 on the simulations, 12 on real data). The correlation
also ignores the size of the contrast: shrinking every contrast tenfold scores the same. What should
be asked is whether a method shrinks the observed contrast to the true size.

**Key fact.** The training and held-out noise are independent. Any product of a quantity made from
the training data (a prediction, or the training counts) with the held-out counts is therefore
unbiased for the same product with the true expression. No noise has to be subtracted.

**Answer.** The calibration slope replaces the noise-corrected correlation in both contrast columns of
the boards. Its held-out version ranks methods like its true-expression version: on the simulations
the mean Spearman is 0.93 for the spatial contrast and 0.80 within type, against 0.72 and 0.36 for
the current correlation. It passes the controls, and it has no undefined values and no subtraction.
The cross-split direction ranks methods exactly as the current correlation does; only the
denominator changes. The spectrum's power ratio fails the controls. A band-wise slope of the
spectrum works, but it duplicates the contrast slope (r = 0.90), so it is not a board column. A
relative squared error tracks the truth too, but it rewards a flat contrast; it is not used.

## Metrics

Code: `src/utils/contrast_metrics.py` (`ContrastReference`). Each profile (prediction, training
counts, held-out counts or true expression) is normalised to the same depth per cell, the mean
training depth. The held-out counts are scaled with the training depth factors
`s_i = mean training depth / training depth of i` and by `training total / held-out total`, so they
estimate the true profile at the prediction's depth. Genes are weighted by `1/m_j`, with `m_j` the
gene's mean in the normalised training counts (as in `cell_geometry`; the 2,000 genes with the
largest mean). Neighbours are the 10 nearest cells, of any type (spatial contrast) or of the cell's
own type among its 30 nearest (within-type contrast), as before.

Notation: `P` is the prediction's contrast (a cell's profile minus the mean of its neighbours), `T`
the held-out counts' contrast, `C` the training counts' contrast, and `C*` the true contrast. Sums
run over cells and genes.

1. **Calibration slope.** `beta = sum(P T) / sum(P^2)`. The true contrast has `beta = 1`. An
   over-smoothed prediction has `beta > 1`; a noisy or over-sharp one has `beta < 1`. Distance
   `|log beta|`, capped at `log 1000` (also used for `beta <= 0`).
2. **Cross-split direction.** `r = sum(P T) / sqrt(sum(P^2) sum(C T))`. The denominator's
   `sum(C T)` is unbiased for `sum(C*^2)`, so no subtraction is needed. Distance `max(1 - r, 0)`.
3. **Relative squared error** (added here, combining 1 and 2):

       e = (sum P^2 - 2 sum P T + sum C T) / sum C T,

   an unbiased-numerator estimate of `|P - C*|^2 / |C*|^2`. In terms of the other two,
   `e = r^2 / beta^2 - 2 r^2 / beta + 1`. A calibrated prediction (`beta = 1`) has `e = 1 - r^2`;
   shrinking below the true size (`beta > 1`) and keeping noise (`beta < 1`) both raise it. Within a
   dataset it ranks predictions by `sum P^2 - 2 sum P T`, with no estimated quantity at all. The MSE
   against the held-out contrast rewards shrinking because `T` carries the held-out noise; this
   error is against the true contrast, and the posterior mean of the true contrast minimises it.
   Distance `max(e, 0)`.
4. **Spatial spectrum.** The eigenvectors `U` of the Laplacian `L = D - A` of the symmetrised
   10-nearest-neighbour graph of the cells (exact `eigh`; the crops have at most a few thousand
   cells), in six dyadic bands of the eigenvalue index: `[1, n/32)`, `[n/32, n/16)`, ...,
   `[n/2, n)`. The constant eigenvector is left out, and profiles are centred per gene.
   - **Power ratio** (as proposed): the prediction's power per band `sum_{k in b} |U_k^T X|^2`
     against the true power, estimated by the cross-split product `sum_{k in b} (U_k^T X_train)(U_k^T X_heldout)`.
     Distance: the mean over bands of `|log(power_pred / power_true)|`.
   - **Band-wise slope**: per band, `beta_b = sum_{k in b} (U_k^T X)(U_k^T X_heldout) / sum_{k in b} |U_k^T X|^2`,
     the calibration slope of item 1 restricted to one spatial frequency band. Distance: the mean
     over bands of `|log beta_b|`. Unlike the power ratio, it needs the prediction's pattern in each
     band to match the truth's, not only its power. The two highest bands alone are reported as
     `spectrum_slope_high`; that is where smoothing shows.

On the simulations each metric is also computed against the true expression (`true_mu`). There
`T` and `C` are replaced by the true contrast or projections, so the true version is exact.

## Validation

Scripts:

- `scripts/run_benchmark/contrast_validation.py` scores each prediction with the current and new
  metrics, against the held-out counts and, on the simulations, against `true_mu`;
- `scripts/run_benchmark/contrast_validation_summary.py` computes the tables below;
- `scripts/run_benchmark/score_boards.py` gives the real-data numbers. It always writes all
  candidates as raw columns (`*_corr`, `*_slope`, `*_nmse`, `*_xsplit`, `spatial_spectrum`,
  `spectrum_slope`).

Data:

- simulations: the STpuppeteer kidney simulations, seeds 1-3 (runs `bigrun2b` and `bigrun3s`), five
  leakage levels, clean and with 20% spillover: 30 datasets, 22 methods;
- real: the 189 real datasets of the runs (`bigrun`, `bigrun2`, `bigrun2b`, `bigrun2c`, `bigrun3s`, `bigrun3t`; clean and with spillover), all methods present on each.

### (a) Does the held-out version rank methods like the true-expression version?

Spearman correlation over the 22 methods (controls excluded) between each metric against the
held-out counts and the same metric against the true expression, per simulated dataset. The last
column is the Spearman correlation of the methods' mean scaled scores over the 30 datasets. For the
current contrast metric, the true version is the correlation with the true contrast.

| Metric                         |   Mean |   Median |   Min |   Of mean scaled |
|:-------------------------------|-------:|---------:|------:|-----------------:|
| spatial_contrast (current)     |   0.72 |     0.72 |  0.48 |             0.68 |
| spatial_contrast_xsplit        |   0.57 |     0.58 |  0.22 |             0.63 |
| spatial_contrast_slope         |   0.93 |     0.94 |  0.88 |             0.96 |
| spatial_contrast_nmse          |   0.9  |     0.91 |  0.66 |             0.96 |
| within_type_contrast (current) |   0.36 |     0.34 |  0.12 |             0.35 |
| within_type_contrast_xsplit    |   0.27 |     0.27 | -0.06 |             0.27 |
| within_type_contrast_slope     |   0.8  |     0.81 |  0.61 |             0.82 |
| within_type_contrast_nmse      |   0.87 |     0.87 |  0.72 |             0.93 |
| spatial_spectrum               |   0.52 |     0.56 | -0.12 |             0.51 |
| spatial_spectrum_high          |   0.57 |     0.62 | -0.29 |             0.6  |
| spectrum_slope                 |   0.94 |     0.93 |  0.89 |             0.96 |
| spectrum_slope_high            |   0.93 |     0.94 |  0.87 |             0.96 |

- **The slope and the relative error track the truth much better than the current correlation.**
  For the spatial contrast, 0.93 and 0.90 against 0.72; within type, 0.80 and 0.87 against 0.36.
- **The cross-split direction is no better than the current correlation.** Within a dataset it ranks
  methods exactly as the current correlation does when both use the same gene weights (checked on
  seed 1: 0.710 for both). The two differ only in the denominator, which is the same for every method
  of a dataset. The cross-split version fixes the denominator (it is never negative, see (d)), but not
  the ranking. With gene weights from the training counts (unbiased, used here) it agrees less (0.57
  over 30 datasets; 0.48 on seed 1) than with weights from the held-out counts' gene means (0.71 on
  seed 1). With held-out weights the slope would also agree more (0.95 against 0.90 on seed 1), but
  they are biased: they put the true expression's slope at 0.89 instead of 1.03 at 0% leakage. The
  metrics use the training weights.
- **The spectrum's power ratio fails.** See (b).
- **The band-wise spectrum slope tracks the truth** (0.94).

### (b) Controls, (c) real methods, (d) stability

Simulations: the share of the 30 datasets where shuffled is worse than no denoising, and where the
held-out counts are better than no denoising. Then the mean scaled score (shuffled 0, no denoising
0.5, distance 0 = 1) of the held-out counts and of the true expression, and the number of the 22
methods whose mean scaled score is above 0.6.

| Metric                         |   Shuffled < no denoising |   Held-out > no denoising |   Held-out scaled |   True expression scaled |   Methods > 0.6 (of 22) | Best                       |   Best scaled |
|:-------------------------------|--------------------------:|--------------------------:|------------------:|-------------------------:|------------------------:|:---------------------------|--------------:|
| spatial_contrast (current)     |                         1 |                      1    |              1    |                     0.57 |                       1 | saver                      |          0.64 |
| spatial_contrast_xsplit        |                         1 |                      1    |              1    |                     0.5  |                       1 | proseg                     |          0.6  |
| spatial_contrast_slope         |                         1 |                      1    |              0.87 |                     0.91 |                      14 | bipca                      |          0.96 |
| spatial_contrast_nmse          |                         1 |                      0.97 |              0.96 |                     0.84 |                      18 | saver                      |          0.87 |
| within_type_contrast (current) |                         1 |                      1    |              1    |                     0.27 |                       0 | proseg                     |          0.58 |
| within_type_contrast_xsplit    |                         1 |                      1    |              1    |                     0.26 |                       0 | proseg                     |          0.59 |
| within_type_contrast_slope     |                         1 |                      1    |              0.88 |                     0.87 |                      10 | magic                      |          0.96 |
| within_type_contrast_nmse      |                         1 |                      0.93 |              0.93 |                     0.83 |                      18 | saver                      |          0.87 |
| spatial_spectrum               |                         0 |                      0    |              0    |                     0.59 |                       7 | celltype_spatial_smoothing |          0.89 |
| spatial_spectrum_high          |                         1 |                      0    |              0    |                     0.61 |                       7 | celltype_spatial_smoothing |          0.92 |
| spectrum_slope                 |                         1 |                      0.97 |              0.84 |                     0.91 |                      11 | bipca                      |          0.96 |
| spectrum_slope_high            |                         1 |                      1    |              0.87 |                     0.9  |                      13 | bipca                      |          0.96 |

Real data, the same, with the share of undefined values:

| Metric                                      |   Datasets |   Shuffled < no denoising |   Held-out > no denoising |   Held-out scaled | Methods > 0.6   | Best                 |   Median method |   Undefined |
|:--------------------------------------------|-----------:|--------------------------:|--------------------------:|------------------:|:----------------|:---------------------|----------------:|------------:|
| spatial_contrast (current, correlation)     |        189 |                      1    |                      1    |              1    | 1/22            | saver 0.64           |            0.46 |           0 |
| spatial_contrast_xsplit                     |        189 |                      1    |                      1    |              1    | 1/22            | saver 0.69           |            0.46 |           0 |
| spatial_contrast_slope                      |        189 |                      1    |                      0.99 |              0.95 | 15/22           | saver 0.95           |            0.67 |           0 |
| spatial_contrast_nmse (relative error)      |        189 |                      1    |                      0.98 |              0.98 | 18/22           | saver 0.92           |            0.81 |           0 |
| within_type_contrast (current, correlation) |        189 |                      1    |                      1    |              1    | 1/22            | saver 0.64           |            0.44 |           0 |
| within_type_contrast_xsplit                 |        189 |                      1    |                      1    |              1    | 1/22            | saver 0.66           |            0.45 |           0 |
| within_type_contrast_slope                  |        189 |                      1    |                      1    |              0.96 | 13/22           | saver 0.94           |            0.64 |           0 |
| within_type_contrast_nmse (relative error)  |        189 |                      1    |                      0.98 |              0.98 | 18/22           | saver 0.92           |            0.83 |           0 |
| spatial_spectrum (power ratio)              |        189 |                      0.54 |                      0    |              0    | 9/22            | alra_no_rescale 0.77 |            0.45 |           0 |
| spectrum_slope (band-wise slope)            |        189 |                      1    |                      0.99 |              0.94 | 14/22           | saver 0.92           |            0.66 |           0 |
| cell_geometry                               |        189 |                      1    |                      1    |              1    | 1/22            | saver 0.64           |            0.49 |           0 |

- **The true expression scores far higher on the new metrics** (0.83-0.91) than on the current
  contrast metrics (0.58 and 0.27). The current within-type contrast puts the true expression below
  no denoising.
- **The held-out counts are not the ideal of the slope, the error and the spectrum.** As a
  "prediction" they are normalised by their own depth, about 30 molecules per cell at 10%. That
  normalisation is noisy, so their slope is 0.4 to 1.0, and in a few spillover simulations their
  error exceeds no denoising's. The ideal on these metrics is distance 0 (`beta = 1`, the true
  contrast), as for the marker metrics. On the simulations the true expression is the check.
- **Power-ratio spectrum: the controls fail.** Shuffled profiles are white noise in space, and so is
  most of no denoising's contrast at this depth. A ratio of powers can't tell them apart, so shuffled
  scores better than no denoising on every simulation. It is not used.
- **(d)** **(d) Stability.** The slope's only denominator is `sum P^2`, the prediction's own
contrast; it is zero only for a flat prediction, which gets the capped distance. No value is undefined,
on 189 real and 30 simulated datasets. The cross-split denominator `sum C T` was positive on every
dataset (spatial and within type), as was the current `sum T^2 - noise`. The current metric's problem
is the size of that denominator, not its sign: the held-out counts' corrected r has a median of 3.9 on
the simulations. With the cross-split denominator it is still 4.6, because the held-out counts contain
the held-out noise on both sides of `sum P T`. The spectrum had no band with a non-positive true power.

### Redundancy of the spectrum

Pearson correlation of scaled scores over datasets and methods (controls excluded):

|                            |   spatial_contrast_corr |   spatial_contrast_slope |   within_type_contrast_slope |   spatial_contrast_nmse |   spatial_spectrum |   spectrum_slope |   cell_geometry |
|:---------------------------|------------------------:|-------------------------:|-----------------------------:|------------------------:|-------------------:|-----------------:|----------------:|
| spatial_contrast_corr      |                    1    |                     0.56 |                         0.43 |                   -0    |               0.18 |             0.49 |            0.55 |
| spatial_contrast_slope     |                    0.56 |                     1    |                         0.88 |                    0.47 |               0.18 |             0.9  |            0.37 |
| within_type_contrast_slope |                    0.43 |                     0.88 |                         1    |                    0.57 |               0.1  |             0.86 |            0.31 |
| spatial_contrast_nmse      |                   -0    |                     0.47 |                         0.57 |                    1    |               0.47 |             0.59 |            0    |
| spatial_spectrum           |                    0.18 |                     0.18 |                         0.1  |                    0.47 |               1    |             0.24 |            0.22 |
| spectrum_slope             |                    0.49 |                     0.9  |                         0.86 |                    0.59 |               0.24 |             1    |            0.32 |
| cell_geometry              |                    0.55 |                     0.37 |                         0.31 |                    0    |               0.22 |             0.32 |            1    |

## Decision

The rule: a new contrast metric replaces the current one if it meets (a)-(d) and beats it on (a); the
spectrum becomes a column if it meets (a)-(d) and isn't redundant with cell-cell geometry.

- **Calibration slope: adopted.** It meets (a)-(d) and beats the current metric on (a), for the
  spatial and the within-type contrast. It replaces the correlation in both board columns
  (`score_boards.py --contrast slope`, the default). The colour of the mark shows the direction:
  blue for a contrast smaller than the true one (`beta > 1`), orange for a larger one.
  `--contrast correlation` gives the earlier metric, which raw_scores.tsv keeps as `*_corr`.
  Two caveats:
  - On (b), the held-out counts fall below no denoising on 2 of 189 real datasets (spatial) and 1 of
    189 (within type). These are low-depth spillover datasets, where the held-out counts are
    normalised by their own few molecules. The ideal of the slope is `beta = 1`, which the true
    expression nearly reaches on the simulations (0.91 and 0.87 scaled).
  - The slope measures the size of the contrast, not its pattern. A weak pattern shrunk to the right
    size also has `beta = 1`. On the simulations this does not happen among the benchmark's methods:
    their held-out slopes rank like their true ones.
- **Cross-split direction: not adopted.** It fixes the noise subtraction's denominator, but within
  a dataset it ranks methods exactly as the current correlation does, so it does not beat it on (a).
- **Relative squared error: not adopted.** It tracks the truth (0.90 and 0.87), but on real data it
  scores spatial kNN smoothing with 15 neighbours at 0.80. A flat contrast has relative error 1,
  while no denoising's is many times larger, so shrinking the contrast to zero scores well. That is
  the shrinking problem this work set out to avoid. Its spatial and within-type versions also
  correlate 0.99 with each other. It is available as `--contrast error`.
- **Spectrum: not a board column.** The power ratio fails (b): shuffled scores better than no
  denoising on every simulation and on 46% of the real datasets. The band-wise slope meets (a)-(d)
  and is not redundant with cell-cell geometry (r = 0.32). But it correlates 0.90 with the new
  spatial contrast slope and 0.86 with the within-type slope, so as a column it would count the same
  question twice. Both stay in raw_scores.tsv (`spatial_spectrum`, `spectrum_slope`). `--spectrum`
  adds the band-wise slope to the boards, and `--contrast-metrics` adds all the candidates.

## Effect on the boards

All 178 datasets of the main boards were rescored. Only the two contrast columns change; the other
five metrics are identical.

- **Simulated-truth boards** (`results/latest/simulated_truth/`, the main boards' seven metrics
  against `true_mu`): Spearman between the methods' scores on the held-out board and on the truth
  board, on the same 30 simulations (reconstruction / spillover):

  | | earlier correlation | calibration slope |
  |---|---|---|
  | spatial contrast | 0.72 / 0.62 | 0.96 / 0.93 |
  | within-type contrast | 0.27 / 0.43 | 0.82 / 0.80 |
  | overall board | 0.83 / 0.78 | 0.97 / 0.97 |
  | overall, real-data boards against the truth board | 0.62 / 0.64 | 0.86 / 0.85 |

- **Real data** (reconstruction, mean scaled score):
  - Spatial contrast: SAVER 0.96, MAGIC and biPCA about 0.90 (slightly over-smoothed, blue), DCA,
    Sanity, scVI and truncated SVD 0.73-0.82. Spatial kNN smoothing with 10 and 15 neighbours scores
    0.28 and 0.18, and DenoIST and Proseg about 0.5.
  - With the correlation, only SAVER was well above no denoising (0.65).
  - The overall scores rise (SAVER 0.61 to 0.69). Ranks move in the middle: expression kNN smoothing
    rises from 11th to 5th and Proseg drops from 7th to 14th, as do the other methods near no
    denoising.
- **Controls** on the main boards: shuffled < no denoising < held-out holds in 1,205 of 1,214 cases
  (1,208 before). The three new exceptions are the held-out counts' slopes on two low-depth spillover
  sections (see (b)).

## Caveats

- On the simulations, the held-out counts contain the simulated Gamma variation and leakage, which
  `true_mu` does not. No held-out metric can see them: at 40% leakage the true expression's
  held-out slope is about 0.7.
- The relative error is driven by `sum P^2`, the size of the predicted contrast. Noisy predictions
  (no denoising, ALRA with rescaling, Proseg, DenoIST) have a large `sum P^2` and score low. That is
  the point of it, but it makes the spatial and within-type errors similar to each other (their
  scaled scores correlate 0.99 on real data, against 0.92 for the two correlations).
