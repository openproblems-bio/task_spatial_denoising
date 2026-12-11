# Spatial contrast

Whether a method keeps the real differences between a cell or spot and its neighbours, rather
than smoothing them away. The local contrast of an observation is its expression minus the mean
of its 10 nearest spatial neighbours. The metric compares the contrast of the prediction with the
true contrast. The true contrast is estimated from the held-out counts, with their Poisson noise
removed. A method that averages over neighbours flattens the contrast. A method that keeps the
training noise has a noisy contrast. Both score low.

## How it is computed

Negative values of the prediction are set to 0. The prediction $\hat y$ and the training counts
$b$ (no denoising) are rescaled to the held-out library size, as in [`mcv`](../mcv/README.md).
Everything is in count space.

1. $W$ is the row-normalised matrix of the 10 nearest spatial neighbours, without the observation
   itself, so $w_{in} = 1/10$ for each neighbour $n$ of $i$. The local contrast of a matrix $x$ is

   $$c_{ij}(x) = x_{ij} - \sum_n w_{in} x_{nj}$$

   and the held-out contrast is $t_{ij} = c_{ij}(y)$.
2. If the held-out counts are independent Poisson variables with means $\mu$, the noise variance
   of $t_{ij}$ is $\mu_{ij} + \sum_n w_{in}^2 \mu_{nj}$. It is estimated without bias by putting
   the held-out counts in place of $\mu$:

   $$v_{ij} = y_{ij} + \sum_n w_{in}^2 y_{nj}$$

3. Genes without held-out counts are dropped. Each gene is weighted by
   $\omega_j = 1 / \bar y_j$, with $\bar y_j$ its mean held-out count, so that every gene
   contributes comparably.
4. `spatial_contrast_mse_rel` (higher is better, at most 1). The noise-corrected error

   $$E(x) = \frac{1}{nG} \sum_{i,j} \omega_j \left( \left( c_{ij}(x) - t_{ij} \right)^2 - v_{ij} \right)$$

   estimates the error against the true contrast, if the prediction is independent of the held-out
   counts. The score is relative to no denoising: $1 - E(\hat y) / E(b)$. 0 is as good as no
   denoising, negative is worse.
5. `spatial_contrast_pearson` (higher is better, between -1 and 1). With
   $\tilde c_{ij} = \sqrt{\omega_j} c_{ij}(\hat y)$ and $\tilde t_{ij} = \sqrt{\omega_j} t_{ij}$,
   both centred on their overall mean:

   $$r = \frac{\overline{\tilde c \tilde t}}{\sqrt{\overline{\tilde c^2} \left( \overline{\tilde t^2} - \overline{\omega v} \right)}}$$

   where the bars are means over all observations and genes. The noise term in the denominator
   makes this an estimate of the correlation with the true contrast. It is 0 if either variance is
   0 or below.
6. The controls that contain the held-out molecules (`perfect_denoising`, `observed_counts`)
   reproduce the held-out noise, so the correction overshoots for them. The scores are clipped to
   their range (gain at most 1, correlation in $[-1, 1]$). The unclipped values are in the log.

**On the leaderboard** (`scripts/run_benchmark/score_boards.py`), the contrast differs in two
ways:

- The profiles are normalised to the same depth per cell, so that differences in depth between
  neighbours do not count as contrast. The prediction becomes
  $\hat x_{ij} \bar L / \sum_g \hat x_{ig}$, with $\bar L$ the mean training depth. The truth is
  $s_i y_{ij}$ with $s_i = \bar L / L_i$ and $L_i$ the training depth of cell $i$. Its noise
  variance is $s_i^2 y_{ij} + \sum_n w_{in}^2 s_n^2 y_{nj}$, and the gene weights are
  $1 / \overline{s y}_j$.
- The leaderboard does not use the correlation, but the **calibration slope** of the predicted
  contrast against the held-out contrast (since 11 December 2026; docs/contrast_metrics.md). With
  $P$ the prediction's contrast and $T$ the held-out contrast, both on depth-normalised profiles,
  genes weighted by $1/m_j$ ($m_j$ the gene's mean in the normalised training counts, the 2,000
  genes with the largest mean), and $T$ scaled by training total / held-out total:

  $$\beta = \frac{\sum_{i,j} P_{ij} T_{ij}}{\sum_{i,j} P_{ij}^2}$$

  The training and held-out noise are independent, so the numerator is unbiased for
  $\sum P_{ij} C^*_{ij}$ with $C^*$ the true contrast, and no noise has to be subtracted. The true
  contrast has $\beta = 1$. A prediction whose contrast is too small (over-smoothed) has
  $\beta > 1$, one that keeps noise or exaggerates has $\beta < 1$, and one unrelated to the truth
  has $\beta \approx 0$. The distance is $\lvert \log \beta \rvert$, capped at $\log 1000$ (also
  for $\beta \le 0$, or a flat prediction). It is scaled per dataset with the controls: shuffled 0,
  no denoising 0.5, distance 0 ($\beta = 1$) 1. The colour shows the direction: blue for a contrast
  smaller than the true one ($\beta > 1$), orange for a larger one.
- On the STpuppeteer simulations, the slope against the held-out counts ranks methods like the slope
  against the true expression (mean Spearman 0.93 over 30 datasets), where the earlier
  correlation did so at 0.72. `score_boards.py --contrast correlation` gives the earlier metric; the
  raw scores keep it as `spatial_contrast_corr`.

## Parameters in this benchmark

- 10 spatial neighbours, without the observation itself (fixed in the script). On a Visium grid,
  that is the first ring of 6 spots and part of the second.
- No cell types are used. For contrast within a cell type, see
  [`spatial_contrast_within_type`](../spatial_contrast_within_type/README.md).

## Caveats

- The correlation does not see the size of the contrast. A method that halves every contrast
  keeps its correlation. `spatial_contrast_mse_rel` penalises that. The leaderboard's calibration
  slope measures the size only: a weak pattern shrunk to the right size has $\beta = 1$. Its
  agreement with the true-expression slope on the simulations is the reason to prefer it
  (docs/contrast_metrics.md).
- In the component, contrast is in count space. Differences in depth between neighbouring cells
  count as contrast. The leaderboard removes them.
- Most of the contrast between a cell and its 10 neighbours is the difference between cell types.
  Variation within a type is measured by `spatial_contrast_within_type`.
- The noise correction assumes Poisson counts and independence of the prediction and the held-out
  counts. With overdispersed counts, the noise is underestimated.
- Spillover is in both halves of the split. It lowers the held-out contrast at boundaries. A
  method that removes real spillover has a larger contrast there, and is scored as wrong.
- In small crops, observations at the edge have neighbours on one side only.

## Reference

The split and the use of held-out molecules as an independent target follow molecular
cross-validation: Batson, J., Royer, L., Webber, J. Molecular cross-validation for single-cell
RNA-seq. *bioRxiv* (2019). [doi:10.1101/786269](https://doi.org/10.1101/786269).

The local contrast and its noise correction are specific to this benchmark.
