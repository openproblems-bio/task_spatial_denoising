# Molecular cross-validation over spatial neighbourhoods

Molecular cross-validation after pooling each cell or spot with its nearest spatial neighbours.
It asks whether a method's gain over the training counts holds at coarser spatial resolutions.
Pooling removes noise by itself, so all methods, including no denoising, get closer to the
held-out data as the neighbourhoods grow. The scores are therefore relative to no denoising on the
same dataset and neighbourhood size.

## How it is computed

The held-out counts $y$, the prediction and the training counts (the no-denoising baseline) are
treated in the same way. Negative values of the prediction are set to 0, and the prediction and the
training counts are rescaled to the held-out library size (multiplied by
$T_\text{test} / T_\text{train}$, as in [`mcv`](../mcv/README.md)).

1. For $k \in \lbrace 5, 15, 50 \rbrace$, a binary matrix $A^{(k)}$ links each observation to
   itself and its $k - 1$ nearest spatial neighbours, so each meta-spot has $k$ members. Each
   matrix is summed over the meta-spot:

   $$Y = A^{(k)} y, \qquad \hat Y = A^{(k)} \hat y, \qquad B = A^{(k)} b$$

   with $\hat y$ the rescaled prediction and $b$ the rescaled training counts.
2. Two losses per $k$:
   - the Poisson deviance (half the mean deviance), the Poisson loss minus its minimum:

     $$D(\hat Y, Y) = \frac{1}{nG} \sum_{i,j} \left( \hat Y_{ij} - Y_{ij} \log(\hat Y_{ij} + 10^{-6}) \right) - \frac{1}{nG} \sum_{i,j} \left( Y_{ij} - Y_{ij} \log(Y_{ij} + 10^{-6}) \right)$$

   - the bias-corrected square-root error of [`mcv`](../mcv/README.md),
     $S(\hat Y, Y) = \frac{1}{nG} \sum_{i,j} \left( \sqrt{Y_{ij}} - E[\sqrt{Z_{ij}}] \right)^2$
     with $Z_{ij} \sim \text{Poisson}(\hat Y_{ij})$.
3. Each loss is reported as the share of the baseline's loss that the method removes:

   $$\text{score} = 1 - \frac{\text{loss}(\hat Y, Y)}{\text{loss}(B, Y)}$$

Metric ids: `mcv_knn5_poisson_rel`, `mcv_knn15_poisson_rel`, `mcv_knn50_poisson_rel`,
`mcv_knn5_sqrt_mse_rel`, `mcv_knn15_sqrt_mse_rel`, `mcv_knn50_sqrt_mse_rel`. All are higher is
better, at most 1. 0 is as good as no denoising, negative is worse. 1 would match the held-out
counts exactly, which no method can reach, as they are noisy themselves. The raw losses are
printed in the component log.

**On the leaderboard** (`scripts/run_benchmark/score_boards.py`), only $k = 15$ with the Poisson
deviance is used ("MCV, 15 neighbours"). It takes the raw deviance $D(\hat Y, Y)$, not the ratio to
no denoising, minus that of the held-out counts (about 0). It is then scaled per dataset with the
controls: shuffled 0, no denoising 0.5, held-out counts 1.

## Parameters in this benchmark

- $k = 5, 15, 50$ observations per meta-spot, including the observation itself. They are fixed in
  the script and must match the metric ids in the config.
- Neighbours are counted, not measured by distance. On a Visium grid, 15 spots are about the first
  two rings. On imaging data with cells, 15 cells cover a small niche.
- The same graph is used for the held-out counts, the prediction and the baseline.

## Caveats

- Compare methods within one $k$, not across. Scores shrink towards 0 as $k$ grows, because
  pooling alone already removes noise.
- The square-root loss includes the irreducible Poisson noise of the held-out counts, so its gains
  are smaller than those of the deviance.
- At large $k$, the pooled target is smooth. Methods that smooth over spatial neighbours lose
  little here, even if they blur differences between cells. The contrast metrics check that.
- In small crops, observations at the edge pool with neighbours on one side only, and with
  $k = 50$ a meta-spot covers a large part of a crop of 1,500 cells.
- As in [`mcv`](../mcv/README.md), molecules from the wrong cell are in both halves of the split.
  Molecules that moved between members of one meta-spot also stay in its sum, so this metric
  is not suited to measure the removal of spillover.
- If the baseline's loss is 0 or below, the score is undefined (NaN).

## Reference

Batson, J., Royer, L., Webber, J. Molecular cross-validation for single-cell RNA-seq. *bioRxiv*
(2019). [doi:10.1101/786269](https://doi.org/10.1101/786269). No later journal version was found.

- The pooling over spatial neighbours is specific to this benchmark. It is not part of the
  original method.
