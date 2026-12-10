# Molecular cross-validation (MCV)

How well each cell's or spot's denoised profile predicts its held-out molecules. This is the
standard molecular cross-validation loss of Batson et al. (2019). A method that removes noise
predicts the held-out molecules better than the training counts do. A method that removes signal,
or adds structure that is not in the data, predicts them worse. The metric works at the level of
single observations and genes. It does not use the spatial coordinates.

## How it is computed

`process_dataset` splits the counts $x_{ij}$ of observation $i$ and gene $j$ by binomial thinning:
the training count is $x_{ij}^\text{train} \sim \text{Binomial}(x_{ij}, 0.9)$ and the held-out count
is $y_{ij} = x_{ij} - x_{ij}^\text{train}$. If the counts are Poisson, the two halves are
independent Poisson variables with means $0.9\mu_{ij}$ and $0.1\mu_{ij}$.

1. Negative values of the prediction $\hat x_{ij}$ are set to 0. The prediction is rescaled from
   the training to the held-out library size, with $T_\text{train}$ and $T_\text{test}$ the total
   training and held-out counts of the dataset:

   $$\hat y_{ij} = \frac{T_\text{test}}{T_\text{train}} \max(\hat x_{ij}, 0)$$

2. `mcv_poisson` (lower is better) is the mean Poisson negative log likelihood over all $n$
   observations and $G$ genes, without the $\log y!$ term:

   $$L_\text{Poisson} = \frac{1}{nG} \sum_{i,j} \left( \hat y_{ij} - y_{ij} \log(\hat y_{ij} + 10^{-6}) \right)$$

   It is the same as `poisson_nll_loss` in Batson et al.'s `molecular_cross_validation` package.
3. `mcv_sqrt_mse` (lower is better) is the squared error on the square-root scale. Since
   $E[\sqrt{y}] \lt \sqrt{E[y]}$, comparing $\sqrt{y}$ with $\sqrt{\hat y}$ would favour predictions
   shrunk towards zero. The prediction is treated as a Poisson rate and turned into the expected
   square root of a Poisson variable with that rate, as Batson et al. do:

   $$L_\text{sqrt} = \frac{1}{nG} \sum_{i,j} \left( \sqrt{y_{ij}} - E\left[\sqrt{Z_{ij}}\right] \right)^2, \qquad Z_{ij} \sim \text{Poisson}(\hat y_{ij})$$

   $E[\sqrt{Z}]$ is computed from the Poisson probabilities on a fine grid of rates up to 64, and
   from the expansion $\sqrt{\mu} - \frac{1}{8\sqrt{\mu}} - \frac{7}{128\mu^{3/2}}$ above that.

Neither metric is relative to no denoising. Compare them with the `no_denoising` control on the
same dataset.

**On the leaderboard** (`scripts/run_benchmark/score_boards.py`), MCV Poisson is the same loss
minus that of the held-out counts themselves (the `perfect_denoising` control):
$d = L_\text{Poisson}(\hat y, y) - L_\text{Poisson}(y, y)$. That difference is half the mean
Poisson deviance. It is 0 for the held-out counts and does not depend on the offset of the raw
loss. It is then scaled per dataset with the controls (shuffled 0, no denoising 0.5, held-out
counts 1). `mcv_sqrt_mse` is not on the leaderboard.

## Parameters in this benchmark

- The metric has no arguments.
- The split is made by `process_dataset` with `--train_frac 0.9` and `--split_method poisson`
  (binomial thinning), so the rescaling factor is about $1/9$.
- The prediction must be on the scale of the training counts. Log-transformed output scores
  badly.

## Caveats

- The raw `mcv_poisson` has a data-dependent offset. Its value is not comparable across datasets.
  Only differences between methods on the same dataset are meaningful.
- Predictions of exactly zero where the held-out count is positive cost $-\log(10^{-6}) \approx 14$
  per molecule. Methods that set many values to zero are penalised heavily.
- `mcv_sqrt_mse` includes the irreducible noise of the held-out counts (about 0.25 per entry for
  large counts), so even the held-out counts do not score 0.
- The independence of the two halves holds for Poisson counts. With overdispersed counts, a
  cell's own overdispersion lands in both halves and favours methods that keep it.
- Molecules assigned to the wrong cell (real spillover) are in both halves of the split. MCV
  cannot see them and penalises methods that remove them. Use `marker_leakage` for spillover.
- On datasets with simulated spillover, only the training counts get it, so a method that removes
  it can score better than no denoising.

## Reference

Batson, J., Royer, L., Webber, J. Molecular cross-validation for single-cell RNA-seq. *bioRxiv*
(2019). [doi:10.1101/786269](https://doi.org/10.1101/786269). No later journal version was found.

- Code: [czbiohub-sf/molecular-cross-validation](https://github.com/czbiohub-sf/molecular-cross-validation).
