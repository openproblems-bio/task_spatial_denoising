# Truncated SVD

A low-rank baseline. The normalised expression matrix is replaced by its approximation of rank $k$.
It is [ALRA](../alra/README.md) without the thresholding and rescaling steps, so the two together
show what those steps add. It does not use the spatial coordinates.

## How it works

1. Each observation's training counts $c_{ij}$ are divided by its library size
   $L_i = \sum_j c_{ij}$ and square-root transformed (the default):

   $$x_{ij} = \sqrt{\frac{c_{ij}}{L_i}}$$

   Observations without counts are divided by 1 and stay at 0.
2. ALRA's `choose_k` picks the rank $k$ from the gaps between consecutive singular values: it
   looks for the last gap that stands out from the gaps among the smallest singular values, which
   are taken to be noise.
3. ALRA's `alra` computes a randomised SVD, and its unthresholded matrix (`A_norm_rank_k`) is
   used:

   $$\hat X = U_k \Sigma_k V_k^\top .$$

4. Negative values are set to 0 before squaring (so they become 0, not positive), and the result
   is multiplied by each observation's own library size:

   $$\hat c_{ij} = L_i \max(\hat x_{ij}, 0)^2 .$$

## Parameters in this benchmark

| Variant | Parameters | Why |
|---|---|---|
| `truncated_svd` | `norm: sqrt` | The config default. The square root stabilises the variance of Poisson counts. |

- Not listed in `scripts/run_benchmark/ci_paramsets.yaml`, so it runs with the config default.
  `norm: log` (the transform ALRA uses) is available but not run.
- `choose_k` searches up to $K = \min(100, n_\text{obs} - 1, n_\text{genes} - 1)$, with the
  noise gaps starting at $\lfloor 0.8 K \rfloor$, as in [`alra`](../alra/README.md).
- The random seed is fixed (`set.seed(0)`).
- All genes are used.

## Caveats

- Not spatial. Each observation is denoised from the expression of all observations.
- The rank is chosen automatically and is not tuned for the metrics.
- Low-rank approximations spread some expression into entries that were zero, including genes
  that a cell does not express. ALRA's thresholding is meant to undo that; this baseline keeps it.
- It differs from `alra` in the transform too (square root here, log in `alra`), so the comparison
  is not only about the thresholding.
- Fast: seconds to about a minute per test dataset, on the CPU.

## Reference

The method has no paper of its own. The functions come from ALRA:

Linderman, G. C., Zhao, J., Roulis, M., Bielecki, P., Flavell, R. A., Nadler, B., Kluger, Y.
Zero-preserving imputation of single-cell RNA-seq data. *Nature Communications* 13, 192 (2022).
[doi:10.1038/s41467-021-27729-z](https://doi.org/10.1038/s41467-021-27729-z)

- Code: [KlugerLab/ALRA](https://github.com/KlugerLab/ALRA) (R, installed from the `master` branch),
  with `rsvd` for the randomised SVD.
- Related components: [`alra`](../alra/README.md) (the same steps plus thresholding and
  rescaling), [`bipca`](../bipca/README.md) (a low-rank method that models the noise variance).
