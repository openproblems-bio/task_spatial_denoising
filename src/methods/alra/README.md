# ALRA

Adaptively-thresholded Low Rank Approximation. ALRA replaces the normalised expression matrix with
a low-rank approximation, then sets back to zero the values that are likely biological zeros. It
does not use the spatial coordinates.

## How it works

1. Each cell's training counts $c_{ij}$ (cell $i$, gene $j$) are divided by its library size
   $L_i = \sum_j c_{ij}$ and log-transformed:

   $$x_{ij} = \log\left(1 + \frac{c_{ij}}{L_i}\right)$$

   The scale is proportions, as in OpenProblems' `task_denoising`. Counts per 10,000 scored worse
   on the test benchmark.
2. ALRA's `choose_k` picks the rank $k$ from the gaps between consecutive singular values: it
   looks for the last gap that stands out from the gaps among the smallest singular values, which
   are taken to be noise.
3. A randomised SVD gives the approximation of rank $k$

   $$\hat X = U_k \Sigma_k V_k^\top .$$

4. Thresholding. For each gene $j$, the most negative value of $\hat X$ is taken as the size of
   the noise around zero. Values below that are set to zero:

   $$\tau_j = \left\lvert \min_i \hat x_{ij} \right\rvert, \qquad \hat x_{ij} \leftarrow 0 \ \text{ if } \hat x_{ij} \le \tau_j .$$

5. Rescaling (default). The non-zero values of each gene are shifted and scaled to the mean and
   standard deviation of its observed non-zero values. Observed values that the threshold set to
   zero are put back.
6. The result is transformed back to the scale of the training counts:

   $$\hat c_{ij} = L_i \left( e^{\hat x_{ij}} - 1 \right).$$

## Parameters in this benchmark

| Variant | Parameters | Why |
|---|---|---|
| `alra` | `rescale: true`, `norm: log` | ALRA as published |
| `alra_no_rescale` | `rescale: false`, `norm: log` | Uses the thresholded matrix (`A_norm_rank_k_cor`) with the observed values put back, without the rescaling step. On the test datasets the rescaling inflated the values and scored worse than no denoising on the squared-error metrics. |

- `choose_k` searches up to $K = \min(100, n_\text{cells} - 1, n_\text{genes} - 1)$, with the
  noise gaps starting at $\lfloor 0.8 K \rfloor$. Small panels need the cap.
- The random seed is fixed (`set.seed(0)`).
- All genes are used.

## Caveats

- Not spatial. Each cell is denoised from the expression of all cells.
- On small gene panels (a few hundred genes) the rank is bounded by the number of genes, so the
  low-rank structure is weaker than in scRNA-seq.
- The output is non-negative by construction (negative values are clipped before rescaling to
  counts).

## Reference

Linderman, G. C., Zhao, J., Roulis, M., Bielecki, P., Flavell, R. A., Nadler, B., Kluger, Y.
Zero-preserving imputation of single-cell RNA-seq data. *Nature Communications* 13, 192 (2022).
[doi:10.1038/s41467-021-27729-z](https://doi.org/10.1038/s41467-021-27729-z)

- Code: [KlugerLab/ALRA](https://github.com/KlugerLab/ALRA) (R, installed from the `master` branch).
- The truncated SVD baseline ([`truncated_svd`](../truncated_svd/README.md)) uses the same
  functions without the thresholding and rescaling.
