# biPCA

Biwhitened PCA. biPCA rescales the rows and columns of the count matrix so that the noise has the
same variance everywhere, finds how many singular values rise above the noise, and shrinks them
to recover the signal. It does not use the spatial coordinates.

## How it works

1. The training counts $Y$ (observations by genes) are read as a dense matrix. Each observation's
   library size $L_i = \sum_j Y_{ij}$ is kept for the end.
2. Biwhitening. The noise is modelled as $Y = X + E$ with a variance that depends on the mean
   (by default a quadratic function of it, fitted to the data). Sinkhorn scaling finds positive
   row and column factors $u_i$ and $v_j$ such that the scaled noise $u_i E_{ij} v_j$ has variance
   close to 1 on average in every row and every column.
3. Rank. For an $m \times n$ matrix of pure noise with unit variance, the singular values follow
   the Marchenko-Pastur law and the largest is close to $\sqrt{m} + \sqrt{n}$. Singular values of
   the scaled matrix above that edge are taken as signal. The script asks for at most
   $\min(200, \lfloor \min(m, n) / 2 \rfloor)$ components.
4. Shrinkage. The signal singular values are shrunk with an optimal shrinker for the chosen loss
   (Frobenius by default), and the other ones are set to zero.
5. The result is unscaled back to counts (`unscale=True`), negative values are set to 0, and each
   observation is rescaled to its own training library size:

   $$\hat Y_{ij} = Z_{ij} \frac{L_i}{\sum_k Z_{ik}} .$$

6. Fallback for sparse data. Biwhitening does not converge when some rows or columns have very
   few non-zero values. The script first removes observations and genes with fewer than 5
   non-zero counts (repeated until nothing changes), then tries 10 and 20 if biPCA fails. The
   left-out entries get the library size times the gene's share of all counts:

   $$\hat Y_{ij} = L_i \frac{\sum_k Y_{kj}}{\sum_{k,l} Y_{kl}} .$$

   If no threshold works, or fewer than 10 observations or genes remain, the component fails.

## Parameters in this benchmark

| Variant | Parameters | Why |
|---|---|---|
| `bipca` | `shrinker: frobenius` | biPCA's default shrinker |

- biPCA is not listed in `scripts/run_benchmark/ci_paramsets.yaml`, so it runs with the config
  defaults.
- The other shrinkers (`operator`, `nuclear`, `hard`, `soft`) are available but not run.
- The seed is fixed (`seed=0`).
- All genes are used, apart from the sparse ones left out in step 6.

## Caveats

- Not spatial. Each observation is denoised from the expression of all observations.
- The image is the PyTorch image with CUDA, but biPCA's default backend (`torch`) runs on the CPU,
  and the Nextflow labels do not ask for a GPU.
- The whole count matrix is made dense, so memory grows with observations times genes
  (the runner asks for `highmem`).
- Run time varies a lot between datasets: under a minute on most test crops of 1,500 cells, about
  15 minutes on the slowest. Each sparsity threshold that does not converge adds a full run.
- On sparse data (many genes with few counts, as in whole-transcriptome spot or bin data) a large
  part of the matrix can fall back to the simple library-size prediction of step 6.

## Reference

Stanley, J. S., Yang, J., Li, R., Lindenbaum, O., Kobak, D., Landa, B., Kluger, Y. Principled PCA
separates signal from noise in omics count data. *bioRxiv* (2025), preprint.
[doi:10.1101/2025.02.03.636129](https://doi.org/10.1101/2025.02.03.636129)

- Code: [KlugerLab/bipca](https://github.com/KlugerLab/bipca) (Python, installed from PyPI as
  `biPCA`).
- Related components: [`truncated_svd`](../truncated_svd/README.md) and
  [`alra`](../alra/README.md) are also low-rank methods, but pick the rank from the gaps between
  singular values and do not model the noise variance.
