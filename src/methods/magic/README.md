# MAGIC

Markov Affinity-based Graph Imputation of Cells. MAGIC builds a graph of similar cells from their
expression and diffuses the expression over it, so each cell becomes a weighted average of
cells that look like it. It does not use the spatial coordinates.

## How it works

1. Each observation's training counts $c_{ij}$ are divided by its library size
   $L_i = \sum_j c_{ij}$ and transformed (log by default):

   $$x_{ij} = \log\left(1 + \frac{c_{ij}}{L_i}\right)$$

   The scale is proportions, as in OpenProblems' `task_denoising`. Counts per 10,000 scored worse
   on the test benchmark.
2. The data is reduced to at most 100 principal components, and a k-nearest-neighbour graph is
   built with $k = 5$.
3. Affinities. Each cell $i$ gets a bandwidth $\sigma_i$, its distance to the $k$-th nearest
   neighbour. The kernel with decay $a$ is

   $$K_{ij} = \exp\left(-\left(\frac{d_{ij}}{\sigma_i}\right)^{a}\right),$$

   made symmetric and normalised by row into a Markov matrix $M$.
4. Diffusion. The matrix is raised to the power $t$ and applied to the data:

   $$\hat X = M^{t} X .$$

   With the `exact` solver this is done on all genes. With the `approximate` solver it is done on
   the principal components, and the result is projected back to the genes.
5. Negative values are set to 0, the transform is undone, and the result is multiplied by each
   observation's own library size:

   $$\hat c_{ij} = L_i \left( e^{\hat x_{ij}} - 1 \right).$$

## Parameters in this benchmark

| Variant | Parameters | Why |
|---|---|---|
| `magic` | `solver: exact` | MAGIC as published |
| `magic_approx` | `solver: approximate` | Diffusion on the principal components, which is faster on large data |

- Both variants use the config defaults `norm: log`, `decay: 1`, `t: 3`. A `sqrt` transform is
  available but not run.
- The number of neighbours is 5 (MAGIC's default), or fewer on datasets with 5 observations or
  less. The number of principal components is $\min(100, n_\text{obs} - 1, n_\text{genes})$.
- The seed is fixed (`random_state=0`).
- All genes are used.

## Caveats

- Not spatial. Neighbours are found in expression space, not in the tissue. See
  [`spatial_knn_smoothing`](../spatial_knn_smoothing/README.md) for the spatial version.
- Diffusion pulls cells towards the average of their neighbourhood in expression space, so it can
  blur real differences between similar cells and lower the spatial contrast metrics.
- The approximate solver can give small negative values; they are set to 0 before the transform is
  undone.
- Runs on the CPU. It is one of the fastest methods here (seconds per test dataset).

## Reference

van Dijk, D., Sharma, R., Nainys, J., Yim, K., Kathail, P., Carr, A. J., et al. Recovering gene
interactions from single-cell data using data diffusion. *Cell* 174(3), 716-729.e27 (2018).
[doi:10.1016/j.cell.2018.05.061](https://doi.org/10.1016/j.cell.2018.05.061)

- Code: [KrishnaswamyLab/MAGIC](https://github.com/KrishnaswamyLab/MAGIC) (Python package
  `magic-impute`, installed without its version pins).
- Related components: [`expression_knn_smoothing`](../expression_knn_smoothing/README.md) is a
  simpler average over neighbours in expression space.
