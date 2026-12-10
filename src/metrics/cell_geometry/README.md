# Cell-cell geometry (`cell_geometry`)

Whether a method keeps the cell-to-cell geometry of the data: which cells are similar to which, and
how strongly. Smoothing over spatial neighbours, or over a kNN graph in expression space, can make
cells look alike that are not and remove real differences between them. The per-cell losses (MCV)
barely notice this, because each cell is scored on its own.

The truth is each cell's held-out counts, as for every other metric.

Metric: `cell_geometry_pearson` (higher is better, in $[-1, 1]$).

## Computation

Let $y_{ij}$ be the held-out counts of cell $i$ and gene $j$, $t_i$ the training depth of cell $i$
and $\bar t$ its mean. Only the $G = 2000$ genes with the most held-out counts are used (all genes
with held-out counts if there are fewer).

**Held-out counts.** Each cell is scaled to the same depth with a factor from the training depth,
$s_i = \bar t / t_i$, so that the scaling does not depend on the held-out noise. Genes are centred
and scaled by their mean (Pearson-residual-like):

$$z_{ij} = \frac{s_i y_{ij} - m_j}{\sqrt{m_j}}, \qquad m_j = \frac{1}{n}\sum_i s_i y_{ij}.$$

**Prediction.** Each cell's prediction $x_{ij}$ is normalised to depth $\bar t$, then centred and
scaled by its own gene means $\hat m_j$:

$$\hat z_{ij} = \frac{\hat x_{ij} - \hat m_j}{\sqrt{\hat m_j}}, \qquad \hat x_{ij} = \bar t \, \frac{x_{ij}}{\sum_{j'} x_{ij'}}.$$

**Geometry.** The geometry is the matrix of inner products between cells,
$T_{ik} = \sum_j z_{ij} z_{kj}$ for the held-out counts and $P_{ik} = \sum_j \hat z_{ij} \hat z_{kj}$
for the prediction. Under Poisson noise, the noise of two different cells is independent, so for
$i \neq k$, $T_{ik}$ is unbiased for the inner product of the true profiles. Its square is not: with
$v_{ij} = s_i^2 y_{ij} / m_j$ the estimated noise variance of $z_{ij}$, the expected excess of
$T_{ik}^2$ is estimated without bias by

$$N_{ik} = \sum_j \left( v_{ij} z_{kj}^2 + z_{ij}^2 v_{kj} - v_{ij} v_{kj} \right).$$

**Score.** The correlation over all pairs of different cells, with the noise removed from the
held-out sum of squares:

$$r = \frac{\sum_{i \neq k} P_{ik} T_{ik}}{\sqrt{\sum_{i \neq k} P_{ik}^2 \, \left(\sum_{i \neq k} T_{ik}^2 - \sum_{i \neq k} N_{ik}\right)}}.$$

This estimates the correlation between the prediction's cell-cell similarities and the true ones
(the same idea as linear centred kernel alignment, Kornblith et al. 2019, with genes centred, so
that the matrices are centred too). $r = 1$ is the same geometry up to scale, $r \approx 0$ an
unrelated one. `cell_geometry_pearson` is $r$ clipped to $[-1, 1]$. On the leaderboards
(`scripts/run_benchmark/score_boards.py`) the distance $\max(1 - r, 0)$ is scaled like the other
metrics: shuffled 0, no denoising 0.5, held-out counts 1.

## Parameters

| Parameter | Value | Meaning |
|---|---|---|
| `N_GENES` | 2000 | genes with the most held-out counts on which the geometry is computed |
| `max_obs` | 5000 | larger datasets are scored on a random subset of 5,000 cells (seed 0), to keep the $n \times n$ matrices small |

The computation is two matrix products of size $n \times G$, a few seconds for 2,500 cells.

## Why this form

Two other candidates were tried on 5 test crops (Xenium, MERFISH, CosMx, Slide-seqV2, DBiT-seq):
the distance between the top-10 principal subspaces of the prediction and the held-out
counts (log-normalised), and the overlap of 15-nearest-neighbour graphs in PCA space and their
Laplacian eigenvectors. Both ordered the controls correctly, but ranked almost every method below
no denoising. The log of sparse counts depends on depth and sparsity in the same way for the
training and held-out counts, and the held-out kNN graph is mostly noise at 10% of the molecules,
so these versions rewarded keeping the noise. The count-space version with the noise correction
does not have this bias. Across 28 crops (14 datasets, with and without spillover), it orders the
controls correctly on every crop: shuffled about 0, no denoising in between, held-out counts above 1.

## Caveats

- **Positive controls.** The noise correction assumes that the prediction is independent of the
  held-out counts. `perfect_denoising` and `observed_counts` contain the held-out molecules and
  reproduce their noise, so they can exceed 1 (clipped). The unclipped value is in the component log.
- **Large-scale structure dominates.** The sum over all pairs is dominated by the main axes of
  variation (cell types, tissue regions). On deep data with strong structure (the Stereo-seq mouse embryo
  and SpaMosaic tonsil crops), no denoising already scores close to 1 and the metric separates methods less.
- **Very sparse data.** On Slide-seqV2 the held-out geometry is mostly noise, so $r$ is small for
  every method (0.1 to 0.3) and its estimate is noisier.
- **Gene scaling.** Each matrix is scaled by its own gene means, so a gene-wise scale error in the
  prediction changes how much that gene contributes, but is not itself penalised (MCV does that).
  Predictions with extreme values in a few genes (e.g. Sanity on some crops) score low, since those
  genes dominate the inner products.
- **Poisson noise.** The correction assumes Poisson noise of the held-out counts given the true
  profiles, as the other metrics do.

## References

- Batson, Royer and Webber (2019). Molecular cross-validation for single-cell RNA-seq. bioRxiv,
  [doi:10.1101/786269](https://doi.org/10.1101/786269).
- Kornblith, Norouzi, Lee and Hinton (2019). Similarity of neural network representations
  revisited. ICML, [arXiv:1905.00414](https://arxiv.org/abs/1905.00414).
