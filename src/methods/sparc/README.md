# spARC

Spatial affinity-graph recovery of counts. spARC is a MAGIC-style diffusion filter for spatial
data. It shares expression between observations that are neighbours in the tissue and alike in
expression, and then between observations that are alike in expression.

## How it works

1. Each observation's training counts $c_{ij}$ are normalised to the median library size
   $m = \operatorname{median}_i L_i$, with $L_i = \sum_j c_{ij}$, and log-transformed, as in
   spARC's tutorial (scanpy's `normalize_total` and `log1p`):

   $$x_{ij} = \log\left(1 + m \frac{c_{ij}}{L_i}\right)$$

2. Expression graph. The data is reduced to 50 principal components, and an adaptive kernel is
   built on the $k_e = 15$ nearest neighbours (graphtools, as in MAGIC). With $\sigma_i$ the distance
   of observation $i$ to its $k_e$-th neighbour and decay $a = 40$,

   $$K^{e}_{ij} = \frac{1}{2}\left[\exp\left(-\left(\frac{d_{ij}}{\sigma_i}\right)^{a}\right) + \exp\left(-\left(\frac{d_{ij}}{\sigma_j}\right)^{a}\right)\right],$$

   normalised by row into a Markov matrix $P_e$.
3. Spatial graph. Observation $j$ is linked to $i$ if it is among the $k_s = 15$ nearest
   neighbours of $i$ in the tissue **and** among the $3 k_s$ nearest neighbours of $i$ in
   expression (principal component) space. The links are counted in both directions,

   $$A_{ij} = \mathbb{1}\left[j \in N^{s}_{k_s}(i) \cap N^{e}_{3k_s}(i)\right] + \mathbb{1}\left[i \in N^{s}_{k_s}(j) \cap N^{e}_{3k_s}(j)\right],$$

   and $A$ is normalised by row into a Markov matrix $P_s$. So spatial smoothing only crosses
   between neighbours that look alike.
4. Diffusion. The data is diffused $t_s = 1$ time over the spatial graph and $t_e = 3$ times over
   the expression graph:

   $$\hat X = P_e^{\,t_e}\, P_s^{\,t_s}\, X .$$

5. Negative values are set to 0, the transform is undone, and the result is multiplied by each
   observation's own library size (as the [`magic`](../magic/README.md) component does):

   $$\hat c_{ij} = \frac{L_i}{m}\left( e^{\hat x_{ij}} - 1 \right).$$

## Parameters in this benchmark

- All parameters are spARC's defaults: `expression_knn: 15`, `spatial_knn: 15`,
  `expression_n_pca: 50`, `expression_decay: 40`, `spatial_decay: 40`, `expression_t: 3`,
  `spatial_t: 1`. They are not tuned.
- The normalisation (median library size, log1p, all genes) is the one of spARC's tutorial.
- On tiny datasets the numbers of neighbours and of principal components are lowered so that
  they stay below the number of observations; this does not happen on the test datasets
  (500 observations).
- The first two columns of `obsm['spatial']` are the spatial coordinates.
- The seed is fixed (`random_state=0`).

## Caveats

- spARC builds dense observation x observation matrices (the spatial adjacency and the powered
  diffusion operators, with `numpy.linalg.matrix_power`). Memory grows with $n^2$ (about 8 GB per
  matrix at 30,000 observations, several matrices at once) and time with $n^3$, so it does not scale
  to datasets with hundreds of thousands of cells. On the test datasets (500 observations) it
  takes 10 to 20 seconds and less than 1 GB of memory.
- The averaging happens on the log scale, so after the transform is undone the denoised library
  sizes are smaller than the training ones: 70 to 85% of them on the test datasets (Visium mouse
  brain 85%, Xenium kidney 76%, MERFISH mouse brain 68%, Slide-seqV2 72%, Stereo-seq 76%). The
  `magic` component rescales the same way, but averages log proportions, which are close to linear.
- An observation with no spatial neighbour that is also an expression neighbour has an empty row
  in the spatial graph; spARC then returns 0 for it.
- Like MAGIC, the diffusion pulls observations towards their neighbourhood average and can blur
  real differences between nearby cells of different types (the expression filter on the spatial
  graph is meant to limit this).
- spARC's pinned dependencies (graphtools 1.5.2, phate, joblib 1.2.0) do not install on the
  image's Python; spARC is installed without them and uses the current graphtools. phate is not
  needed for denoising.
- Runs on the CPU.

## Reference

Kuchroo, M., et al. spARC recovers human glioma spatial signaling networks with graph filtering.
*bioRxiv* (2022). [doi:10.1101/2022.08.24.505139](https://doi.org/10.1101/2022.08.24.505139)

- Code: [KrishnaswamyLab/spARC](https://github.com/KrishnaswamyLab/spARC) (Python package
  `SPARC`, commit `1777750`).
- Related components: [`magic`](../magic/README.md) (the expression diffusion alone),
  [`spatial_knn_smoothing`](../spatial_knn_smoothing/README.md) (spatial averaging alone).
