# Spatial contrast within cell types

Whether a method keeps the real differences between nearby cells of the same type. Much of the
signal of [`spatial_contrast`](../spatial_contrast/README.md) is the difference between cell types,
which most methods keep. Here each cell is compared only with nearby cells of its own type. The
metric measures variation within a type across neighbourhoods (niches, gradients). That is where
over-smoothing is hardest to see.

## How it is computed

It is computed as [`spatial_contrast`](../spatial_contrast/README.md), with another neighbour
graph.

1. For each observation $i$, its neighbours $N_i$ are the first 10 observations of its own cell
   type among its 30 nearest spatial neighbours. $N_i$ can have fewer than 10 members, or none.
   Observations with no such neighbour are not scored. The weights are $w_{in} = 1 / \lvert N_i \rvert$
   for $n \in N_i$.
2. Local contrast, noise variance and gene weights are as in `spatial_contrast`, over the scored
   observations $S$ only:

   $$c_{ij}(x) = x_{ij} - \sum_{n \in N_i} w_{in} x_{nj}, \qquad v_{ij} = y_{ij} + \sum_{n \in N_i} w_{in}^2 y_{nj}, \qquad \omega_j = \frac{1}{\bar y_j}$$

   with $\bar y_j$ the mean held-out count of gene $j$ over $S$. Genes with $\bar y_j = 0$ are
   dropped.
3. `within_type_contrast_mse_rel` (higher is better, at most 1):
   $1 - E(\hat y) / E(b)$, with the noise-corrected error

   $$E(x) = \frac{1}{\lvert S \rvert G} \sum_{i \in S} \sum_j \omega_j \left( \left( c_{ij}(x) - c_{ij}(y) \right)^2 - v_{ij} \right)$$

   for the rescaled prediction $\hat y$ and the rescaled training counts $b$ (no denoising),
   with $G$ the number of genes kept.
4. `within_type_contrast_pearson` (higher is better, between -1 and 1): the noise-corrected
   correlation of `spatial_contrast` between $\sqrt{\omega_j} c_{ij}(\hat y)$ and
   $\sqrt{\omega_j} c_{ij}(y)$ over $S$.
5. The scores are clipped to their range, because the noise correction overshoots for the
   controls that contain the held-out molecules.

**On the leaderboard** (`scripts/run_benchmark/score_boards.py`), "Within-type contrast" uses the
same graph, but on profiles normalised to the same depth per cell, and the calibration slope
described for `spatial_contrast`: $\beta = \sum P T / \sum P^2$ over the scored observations, with
$P$ and $T$ the predicted and held-out within-type contrast. The distance is $\lvert \log \beta \rvert$
(capped at $\log 1000$), scaled per dataset with the controls (shuffled 0, no denoising 0.5,
$\beta = 1$ 1). On the STpuppeteer simulations it ranks methods like the slope against the true
expression with a mean Spearman of 0.80, where the earlier noise-corrected correlation did so at
0.36 (docs/contrast_metrics.md). `--contrast correlation` gives the earlier metric.

## Parameters in this benchmark

- Up to 10 same-type neighbours among the 30 nearest observations (fixed in the script). A wider
  search finds more same-type neighbours for rare types, but they are further away.
- Cell types are `obs['cell_type']` of the solution, set by `process_dataset`: the dataset's
  labels (`--obs_cell_type`) if every observation has one, otherwise 8 k-means clusters
  (`--n_cell_type_clusters`) of the observed counts (training plus held-out), on 30 components of
  a truncated SVD of log counts per 10,000. `uns['cell_type_source']` says which. Methods never see them.

## Caveats

- Cells of a rare type, or isolated cells, often have no same-type neighbour among the 30
  nearest. They are not scored, and the number of scored cells is printed in the log.
- With clusters instead of labels, a "type" can be a spatial domain or a mix of types. The metric
  then measures variation within a cluster.
- On spot data (Visium, Slide-seq beads, Stereo-seq bins), a spot holds several cells. Labels or
  clusters of spots describe their mix, so "within type" is only approximate.
- The correlation does not see the size of the contrast. A method that shrinks it keeps its
  correlation. `within_type_contrast_mse_rel` penalises that, but is not on the leaderboard.
- The contrast within a type is small next to the noise of the held-out counts. The noise
  correction makes the estimate unbiased, but it stays noisy on small crops.
- The noise correction assumes Poisson counts and a prediction independent of the held-out counts.

## Reference

The split and the use of held-out molecules as an independent target follow molecular
cross-validation: Batson, J., Royer, L., Webber, J. Molecular cross-validation for single-cell
RNA-seq. *bioRxiv* (2019). [doi:10.1101/786269](https://doi.org/10.1101/786269).

The within-type contrast is specific to this benchmark.
