# Cell-type-aware spatial smoothing

A spatial baseline like [spatial kNN smoothing](../spatial_knn_smoothing/README.md), but each
cell or spot is averaged only with nearby observations of its own cluster. The aim is to smooth
without mixing cell types at their boundaries. It tests whether smoothing within a type helps
beyond plain spatial smoothing.

## How it works

1. Each observation's training counts are divided by its library size $L_i = \sum_j c_{ij}$,
   giving a profile $p_{ij} = c_{ij} / L_i$.
2. Clusters. The profiles are log-transformed as $\log(1 + 10^4 \ p_{ij})$ (log CP10k) and
   reduced to 30 components with a truncated SVD. k-means (8 clusters, 4 starts, seed 0) on these
   components gives a cluster $t(i)$ for each observation. The method sees no cell type labels.
3. Neighbourhood. Among the 30 nearest spatial neighbours of $i$ (`n_search`, including $i$
   itself), the observation keeps itself and the first $k - 1$ others of the same cluster:

   $$N(i) = \lbrace i \rbrace \cup \left\lbrace \text{up to } k - 1 \text{ nearest } n \ne i \text{ with } t(n) = t(i) \right\rbrace .$$

4. The profiles are averaged over $N(i)$ and scaled to the observation's own library size:

   $$\hat c_{ij} = L_i \ \frac{1}{\lvert N(i) \rvert} \sum_{n \in N(i)} p_{nj} .$$

## Parameters in this benchmark

| Parameter | Value | Why |
|---|---|---|
| `k` | 10 | the same as the default of spatial kNN smoothing, so the two can be compared |
| `n_search` | 30 | how far to look for cells of the same cluster (default) |
| `n_clusters` | 8 | default; a coarse split, about the number of major types in a crop |
| `seed` | 0 | for the SVD and k-means |

There is one variant (`celltype_spatial_smoothing`), and it is not listed in
`scripts/run_benchmark/ci_paramsets.yaml`. All genes are used.

## Caveats

- An observation with no neighbour of its own cluster among the 30 nearest is left unchanged (it
  averages over itself only). So are observations without counts.
- The clusters come from noisy training counts and a fixed number of 8. Rare types can be merged
  into a larger cluster, and a large type split in two.
- The SVD is on uncentred log CP10k, not a PCA (`config.vsh.yaml` says PCA).
- On spot data each spot mixes cell types, so a cluster is a tissue domain more than a cell type.
- The `within_type_contrast_pearson` metric compares cells with nearby cells of the same type. A
  method that averages within clusters can blur exactly those differences.

## Reference

No paper. A baseline written for this benchmark.

- It extends [spatial kNN smoothing](../spatial_knn_smoothing/README.md) with a cluster filter.
  The idea of weighting neighbours by similarity is also behind [STAGATE](../stagate/README.md)'s
  attention and [resolVI](../resolvi/README.md)'s neighbour model.
- `config.vsh.yaml` cites molecular cross-validation (Batson, J., Royer, L., Webber, J. Molecular
  Cross-Validation for Single-Cell RNA-seq. *bioRxiv* (2019),
  [doi:10.1101/786269](https://doi.org/10.1101/786269)), the evaluation the benchmark uses, not a
  source of the method.
