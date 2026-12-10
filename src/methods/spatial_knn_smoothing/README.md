# Spatial kNN smoothing

A simple spatial baseline. Each cell or spot is replaced by the average profile of itself and its
nearest neighbours in physical space, scaled to its own library size. It shows how far plain
spatial averaging gets, without any model.

## How it works

1. Each observation's training counts are divided by its library size $L_i = \sum_j c_{ij}$,
   giving a profile $p_{ij} = c_{ij} / L_i$ (observations without counts keep a profile of 0).
2. The neighbourhood $N_k(i)$ is the observation itself and its $k - 1$ nearest neighbours by
   Euclidean distance in `obsm['spatial']` (scikit-learn `NearestNeighbors`).
3. The profiles are averaged over the neighbourhood and scaled back to the observation's own
   library size:

   $$\hat c_{ij} = L_i \ \frac{1}{k} \sum_{n \in N_k(i)} p_{nj} .$$

Averaging profiles, not counts, keeps each observation's depth. Cell sizes vary a lot in imaging
data, and an earlier version that averaged raw counts gave each cell its neighbours' depth.

## Parameters in this benchmark

The variants in `config.vsh.yaml` and in `scripts/run_benchmark/ci_paramsets.yaml` are the same:

| Variant | `k` | Why |
|---|---|---|
| `spatial_knn_smoothing_k5` | 5 | light smoothing |
| `spatial_knn_smoothing_k10` | 10 | the default |
| `spatial_knn_smoothing_k15` | 15 | the same neighbourhood size as the ranked `mcv_knn15_poisson_rel` metric |

`k` counts the observation itself. All genes are used. The method is deterministic.

## Caveats

- Smoothing mixes cell types at their boundaries. This is what
  [cell-type-aware spatial smoothing](../celltype_spatial_smoothing/README.md) avoids, and what
  `spatial_contrast_pearson` and the marker metrics penalise.
- The neighbourhood is a number of observations, not a distance. On a Visium grid, $k = 10$ is the
  first ring of 6 spots and part of the second; on imaging data it is a few cell diameters.
- It adds spillover rather than removing it: every cell takes in some of its neighbours' markers.

## Reference

No paper. A baseline written for this benchmark.

- It is the spatial counterpart of [expression kNN smoothing](../expression_knn_smoothing/README.md),
  which averages over neighbours in expression space, in the spirit of kNN smoothing (Wagner, F.,
  Yan, Y., Yanai, I. K-nearest neighbor smoothing for high-throughput single-cell RNA-Seq data.
  *bioRxiv* (2017), [doi:10.1101/217737](https://doi.org/10.1101/217737)).
- The neighbourhoods are the "meta-spots" of the `mcv_spatial_knn` metric (`spatial_knn_graph`
  in `src/utils/spatial_mcv.py`).
- `config.vsh.yaml` cites molecular cross-validation (Batson, J., Royer, L., Webber, J. Molecular
  Cross-Validation for Single-Cell RNA-seq. *bioRxiv* (2019),
  [doi:10.1101/786269](https://doi.org/10.1101/786269)), the evaluation the benchmark uses, not a
  source of the method.
- [STAGATE](../stagate/README.md) learns weights over a similar spatial neighbourhood.
