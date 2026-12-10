# Expression kNN smoothing

A simple non-spatial baseline. Each cell or spot is replaced by the average profile of itself and
its nearest neighbours in expression space, scaled to its own library size. It shows how much a
plain average over similar cells helps, without using the coordinates.

## How it works

1. The training counts are log-transformed as $\log(1 + 10^4 \ c_{ij} / L_i)$ (log CP10k), with
   library size $L_i = \sum_j c_{ij}$, and reduced with PCA to 30 components (seed 0).
2. The neighbourhood $N_k(i)$ is the observation itself and its $k - 1$ nearest neighbours by
   Euclidean distance in PCA space.
3. Each observation's profile $p_{ij} = c_{ij} / L_i$ is averaged over the neighbourhood and
   scaled back to the observation's own library size:

   $$\hat c_{ij} = L_i \ \frac{1}{k} \sum_{n \in N_k(i)} p_{nj} .$$

Averaging profiles, not counts, keeps each observation's depth. The description in
`config.vsh.yaml` says "the mean of the training counts"; the script averages the normalised
profiles, as described here.

## Parameters in this benchmark

| Parameter | Value | Why |
|---|---|---|
| `k` | 10 | default; includes the observation itself, the same as the default of [spatial kNN smoothing](../spatial_knn_smoothing/README.md) |
| `n_pcs` | 30 | default; capped at the number of observations and genes minus 1 |

There is one variant (`expression_knn_smoothing`), and it is not listed in
`scripts/run_benchmark/ci_paramsets.yaml`. All genes are used.

## Caveats

- Not spatial. Neighbours can come from anywhere in the section.
- The neighbours are found once, from the noisy training counts. Unlike the method of Wagner et
  al., there is no iteration (the published kNN smoothing grows $k$ in steps and recomputes the
  neighbours on smoothed data).
- With sparse counts (Stereo-seq bins, small panels) the PCA is noisy, and the neighbours can be
  partly random. Averaging then pulls cells towards the mean of the dataset.
- Rare cell states with fewer than $k$ members are averaged with other states.
- Observations without counts stay at 0.

## Reference

No paper. A baseline written for this benchmark, in the spirit of kNN smoothing:

Wagner, F., Yan, Y., Yanai, I. K-nearest neighbor smoothing for high-throughput single-cell
RNA-Seq data. *bioRxiv* (2017). [doi:10.1101/217737](https://doi.org/10.1101/217737)

- Code of the original: [yanailab/knn-smoothing](https://github.com/yanailab/knn-smoothing).
  This baseline does not use it.
- `config.vsh.yaml` cites molecular cross-validation (Batson, J., Royer, L., Webber, J. Molecular
  Cross-Validation for Single-Cell RNA-seq. *bioRxiv* (2019),
  [doi:10.1101/786269](https://doi.org/10.1101/786269)), the evaluation the benchmark uses, not a
  source of the method.
- [MAGIC](../magic/README.md) also smooths over a graph in expression space, with diffusion
  instead of a single average.
- [Spatial kNN smoothing](../spatial_knn_smoothing/README.md) is the same average over spatial
  neighbours.
