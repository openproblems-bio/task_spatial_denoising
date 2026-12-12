# STAGATE

Spatially resolved Transcriptomics with an Adaptive Graph Attention auto-Encoder. STAGATE trains
an autoencoder whose encoder is a graph attention network over the spatial neighbour graph. Its
reconstruction of the expression is used as the denoised value.

## How it works

1. Cells or spots without training counts, and genes without any, are set aside (left at 0).
2. The training counts are normalised to 10,000 per observation and log-transformed (log CP10k).
   All genes are used by default. STAGATE's tutorials use 3,000 highly variable genes; here every
   gene is denoised.
3. The spatial graph links each observation to its 6 nearest neighbours (`Cal_Spatial_Net`,
   `model="KNN"`).
4. The encoder has two graph attention layers (512 and 30 units). In the first, observation $i$
   combines itself and its neighbours, $n \in N(i)$, with attention weights

   $$h_i = \sigma\left(\sum_{n \in N(i)} a_{in} W x_n\right), \qquad \sum_{n \in N(i)} a_{in} = 1 ,$$

   learned so that neighbours with a different profile get less weight. The decoder mirrors the
   encoder with tied weights and the same attention, and gives the reconstruction $\hat x_i$.
5. The model minimises the squared error between $x_i$ and $\hat x_i$, with STAGATE_pyG's defaults
   (Adam, learning rate 0.001, weight decay 0.0001, gradient clipping 5) for 1,000 epochs. The
   seed is 0. It runs on a GPU if there is one, and on the CPU otherwise.
6. The reconstruction (`STAGATE_ReX`) is clipped at 0 and transformed back from log CP10k. Each
   observation's profile is then scaled to its own training library size $L_i$:

   $$\hat c_{ij} = L_i \ \frac{e^{\hat x_{ij}} - 1}{\sum_{j'} \left(e^{\hat x_{ij'}} - 1\right)} .$$

## Parameters in this benchmark

| Parameter | Value | Why |
|---|---|---|
| `k_neighbors` | 6 | the first ring of a hexagonal Visium grid; STAGATE itself defaults to a radius, which would depend on the units of each dataset |
| `n_top_genes` | not set (all genes) | every gene is denoised. If set, STAGATE trains on that many highly variable genes (Seurat v3 flavour) and the other genes keep their training counts |
| `n_epochs` | 1,000 | STAGATE default |

There is one variant (`stagate`), and it is not listed in `scripts/run_benchmark/ci_paramsets.yaml`.
The component tests use 100 epochs (`test_arguments`), because they run without a GPU.

## Caveats

- The output keeps each observation's library size, so STAGATE changes the mix of genes, not the
  total.
- STAGATE was built to find spatial domains, not to denoise. The reconstruction borrows from
  neighbours, which can blur real differences between neighbouring cells (see
  `spatial_contrast_pearson`).
- The reconstruction is fitted in log space with a squared error, so it is not a count model.
- On whole-transcriptome data with all genes the first layer is large (genes $\times$ 512), so
  memory and run time grow with the number of genes.
- It uses the cell or spot coordinates only, not molecule positions.

## Reference

Dong, K., Zhang, S. Deciphering spatial domains from spatially resolved transcriptomics with an
adaptive graph attention auto-encoder. *Nature Communications* 13, 1739 (2022).
[doi:10.1038/s41467-022-29439-6](https://doi.org/10.1038/s41467-022-29439-6)

- Code: [QIFEIDKN/STAGATE_pyG](https://github.com/QIFEIDKN/STAGATE_pyG) (PyTorch Geometric
  version, commit `ae1158c`), [documentation](https://stagate.readthedocs.io). The import of
  `torch_sparse` is patched out, as sparse adjacency inputs are not used.
- [Spatial kNN smoothing](../spatial_knn_smoothing/README.md) is the plain average over the same
  kind of neighbourhood, without learned weights.
