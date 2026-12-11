# SEDR

Unsupervised spatially embedded deep representation of spatial transcriptomics. SEDR learns an
embedding of each cell or spot by combining a masked autoencoder of its expression with a
variational graph autoencoder over the spatial neighbour graph. In its imputation mode, the
decoder reconstructs every input gene from that embedding, and this reconstruction is used as the
denoised value.

## Why SEDR and not GraphST

Both are graph neural networks over the spatial neighbour graph, and both were candidates. SEDR was
chosen because:

- SEDR has a mode built for denoising (`Sedr(..., mode="imputation")`, the repository's Tutorial 2
  "Imputation"). The paper presents its gene-level reconstruction as denoised expression.
- GraphST's decoder also reconstructs the genes (`obsm["emb"]`), but only as a by-product of a
  model built for clustering. The authors do not present that output as denoising.
- Both run in minutes on 500 to 2,500 cells. SEDR's imputation network is small (64 and 16
  units) and trains for 2 × 200 epochs over a sparse graph. GraphST trains for 600 epochs over a
  dense $n \times n$ adjacency matrix.

## How it works

1. Cells or spots without training counts, and genes without any, are set aside (left at 0).
2. As in SEDR's imputation tutorial, the training counts are normalised to $10^6$ per observation
   (CP1M, no log) and each gene is scaled to mean 0 and standard deviation 1:
   $x_{ij} = (\mathrm{cpm}_{ij} - \mu_j) / \sigma_j$. All genes are used by default. The tutorial
   uses the 2,000 most variable genes; here every gene is denoised.
3. The spatial graph links each observation to its 12 nearest neighbours
   (`graph_construction(adata, 12)`, as in the tutorial). $\tilde A$ is its normalised adjacency
   matrix with self-loops.
4. The model (`SEDR_impute_module`):
   - At each pass, a random 80% of the observations get a learned mask token added to their input.
   - A two-layer encoder (64, then 16 units) gives the expression embedding $f_i$.
   - A variational graph encoder over $\tilde A$ (64, then 16 units) gives $\mu_i$ and
     $\log \sigma_i$, and $g_i = \mu_i + \sigma_i \epsilon$.
   - The embedding is $z_i = [f_i, g_i]$, and a one-layer decoder gives the reconstruction
     $\hat x_i$ of all genes.
5. The loss combines the reconstruction error, the scaled cosine error on the masked observations,
   and the graph autoencoder loss (a binary cross-entropy that pushes $z_i^\top z_n$ up for each
   neighbour $n$, with no sampled non-neighbours in the imputation mode, plus the KL term of the
   variational encoder), with SEDR's default weights:

   $$\mathcal L = 10 \ \frac{1}{NG}\sum_{i,j} (x_{ij} - \hat x_{ij})^2
   \ + \ \frac{1}{|M|}\sum_{i \in M} \left(1 - \frac{x_i^\top \hat x_i}{\lVert x_i\rVert \lVert \hat x_i\rVert}\right)^3
   \ + \ 0.1 \ \mathcal L_{\mathrm{graph}} .$$

   After 200 epochs (`train_without_dec`, Adam, learning rate 0.01, weight decay 0.01), it trains
   for 200 more epochs with a deep embedded clustering loss (KL divergence between soft cluster
   assignments of $z_i$ to 10 k-means centres and their sharpened target) in place of the masked
   loss (`train_with_dec`, as in the tutorial). The seed is 2023, as in the tutorial. It runs on a
   GPU if there is one, and on the CPU otherwise.
6. SEDR's `recon()` returns the reconstruction with each gene standardised to mean 0 and standard
   deviation 1. Here each gene gets back the mean and standard deviation of its normalised training
   counts, $\hat c'_{ij} = \max(0, \ \hat z_{ij} \sigma_j + \mu_j)$. Each observation's profile
   is then scaled to its own training library size $L_i$:

   $$\hat c_{ij} = L_i \ \frac{\hat c'_{ij}}{\sum_{j'} \hat c'_{ij'}} .$$

   An observation whose reconstruction is 0 for every gene keeps its training counts.

## Parameters in this benchmark

| Parameter | Value | Why |
|---|---|---|
| `k_neighbors` | 12 | SEDR's imputation tutorial (Visium) |
| `n_top_genes` | not set (all genes) | every gene is denoised. If set, SEDR trains on that many highly variable genes (Seurat v3 flavour on the counts, as in the tutorial, which uses 2,000) and the other genes keep their training counts |
| `use_dec` | true | the tutorial trains with the deep embedded clustering stage |
| `n_epochs` | 200 | SEDR default, for the last stage (the first stage is always SEDR's default 200) |

All other settings are SEDR's defaults (loss weights 10, 0.1, 1 and 1; learning rate 0.01; weight
decay 0.01; mask rate 0.8; 10 clusters). The tutorial also removes genes found in fewer than 50
spots; this is not done here, so that every gene gets a value.

There is one variant (`sedr`), and it is not listed in `scripts/run_benchmark/ci_paramsets.yaml`:
it takes seconds to a few minutes per dataset on a GPU. The component tests use 20 epochs without
the clustering stage (`test_arguments`), because they run without a GPU.

## Caveats

- The output keeps each observation's library size, so SEDR changes the mix of genes, not the
  total.
- SEDR was built to find spatial domains. The reconstruction borrows from neighbours, which can
  blur real differences between neighbouring cells (see `spatial_contrast_pearson`).
- The reconstruction is fitted to scaled CP1M values with a squared error, so it is not a count
  model. SEDR standardises its output, so the gene means and standard deviations are taken from
  the training data (step 6); this step is added here.
- SEDR adds the mask token to a random 80% of the observations at prediction time as well (`recon()`
  calls the same forward pass), so the output depends on the seed.
- The deep embedded clustering stage pulls the embeddings towards 10 clusters, whatever the number
  of cell types in the tissue.
- It uses the cell or spot coordinates only, not molecule positions.

## Reference

Xu, H., Fu, H., Long, Y. et al. Unsupervised spatially embedded deep representation of spatial
transcriptomics. *Genome Medicine* 16, 12 (2024).
[doi:10.1186/s13073-024-01283-x](https://doi.org/10.1186/s13073-024-01283-x)

- Code: [JinmiaoChenLab/SEDR](https://github.com/JinmiaoChenLab/SEDR) (commit `ef48360`; not on
  PyPI), [documentation](https://sedr.readthedocs.io).
- Not chosen: GraphST, Long, Y. et al. Spatially informed clustering, integration, and
  deconvolution of spatial transcriptomics with GraphST. *Nature Communications* 14, 1155 (2023).
  [doi:10.1038/s41467-023-36796-3](https://doi.org/10.1038/s41467-023-36796-3)
- [STAGATE](../stagate/README.md) is another graph autoencoder over the spatial neighbour graph.
