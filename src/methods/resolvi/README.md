# resolVI

resolVI is a spatial variational model for imaging data with a cell segmentation. It treats the
counts of a cell as a mix of the cell's own expression, molecules from its spatial neighbours
(as with segmentation errors) and background. The denoised value is the cell's own (corrected)
expression.

## How it works

1. Cells or spots without training counts, and genes without any, are set aside (left at 0).
2. Only the 2,000 genes with the most training counts are modelled (`max_genes`). The other genes
   keep their training counts.
3. The coordinates (`obsm['spatial']`, x and y) are passed as `obsm['X_spatial']`, where resolVI
   finds the nearest spatial neighbours of each observation.
4. In simplified form, the expected count of gene $j$ in cell $i$ is a sum of three sources:

   $$\mathbb{E}\left[c_{ij}\right] \propto \alpha_i \rho_{ij} + \beta_i \sum_{n \in N(i)} w_{in} \rho_{nj} + \gamma_i b_j ,$$

   where $\rho_i$ is the cell's own normalised expression (decoded from a latent vector $z_i$),
   $N(i)$ are its spatial neighbours with weights $w_{in}$, $b_j$ is the background profile, and
   $\alpha_i, \beta_i, \gamma_i$ are the shares of the three sources. The paper gives the full
   model.
5. The model is fitted with variational inference for 100 epochs, unsupervised (the task gives no
   cell type labels). Observations with many molecules are downsampled during training
   (`downsample_counts`). The seed is fixed (`scvi.settings.seed = 0`).
6. The corrected expression $\hat\rho_i$ (`get_normalized_expression`, library size 1) is averaged
   over 20 posterior samples, renormalised to sum to 1 over the modelled genes, and multiplied
   by the observation's training count over those genes:

   $$\hat c_{ij} = \hat\rho_{ij} \sum_{j' \in G} c_{ij'}, \qquad j \in G ,$$

   where $G$ is the set of modelled genes.

## Parameters in this benchmark

| Parameter | Value | Why |
|---|---|---|
| `n_hidden`, `n_latent` | 32, 10 | resolVI defaults |
| `downsample_counts` | `true` | resolVI default |
| `max_genes` | 2,000 | resolVI is built for imaging panels and runs out of memory on whole-transcriptome data |
| `max_epochs` | 100 | |
| `n_samples` | 20 | posterior samples averaged for the output |

There is one variant (`resolvi`), and it is not listed in `scripts/run_benchmark/ci_paramsets.yaml`.
The component tests use 10 epochs and 5 samples (`test_arguments`), to fit in the time limit of
GitHub Actions.

## Caveats

- Gene cap: on datasets with more than 2,000 genes, the remaining genes keep their training
  counts. That covers every gene of most imaging panels, but not of Xenium Prime 5K or of
  sequencing-based data.
- The total count of each observation over the modelled genes is kept. resolVI changes the mix of
  genes in a cell, but not the total: lowering a neighbour's markers raises the other genes in
  proportion. So it removes spillover from the composition, not from the amount.
- It is designed for segmented imaging data. On spot-based data (Visium, Stereo-seq bins) the
  neighbours are spots, and "molecules from a neighbour" has a different meaning. It runs, but
  the model's assumptions do not hold well.
- It does not use molecule positions, only the cell or spot coordinates.
- It runs on a GPU when there is one (`gpu` label).
- Molecular cross-validation cannot see spillover that is in both halves of the split, so it can
  score resolVI below methods that keep it (see the main [README](../../../README.md#open-questions)).

## Reference

Ergen, C., Yosef, N. ResolVI: addressing noise and bias in spatial transcriptomics. *Nature
Methods* 23 (2026). [doi:10.1038/s41592-026-03212-9](https://doi.org/10.1038/s41592-026-03212-9).
Preprint: bioRxiv (2025),
[doi:10.1101/2025.01.20.634005](https://doi.org/10.1101/2025.01.20.634005).

- Code: [scverse/scvi-tools](https://github.com/scverse/scvi-tools) (`scvi.external.RESOLVI`,
  `scvi-tools>=1.3.0` from PyPI),
  [documentation](https://docs.scvi-tools.org/en/latest/user_guide/models/resolvi.html). From
  scvi-tools 1.5 the model is maintained in scVIVA-tools.
- [scVI](../scvi/README.md) is the non-spatial model it builds on.
- [DenoIST](../denoist/README.md) also targets contamination from neighbouring cells, but removes
  counts instead of redistributing them.
- The `marker_leakage` metric is inspired by the double-positive analyses of the resolVI paper.
