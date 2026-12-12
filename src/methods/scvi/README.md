# scVI

single-cell Variational Inference. scVI fits a variational autoencoder to the raw counts, with a
negative binomial likelihood. The denoised value is the decoder's expected expression, averaged
over samples from the posterior. It does not use the spatial coordinates.

## How it works

1. Cells or spots and genes without any training counts are set aside. They cannot be fitted and
   are left at 0 in the output.
2. Each observation $i$ gets a latent vector $z_i$ of dimension 10. The decoder maps it to a
   normalised expression profile $\rho_i$ (a softmax over genes, so $\sum_j \rho_{ij} = 1$). The
   training count of gene $j$ is modelled as

   $$c_{ij} \sim \text{NB}\left(L_i \rho_{ij}, \ \theta_j\right),$$

   where $L_i = \sum_j c_{ij}$ is the observed library size and $\theta_j$ is a dispersion per gene.
3. The encoder and decoder are trained by maximising the evidence lower bound (ELBO), with the
   scvi-tools defaults: 10% of the observations are held back for validation, and training stops
   early when the validation loss stops improving. The seed is fixed (`scvi.settings.seed = 0`).
4. The normalised expression is averaged over 25 samples from the posterior of $z_i$ and scaled
   back to the observation's own training library size:

   $$\hat c_{ij} = L_i \ \frac{1}{S} \sum_{s=1}^{S} \rho_j\left(z_i^{(s)}\right), \qquad S = 25 .$$

So each observation keeps its total count. scVI only changes how it is spread over the genes.

## Parameters in this benchmark

| Parameter | Value | Why |
|---|---|---|
| `n_latent` | 10 | scvi-tools default |
| `n_hidden`, `n_layers` | 128, 1 | scvi-tools defaults |
| `gene_likelihood` | `nb` | the negative binomial fits the counts without extra zeros; `zinb` and `poisson` are available |
| `max_epochs` | not set | scvi-tools picks it from the number of observations (at most 400), with early stopping |
| `n_samples` | 25 | posterior samples averaged for the output |

There is one variant (`scvi`), and it is not listed in `scripts/run_benchmark/ci_paramsets.yaml`.
All genes are used.

## Caveats

- Not spatial. Each observation is denoised from the expression of all observations.
- The output keeps each observation's library size. scVI cannot remove counts that came from a
  neighbouring cell (spillover); it can only move them between genes.
- It runs on a GPU when there is one (`gpu` label), and on the CPU otherwise (slower). Results on
  the two devices are not bit-identical.
- With a few hundred observations (the small test datasets) the model has little data to learn
  from, and the profiles are pulled towards a few cell states.

## Reference

Lopez, R., Regier, J., Cole, M. B., Jordan, M. I., Yosef, N. Deep generative modeling for
single-cell transcriptomics. *Nature Methods* 15, 1053-1058 (2018).
[doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2)

- Code: [scverse/scvi-tools](https://github.com/scverse/scvi-tools) (`scvi-tools>=1.1.0` from
  PyPI), [documentation](https://docs.scvi-tools.org/en/stable/user_guide/models/scvi.html).
- [resolVI](../resolvi/README.md) is the spatial model in the same library. It adds the molecules
  of neighbouring cells and background to the model.
- [DCA](../dca/README.md) is a related autoencoder with a negative binomial output.
