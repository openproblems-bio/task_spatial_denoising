# spaVAE

Spatial dependency-aware variational autoencoder. spaVAE fits a variational autoencoder to the raw
counts, with a negative binomial likelihood, as scVI does. The difference is the prior: part of
the latent space has a Gaussian process prior over the spatial coordinates, so nearby
observations get similar values there. The denoised value is the decoder's mean, averaged over
samples from the posterior.

## How it works

1. Cells or spots without training counts, and genes without any, are set aside (left at 0).
2. Preprocessing is spaVAE's own (`normalize` in `preprocess.py`, the same as DCA's). Each
   observation gets a size factor $s_i = L_i / \operatorname{median}(L)$, where $L_i$ is its
   training library size. The encoder's input is the counts normalised to the median library
   size, log-transformed ($\log(1 + x)$) and scaled to mean 0 and variance 1 for each gene. All
   genes are used.
3. Coordinates. The x and y coordinates (`obsm['spatial']`) are scaled to $[0, 20]$ on each axis,
   as in spaVAE's `run_spaVAE.py`. The Gaussian process uses a fixed grid of $7 \times 7 = 49$
   inducing points over that square (`inducing_point_steps` = 6).
4. Model. The latent vector of observation $i$ is $z_i = (g_i, n_i)$, with $g_i$ of dimension 2
   and $n_i$ of dimension 8.
   - Each of the 2 spatial dimensions has a Gaussian process prior over the coordinates $x_i$,
     with a Cauchy kernel whose scale $\lambda$ starts at 20 and is learned:

     $$g_l \sim \mathcal{GP}(0, k), \qquad k(x, x') = \left(1 + \frac{\lVert x - x' \rVert^2}{\lambda}\right)^{-1} .$$

   - The other 8 dimensions have a standard normal prior, $n_i \sim \mathcal N(0, I)$.
   - The encoder (two layers of 128 and 64 units, batch norm, ELU) gives a mean and a variance for
     each of the 10 dimensions. For $n_i$ these are the posterior. For $g_i$, the encoder's means
     $\tilde\mu_{nl}$ and variances $\tilde\sigma^2_{nl}$ are treated as noisy observations of
     the Gaussian process at the locations of the observations in the batch $B$ (of size $b$).
     The posterior of $g_l$ at $x_i$ is that of a sparse Gaussian process through the inducing
     points $U$. Its mean is

     $$\mathbb E\left[g_l(x_i)\right] = \frac{N}{b} \ k_{iU} \ \Sigma_l^{-1} \sum_{n \in B} k_{Un} \frac{\tilde\mu_{nl}}{\tilde\sigma^2_{nl}}, \qquad \Sigma_l = K_{UU} + \frac{N}{b} \sum_{n \in B} \frac{k_{Un} k_{nU}}{\tilde\sigma^2_{nl}} ,$$

     where $N$ is the number of observations. So $g_i$ is a kernel-weighted average over the
     whole batch, and the batch stands in for the whole tissue.
   - The decoder (one layer of 128 units, batch norm, ELU, then an exponential) maps $z_i$ to a
     mean $\mu_i$ for every gene. The training count is modelled as

     $$c_{ij} \sim \text{NB}\left(s_i \mu_{ij}, \ \theta_j\right),$$

     with a learned dispersion $\theta_j$ per gene. Unlike scVI's, the decoder's output is not
     normalised to sum to 1.
5. Training. The loss of a batch is the negative log likelihood of the counts plus $\beta$ times
   the KL divergence of the posterior from the two priors:

   $$\mathcal L = -\sum_{i \in B} \sum_j \log \text{NB}\left(c_{ij} \mid s_i \mu_{ij}, \theta_j\right) \ + \ \beta \left(\mathrm{KL}_{\mathcal{GP}} + \mathrm{KL}_{\mathcal N}\right) .$$

   After every batch a PID controller adjusts $\beta$ (between 4 and 25, starting at 10), so that
   the KL divergence per observation approaches 0.025 per latent dimension. The model is trained
   with spaVAE's defaults: AdamW (learning rate 0.001, weight decay $10^{-6}$), batches of 128
   observations (256 above 1,024 observations, 512 above 2,048), and a random 5% of the
   observations held back for validation. Training stops after 200 epochs without
   improvement of the validation loss, and the best weights are reloaded; otherwise it stops at
   5,000 epochs with the last weights. Everything runs in double precision, on a GPU if there is
   one and on the CPU otherwise. The seed is 0.
6. Output. The decoder's mean is averaged over 25 samples from the posterior of $z_i$ and
   multiplied by the size factor, which gives the expected training count:

   $$\hat c_{ij} = s_i \ \frac{1}{S} \sum_{s=1}^{S} \mu_j\left(z_i^{(s)}\right), \qquad S = 25 .$$

   As in training, the posterior of $g$ is computed batch by batch, in batches of observations
   drawn at random (with the seed), not in the order of the dataset (see Caveats). The held-out
   5% get values like every other observation.

## Parameters in this benchmark

| Parameter | Value | Why |
|---|---|---|
| `gp_dim`, `normal_dim` | 2, 8 | spaVAE defaults |
| `inducing_point_steps` | 6 (49 inducing points) | spaVAE has no default; 6 is the value in its README for a Visium section (DLPFC 151673) |
| `maxiter`, `patience` | 5,000, 200 | spaVAE defaults |
| `n_samples` | 25 | posterior samples averaged for the output, as in `run_spaVAE.py` |
| `seed` | 0 | |

All other settings are spaVAE's defaults, as listed in steps 4 and 5 (no input noise, no dropout,
fixed inducing points, a learned kernel scale). spaVAE can select genes first (`select_genes`, off
by default); here every gene is denoised.

There is one variant (`spavae`), and it is not listed in `scripts/run_benchmark/ci_paramsets.yaml`.
The component tests use 100 epochs (`test_arguments`), because they run without a GPU. On a CPU it
takes one to four minutes per test dataset.

## Caveats

- The output does not keep each observation's library size. The decoder's mean is not normalised,
  so spaVAE can change an observation's total as well as its mix of genes.
- spaVAE's `run_spaVAE.py` returns the decoder's mean without the size factor, on the scale of a
  median observation. The multiplication by $s_i$ (step 6) is added here, so that the output is on
  the scale of the training counts.
- The posterior of $g_i$ depends on which observations share its batch, and the batch is treated
  as if it were the whole tissue (the factor $N / b$). spaVAE's own script denoises in batches in
  the order of the dataset. If that order is spatial, each batch covers one region, unlike in
  training, so the batches are drawn at random here. The output therefore depends on the seed and
  on the batch size, except when the dataset fits in one batch.
- The coordinates are scaled on each axis separately. On a crop that is not square, distances
  along the shorter side are stretched, and the kernel's scale is relative to the crop, not in
  microns.
- The spatial part is smooth: 2 of the 10 latent dimensions, through a $7 \times 7$ grid of
  inducing points over the crop. It pulls neighbours towards each other, which can blur real
  differences between neighbouring cells (see `spatial_contrast_pearson`). Differences at a finer
  scale have to come from the 8 non-spatial dimensions.
- spaVAE is not a package. The image downloads a fixed commit of its source, and patches `np.Inf`
  to `np.inf` for NumPy 2.
- It runs on a GPU when there is one (`gpu` label), and on the CPU otherwise. Results on the two
  devices are not bit-identical.
- It uses the cell or spot coordinates only, not molecule positions.

## Reference

Tian, T., Zhang, J., Lin, X., Wei, Z., Hakonarson, H. Dependency-aware deep generative models for
multitasking analysis of spatial omics data. *Nature Methods* 21, 1501-1513 (2024).
[doi:10.1038/s41592-024-02257-y](https://doi.org/10.1038/s41592-024-02257-y)

- Code: [ttgump/spaVAE](https://github.com/ttgump/spaVAE) (commit `3673cad`; Apache-2.0; not on
  PyPI), [documentation](https://github.com/ttgump/spaVAE/wiki).
- [scVI](../scvi/README.md) is the same kind of model without the spatial prior. It also keeps
  each observation's library size.
- [DCA](../dca/README.md) uses the same preprocessing and a negative binomial output, without a
  variational posterior.
