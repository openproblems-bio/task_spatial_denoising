# DCA

Deep count autoencoder. DCA fits an autoencoder whose output layer gives the parameters of a
negative binomial distribution for every gene in every cell. The fitted mean is the denoised
expression. It does not use the spatial coordinates.

## How it works

1. Observations and genes without training counts are left at 0. The rest is passed as a sparse
   matrix to DCA, which runs in a separate Python 3.8 environment (`dca_run.py`).
2. Input. DCA computes size factors $s_i = L_i / \operatorname{median}(L)$ from the library
   sizes, divides the counts by them, takes $\log(1 + x)$ and scales each gene to mean 0 and
   variance 1.
3. Network. An encoder and decoder with hidden layers of 64, 32 and 64 units (batch norm, ReLU)
   map the input to a mean $\mu_{ij}$ and a dispersion $\theta_{ij}$ for each gene. The mean is
   multiplied by the size factor, so it is on the scale of each observation's counts.
4. Loss. The network minimises the negative log likelihood of the raw counts under

   $$\text{NB}(c \mid \mu, \theta) = \frac{\Gamma(c + \theta)}{\Gamma(\theta) \Gamma(c + 1)} \left(\frac{\theta}{\theta + \mu}\right)^{\theta} \left(\frac{\mu}{\theta + \mu}\right)^{c} .$$

   With `nb-conddisp` (the default here) the dispersion depends on the cell. With the `zinb`
   types a dropout probability is added, as in the zero-inflated model of the paper.
5. Training uses RMSprop with batches of 32 and holds out a tenth of the observations for
   validation. The learning rate drops after 10 epochs without improvement, and training stops
   after 15, or at `epochs`.
6. In `denoise` mode DCA returns the fitted mean $\hat c_{ij} = s_i \mu_{ij}$.

## Parameters in this benchmark

| Variant | Parameters | Why |
|---|---|---|
| `dca` | `ae_type: nb-conddisp`, `hidden_size: [64, 32, 64]`, `epochs: 300` | The defaults of DCA's Python API |

- DCA is not listed in `scripts/run_benchmark/ci_paramsets.yaml`, so it runs with the config
  defaults.
- The seed is fixed (`random_state=0`). TensorFlow on several threads is not fully deterministic,
  so repeated runs can differ slightly.
- All genes are used.

## Caveats

- Not spatial. Each observation is denoised from the expression of all observations.
- Runs on the CPU only (TensorFlow 2.4; the image installs only `tensorflow`, because `dca` depends on it and a second `tensorflow-cpu` install overwrites its files and breaks the import), with as many threads as the job has cores. It takes
  about one to four minutes on crops of 1,500 cells.
- DCA needs TensorFlow 2.4, which runs on Python 3.8 only. The image therefore pins old versions
  of DCA's dependencies (`dca==0.3.4`, `scanpy==1.7.2`, `anndata==0.7.8` and others) in an
  environment of its own; the component's main script runs on the base image.
- The paper's main model is zero-inflated (ZINB). This benchmark uses the
  negative binomial, the default of the Python API. The zero-inflated types can be set with
  `ae_type` but are not run.
- Small datasets give few batches per epoch and a small validation set, so early stopping is noisy.

## Reference

Eraslan, G., Simon, L. M., Mircea, M., Mueller, N. S., Theis, F. J. Single-cell RNA-seq denoising
using a deep count autoencoder. *Nature Communications* 10, 390 (2019).
[doi:10.1038/s41467-018-07931-2](https://doi.org/10.1038/s41467-018-07931-2)

- Code: [theislab/dca](https://github.com/theislab/dca) (Python, PyPI `dca` 0.3.4).
- Related components: [`scvi`](../scvi/README.md) is also a neural network with a count likelihood,
  but returns the posterior mean of a variational model.
