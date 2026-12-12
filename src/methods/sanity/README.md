# Sanity

Sanity (SAmpling-Noise-corrected Inference of Transcription activitY) infers the expression of
each gene in each cell with a Bayesian model that separates real variation between cells from
Poisson sampling noise. It does not use the spatial coordinates.

## How it works

1. Observations and genes without training counts are left at 0. The rest is written as a
   genes by observations Matrix Market file and passed to the Sanity binary.
2. Model. The count of gene $g$ in observation $i$ with library size $L_i$ is Poisson, and the log
   of the gene's share of the observation's mRNA (the log transcription quotient, LTQ) varies
   around a gene mean:

   $$c_{gi} \sim \text{Poisson}\left(L_i e^{x_{gi}}\right), \qquad x_{gi} \sim \mathcal{N}(\mu_g, v_g).$$

3. Sanity integrates over $\mu_g$ and infers $v_g$ for every gene (by default the maximum a
   posteriori value, `-v_m MAP`). Genes whose counts are explained by sampling noise alone get a
   small $v_g$, and their values are pulled towards the gene mean.
4. For every gene in every observation, Sanity returns the posterior mean $m_{gi}$ and standard
   deviation $s_{gi}$ of $x_{gi}$, which is close to normal.
5. Back to counts. The denoised value is the share $\exp(m_{gi})$, renormalised so that each
   observation's shares sum to 1, times the observation's training library size $L_i$:

   $$\hat c_{gi} = L_i \frac{\exp(m_{gi})}{\sum_{g'} \exp(m_{g'i})}.$$

## Parameters in this benchmark

| Variant | Parameters | Why |
|---|---|---|
| `sanity` | `variance_method: MAP` | Sanity's default |

- Sanity is not listed in `scripts/run_benchmark/ci_paramsets.yaml`, so it runs with the config
  default. The other ways of handling $v_g$ (`EAP`, `MLE`, and `MARG`, which averages over it) are
  available but not run.
- Sanity 3.0.0 is built from source for generic x86-64, as its Makefile uses `-march=native`,
  which can fail on other machines.
- It runs with as many threads as the job has cores.
- All genes are used. The model has no random steps.

## Caveats

- Not spatial. Each gene is denoised from its own counts across all observations; other genes and
  neighbours are not used.
- The share is $\exp(m_{gi})$, the median of the log-normal posterior, not its mean
  $\exp(m_{gi} + s_{gi}^2/2)$. Until 12 December the wrapper used the mean. The factor
  $\exp(s_{gi}^2/2)$ inflates genes with uncertain estimates, and those are most genes on sparse
  whole-transcriptome data: on the Atera WTA crop (about 1,200 counts per cell over 16,828 genes)
  each cell's shares summed to about 34, rarely detected genes got larger shares than common ones,
  and Sanity scored 0.13. The renormalisation keeps each observation's total at its library size.
- The wrapper checks that Sanity returns every gene and observation it was given, and fails
  otherwise.
- Run time is about two minutes on a typical crop of 1,500 cells and about ten minutes on the
  slowest.

## Reference

Breda, J., Zavolan, M., van Nimwegen, E. Bayesian inference of gene expression states from
single-cell RNA-seq data. *Nature Biotechnology* 39, 1008-1016 (2021).
[doi:10.1038/s41587-021-00875-x](https://doi.org/10.1038/s41587-021-00875-x)

- Code: [jmbreda/Sanity](https://github.com/jmbreda/Sanity) (C++, tag `v3.0.0`).
- Related components: [`saver`](../saver/README.md) also returns a posterior mean under a Poisson
  model, but predicts its prior from other genes.
