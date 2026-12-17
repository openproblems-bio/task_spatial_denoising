# SAVER

Single-cell Analysis Via Expression Recovery. SAVER treats each gene's counts as Poisson samples
of an unknown expression level and returns the posterior mean of that level. The prior for each
gene in each cell is predicted from the other genes. It does not use the spatial coordinates.

## How it works

1. Observations and genes without training counts are left at 0. The rest is passed to SAVER as
   a sparse genes by observations matrix.
2. Size factors. SAVER divides each observation's library size by the mean library size:
   $s_i = L_i / \bar L$.
3. Model. The count of gene $g$ in observation $i$ is

   $$c_{gi} \sim \text{Poisson}(s_i \lambda_{gi}), \qquad \lambda_{gi} \sim \text{Gamma}(\alpha_{gi}, \beta_{gi}),$$

   so the counts are negative binomial.
4. Prior mean. For each gene, a Poisson LASSO regression (`glmnet`, penalty chosen by
   cross-validation) predicts $\mu_{gi}$ from the log normalised counts of the other genes. The
   prior variance is estimated for each gene by maximum likelihood.
5. Posterior mean. The returned value is

   $$\hat\lambda_{gi} = \frac{\alpha_{gi} + c_{gi}}{\beta_{gi} + s_i},$$

   a weighted average of the prediction and the observed normalised count, with more weight on
   the observed count when the gene varies a lot between cells.
6. With `pred_genes`, only that many genes with the most counts get the regression of step 4.
   The others get SAVER's null model: the prior mean is the gene's mean, so they are shrunk
   towards it.

## Parameters in this benchmark

| Variant | Parameters | Why |
|---|---|---|
| `saver` | `pred_genes: 1000` | SAVER takes the longest of all methods. Its own speed-up keeps the regression for the 1,000 genes with the most counts (500 in the runs on the boards in `results/`), a fast setting for the test runs (full runs predict 2,000, `full_paramsets.yaml`). All genes are still denoised. |

- `max_genes` is not set in the benchmark, so all genes are used. Its value of 200 in the config
  (`test_arguments`) is only for the component test, to fit the time limit of GitHub Actions.
- On imaging panels with fewer than 1,000 genes, every gene gets the regression.
- SAVER runs in parallel on all cores the job gets (`highcpu`, `hightime`).
- SAVER has no seed argument. The cross-validation folds of `glmnet` are random, so repeated runs
  can differ slightly.

## Caveats

- Not spatial. The predictors are other genes of the same observation, not its neighbours.
- Scale of the output. SAVER's estimate $\hat\lambda_{gi}$ is the expression of an observation with
  the mean library size, as $s_i$ is relative to the mean. The wrapper writes it as it is,
  without multiplying by $s_i$. The config description says the output is on the scale of the
  input counts, which holds for the dataset as a whole but not for each observation.
- The slowest method on the test datasets: several minutes to about a quarter of an hour on crops
  of 1,500 cells, one regression per gene. Whole-transcriptome data is much slower, which is why
  `pred_genes` is set.
- With `max_genes`, the genes left out keep their observed training counts.

## Reference

Huang, M., Wang, J., Torre, E., Dueck, H., Shaffer, S., Bonasio, R., Murray, J. I., Raj, A., Li, M.,
Zhang, N. R. SAVER: gene expression recovery for single-cell RNA sequencing. *Nature Methods* 15,
539-542 (2018).
[doi:10.1038/s41592-018-0033-z](https://doi.org/10.1038/s41592-018-0033-z)

- Code: [mohuangx/SAVER](https://github.com/mohuangx/SAVER) (R package from CRAN). Documentation
  on [CRAN](https://cran.r-project.org/package=SAVER).
- Related components: [`sanity`](../sanity/README.md) also returns a posterior mean under a
  Poisson model, but with a prior that does not use other genes.
