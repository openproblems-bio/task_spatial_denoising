# DecontX

DecontX estimates, for each cell, the proportion of its counts that come from contamination
(ambient RNA or counts from other cells), and removes them. It is a Bayesian mixture model: the
counts of a cell are a mixture of the expression of its own population and a contamination
profile made of the expression of the other populations. It does not use the spatial
coordinates.

## How it works

1. Observations and genes without training counts are left at 0. The rest is passed to
   `decontX()` as a sparse genes by observations matrix.
2. Populations. If the training data has cell type labels (`obs['cell_type']`), they are the
   populations $z_n$. The training files of this task have no labels (they are only in the
   solution, for the metrics), so DecontX finds the populations itself, as it does by default:
   it normalises the counts, takes the 5,000 most variable genes (all genes of smaller panels),
   runs a PCA with 50 components and a UMAP, and clusters the UMAP with DBSCAN.
3. Model. Each count of cell $n$ is native with probability $\theta_n$ or contamination with
   probability $1 - \theta_n$:

   $$\theta_n \sim \text{Beta}(\delta_1, \delta_2), \qquad
   c_{n\cdot} \mid \theta_n \sim \text{Multinomial}\left(L_n,\; \theta_n\,\phi_{z_n} + (1-\theta_n)\,\eta_{z_n}\right),$$

   where $L_n$ is the library size of cell $n$, $\phi_k$ is the expression profile (a
   distribution over genes) of population $k$, and $\eta_k$ is the contamination profile of the
   cells of population $k$, built from the expression of the cells of the other populations.
4. Inference. $\theta_n$, $\phi_k$ and $\eta_k$ are estimated by variational inference, until
   the change in the log-likelihood falls below the convergence threshold.
5. Decontaminated counts. Each count of gene $g$ in cell $n$ is split between the two components
   by its posterior probability of being native:

   $$\hat x_{ng} = c_{ng}\,\frac{\theta_n\,\phi_{z_n g}}{\theta_n\,\phi_{z_n g} + (1-\theta_n)\,\eta_{z_n g}}.$$

   These are `decontXcounts`, the output. They are on the scale of the input counts, never larger
   than the training counts, and not integers.

## Parameters in this benchmark

DecontX's default parameters (decontX 1.12), with no variant and no fast setting for the test
runs: DecontX takes a few seconds on the test datasets.

| Parameter | Value | Why |
|---|---|---|
| `z` | the cell type labels if the training data has them, else `NULL` (DecontX's own clustering) | the training data of this task has no labels, so DecontX always clusters |
| `background` | not given | the datasets have no empty droplets or background spots |
| `delta` | `c(10, 10)`, estimated (`estimateDelta = TRUE`) | default prior on $\theta_n$ |
| `maxIter`, `convergence` | 500, 0.001 | defaults |
| `varGenes`, `dbscanEps` | 5,000, 1 | defaults of the clustering |
| `seed` | 12345 | default; runs are reproducible |

## Results on test datasets

Crops of about 500 observations from the benchmark's test datasets (one run each; the wall time
includes starting the container and reading and writing the files; DecontX itself took 1 to 5 s;
peak memory about 1.2 GB on the Visium crop):

| Dataset | Genes | Wall time | Median contamination | Counts kept |
|---|---|---|---|---|
| `mouse_brain_coronal` (Visium) | 13,981 | 54 s | 0.22 | 71% |
| `xenium_human_kidney` | 396 | 41 s | 0.17 | 85% |
| `merfish_mouse_brain_c57bl6j_2_036` | 1,115 | 36 s | 0.03 | 94% |
| `slideseqv2_mouse_olfactory_bulb` | 12,415 | 53 s | 0.01 | 99% |

## Caveats

- Built for droplet single-cell data, where contamination is ambient RNA shared by all droplets.
  In spatial data, contamination comes mostly from neighbouring cells, but DecontX does not use
  the positions: its contamination profile is global (the other populations).
- On spot-based data (Visium, Slide-seq, DBiT-seq), a spot holds several cell types. DecontX treats
  the minority cell types of a spot as contamination and removes them, which may remove real
  signal.
- DecontX only removes counts; it does not fill in zeros or smooth noise.
- The result depends on the clustering: DecontX's own clusters on the training counts, not the
  dataset's cell types.

## Reference

Yang, S., Corbett, S. E., Koga, Y., Wang, Z., Johnson, W. E., Yajima, M., Campbell, J. D.
Decontamination of ambient RNA in single-cell RNA-seq with DecontX. *Genome Biology* 21, 57 (2020).
[doi:10.1186/s13059-020-1950-6](https://doi.org/10.1186/s13059-020-1950-6)

- Code: [campbio/decontX](https://github.com/campbio/decontX), the Bioconductor package
  [decontX](https://bioconductor.org/packages/decontX). DecontX was first part of the package
  [celda](https://bioconductor.org/packages/celda), whose `decontX()` now points to this package.
- Related components: [`denoist`](../denoist/README.md) and [`resolvi`](../resolvi/README.md)
  also remove contamination, but from spatial neighbours.
